"""How each module of fasttarget.py turns the configuration into calls.

tests/test_workflow.py replaces whole modules to check what main() does when one
fails. This file goes one level down: inside each module the analysis functions
are replaced by recorders, so the tests can say which steps a configuration
runs, with which options, what a module returns, and that a failing sub-step is
recorded without stopping its siblings.
"""

import json
import os

import pandas as pd
import pytest

import configuration
import fasttarget
from conftest import GENES


@pytest.fixture(autouse=True)
def _clean_failures():
    fasttarget.reset_failed_steps()
    yield
    fasttarget.reset_failed_steps()


def _config(organism_name, gbk='genome.gbk', **sections):
    config = {
        'organism': {'name': organism_name, 'tax_id': 287, 'strain_taxid': 208964, 'gbk_file': gbk},
        'cpus': 2,
        'container_engine': 'singularity',
    }
    config.update(sections)
    return configuration.Config(config)


def _table(name):
    return pd.DataFrame({'gene': GENES, name: 1})


class Recorder:
    """Replaces module functions; each call is stored with its arguments."""

    def __init__(self, monkeypatch):
        self.monkeypatch = monkeypatch
        self.calls = []

    def stub(self, module, name, result=None, error=None):
        def function(*args, **kwargs):
            self.calls.append((name, args, kwargs))
            if error is not None:
                raise error
            return result(*args, **kwargs) if callable(result) else result
        self.monkeypatch.setattr(module, name, function)

    def names(self):
        return [name for name, _, _ in self.calls]

    def call(self, name):
        matches = [(args, kwargs) for called, args, kwargs in self.calls if called == name]
        assert len(matches) == 1, (name, self.names())
        return matches[0]


@pytest.fixture
def recorder(monkeypatch):
    return Recorder(monkeypatch)


# ------------------------------------------------------------ metabolism

PTOOLS = {'enabled': True, 'sbml_file': 'p.sbml', 'chokepoint_file': 'c.txt',
          'smarttable_file': 's.tsv', 'curated_ubiquitous_file': ''}
SBML = {'enabled': True, 'sbml_file': 'm.xml', 'filter_file': '', 'network_metrics': {'seed': 1}}


def test_pathway_tools_inputs_are_passed_and_its_five_tables_returned(recorder):
    recorder.stub(fasttarget.pathways, 'run_metabolism_ptools',
                  [_table(f't{i}') for i in range(5)])
    config = _config('synth', **{'metabolism-PathwayTools': PTOOLS})

    tables = fasttarget.metabolic_module(config, '/out')

    args, kwargs = recorder.call('run_metabolism_ptools')
    assert args == ('/out', 'synth', 'p.sbml', 'c.txt', 's.tsv', None)   # '' means none
    assert len(tables) == 5


def test_an_sbml_run_gets_the_container_engine_and_network_settings(recorder):
    recorder.stub(fasttarget.pathways, 'run_metabolism_sbml', [_table(f'm{i}') for i in range(4)])
    config = _config('synth', **{'metabolism-SBML': SBML})

    tables = fasttarget.metabolic_module(config, '/out')

    args, kwargs = recorder.call('run_metabolism_sbml')
    assert args == ('/out', 'synth', 'm.xml', None)
    assert kwargs == {'container_engine': 'singularity', 'network_settings': {'seed': 1}}
    assert len(tables) == 4


def test_a_failed_pathway_tools_run_does_not_stop_the_sbml_run(recorder):
    recorder.stub(fasttarget.pathways, 'run_metabolism_ptools', error=RuntimeError('bad smarttable'))
    recorder.stub(fasttarget.pathways, 'run_metabolism_sbml', [_table(f'm{i}') for i in range(4)])
    config = _config('synth', **{'metabolism-PathwayTools': PTOOLS, 'metabolism-SBML': SBML})

    tables = fasttarget.metabolic_module(config, '/out')

    assert len(tables) == 4
    assert fasttarget.failed_steps() == ['metabolic analysis (Pathway Tools)']


def test_functional_annotation_borrows_the_sbml_of_the_metabolism_section(recorder):
    recorder.stub(fasttarget.pathways, 'run_metabolism_sbml', [])
    recorder.stub(fasttarget.functional_annotations, 'annotate', _table('kegg'))
    config = _config('synth', **{'metabolism-SBML': SBML,
                                 'metabolism-annotation': {'enabled': True, 'kegg_organism': 'pau'}})

    tables = fasttarget.metabolic_module(config, '/out')

    _, kwargs = recorder.call('annotate')
    assert kwargs == {'sbml_file': 'm.xml', 'organism_code': 'pau', 'include_slim': True}
    assert 'kegg' in tables[-1].columns


def test_no_metabolism_section_runs_nothing(recorder):
    recorder.stub(fasttarget.pathways, 'run_metabolism_ptools', error=AssertionError('ran'))
    recorder.stub(fasttarget.pathways, 'run_metabolism_sbml', error=AssertionError('ran'))

    assert fasttarget.metabolic_module(_config('synth'), '/out') == []
    assert recorder.names() == []


# ------------------------------------------------------------ structures

def test_structure_options_reach_the_pipeline(recorder):
    recorder.stub(fasttarget.structures, 'pipeline_structures', _table('structures'))
    config = _config('synth',
                     structures={'enabled': True, 'pocket_full_mode': True, 'uniparc_fallback': True},
                     colabfold={'enabled': True, 'gpu': True, 'colabfold_run_all': True})

    tables = fasttarget.structure_module(config, '/db', '/out', 8)

    args, kwargs = recorder.call('pipeline_structures')
    assert args == ('/out', 'synth', 287, 208964)
    assert kwargs['cpus'] == 8
    assert (kwargs['full_mode'], kwargs['gpu_option'], kwargs['amber_option']) == (True, True, False)
    assert kwargs['colabfold_all_models'] is True
    assert kwargs['uniparc_fallback'] is True
    assert (kwargs['resolution_cutoff'], kwargs['coverage_cutoff']) == (3.5, 40.0)
    assert len(tables) == 1


def test_without_colabfold_its_options_are_off(recorder):
    recorder.stub(fasttarget.structures, 'pipeline_structures', _table('structures'))
    config = _config('synth', structures={'enabled': True})

    fasttarget.structure_module(config, '/db', '/out', 1)

    _, kwargs = recorder.call('pipeline_structures')
    assert kwargs['colabfold'] is False
    assert (kwargs['gpu_option'], kwargs['colabfold_all_models'], kwargs['full_mode']) == (False, False, False)


def test_a_failed_structure_pipeline_is_recorded(recorder):
    recorder.stub(fasttarget.structures, 'pipeline_structures', error=RuntimeError('UniProt down'))

    tables = fasttarget.structure_module(_config('synth', structures={'enabled': True}), '/db', '/out', 1)

    assert tables == []
    assert fasttarget.failed_steps() == ['structures analysis']


# ------------------------------------------------------------ conservation

CORE = {'enabled': True, 'min_identity': 95, 'min_core_freq': 99, 'roary': True, 'corecruncher': True}


@pytest.fixture
def core_tools(recorder):
    genome = fasttarget.genome
    for name in ('core_download_genomes_ncbi', 'core_download_missing_accessions',
                 'conservation_annotation_report', 'core_genome_programs'):
        recorder.stub(genome, name)
    recorder.stub(genome, 'roary_output', _table('roary'))
    recorder.stub(genome, 'corecruncher_output', _table('corecruncher'))
    from ftscripts import dereplication
    recorder.stub(dereplication, 'prepare', '/resolved/out')
    return recorder


def test_genomes_are_downloaded_by_taxid_and_filtered_by_host(core_tools):
    tables = fasttarget.conservation_module(_config('synth', core=CORE), '/db', '/out', 4)

    args, kwargs = core_tools.call('core_download_genomes_ncbi')
    assert args == ('/out', 'synth', 287)
    assert kwargs == {'accession_list': None}
    prepare_args, _ = core_tools.call('prepare')
    assert prepare_args[4] is True       # human isolates only
    assert [t.columns[1] for t in tables] == ['roary', 'corecruncher']


def test_an_accession_list_replaces_the_taxid_download_and_the_host_filter(core_tools, tmp_path):
    accessions = tmp_path / 'acc.txt'
    accessions.write_text('# comment\nGCF_1.1\n\nGCF_2.1\n')
    core = dict(CORE, accession_file=str(accessions))

    fasttarget.conservation_module(_config('synth', core=core), '/db', '/out', 4)

    _, kwargs = core_tools.call('core_download_genomes_ncbi')
    assert kwargs == {'accession_list': ['GCF_1.1', 'GCF_2.1']}
    prepare_args, _ = core_tools.call('prepare')
    assert prepare_args[4] is False


@pytest.mark.parametrize('content', [None, '# only a comment\n\n'])
def test_an_unusable_accession_file_stops_the_core_analysis(core_tools, tmp_path, content):
    """Falling back to the taxid would compute the core over other genomes."""
    accessions = tmp_path / 'acc.txt'
    if content is not None:
        accessions.write_text(content)
    core = dict(CORE, accession_file=str(accessions))

    tables = fasttarget.conservation_module(_config('synth', core=core), '/db', '/out', 4)

    assert tables == []
    assert 'core_download_genomes_ncbi' not in core_tools.names()
    assert fasttarget.failed_steps() == ['core analysis']


def test_the_programs_run_on_the_path_the_selection_returns(core_tools):
    fasttarget.conservation_module(_config('synth', core=CORE), '/db', '/out', 4)

    runs = [args for name, args, _ in core_tools.calls if name == 'core_genome_programs']
    assert {args[0] for args in runs} == {'/resolved/out'}


def test_a_failed_roary_does_not_stop_corecruncher(core_tools):
    core_tools.stub(fasttarget.genome, 'roary_output', error=ValueError('bad csv'))

    tables = fasttarget.conservation_module(_config('synth', core=CORE), '/db', '/out', 4)

    assert [t.columns[1] for t in tables] == ['corecruncher']
    assert fasttarget.failed_steps() == ['Roary analysis']


def test_panaroo_runs_with_its_mode_only_when_enabled(core_tools):
    core_tools.stub(fasttarget.genome, 'panaroo_output', _table('panaroo'))
    core = dict(CORE, roary=False, corecruncher=False, panaroo=True, panaroo_mode='moderate')

    tables = fasttarget.conservation_module(_config('synth', core=core), '/db', '/out', 4)

    _, kwargs = core_tools.call('core_genome_programs')
    assert kwargs['program_list'] == ['panaroo']
    assert kwargs['panaroo_mode'] == 'moderate'
    assert [t.columns[1] for t in tables] == ['panaroo']


# ------------------------------------------------------------ off-targets

OFFTARGET = {'enabled': True, 'human': False, 'microbiome': False, 'foldseek_human': False}


def test_a_finished_human_search_is_not_run_again(recorder, monkeypatch):
    recorder.stub(fasttarget.offtargets, 'human_offtarget_blast')
    recorder.stub(fasttarget.offtargets, 'human_offtarget_parse', _table('human'))
    monkeypatch.setattr(fasttarget.files, 'step_completed', lambda path: True)
    config = _config('synth', offtarget=dict(OFFTARGET, human=True))

    tables = fasttarget.offtarget_module(config, '/db', '/out', 4)

    assert recorder.names() == ['human_offtarget_parse']
    assert len(tables) == 1


def test_each_catalogue_is_searched_and_parsed_with_its_own_filters(recorder):
    recorder.stub(fasttarget.offtargets, 'microbiome_offtarget_blast_species')
    recorder.stub(fasttarget.offtargets, 'microbiome_species_parse',
                  lambda *args, **kwargs: (_table(args[3]),))
    recorder.stub(fasttarget.offtargets, 'microbiome_silva_core_parse', _table('silva_core'))
    recorder.stub(fasttarget.offtargets, 'microbiome_silva_prevalence_parse', _table('silva_prev'))
    catalogues = [{'name': 'human-gut', 'identity_filter': 30, 'coverage_filter': 70},
                  {'name': 'human-oral', 'identity_filter': '40', 'coverage_filter': 80}]
    config = _config('synth', offtarget=dict(OFFTARGET, microbiome=True,
                                              microbiome_catalogues=catalogues,
                                              microbiome_threads_per_genome=2))

    tables = fasttarget.offtarget_module(config, '/db', '/out', 8)

    searches = [args for name, args, _ in recorder.calls if name == 'microbiome_offtarget_blast_species']
    assert searches == [('/db', '/out', 'synth', 'human-gut', 30.0, 70.0, 8, 2),
                        ('/db', '/out', 'synth', 'human-oral', 40.0, 80.0, 8, 2)]
    # The Silva panels describe the human gut only.
    assert [t.columns[1] for t in tables] == ['human-gut', 'silva_core', 'silva_prev', 'human-oral']


def test_a_failed_silva_panel_keeps_the_catalogue_counts(recorder):
    recorder.stub(fasttarget.offtargets, 'microbiome_offtarget_blast_species')
    recorder.stub(fasttarget.offtargets, 'microbiome_species_parse', (_table('gut'),))
    recorder.stub(fasttarget.offtargets, 'microbiome_silva_core_parse', error=ValueError('panel'))
    recorder.stub(fasttarget.offtargets, 'microbiome_silva_prevalence_parse', _table('silva_prev'))
    catalogues = [{'name': 'human-gut', 'identity_filter': 30, 'coverage_filter': 70}]
    config = _config('synth', offtarget=dict(OFFTARGET, microbiome=True, microbiome_catalogues=catalogues))

    tables = fasttarget.offtarget_module(config, '/db', '/out', 1)

    assert [t.columns[1] for t in tables] == ['gut', 'silva_prev']
    assert fasttarget.failed_steps() == ['Silva core annotation']


def test_a_failed_catalogue_does_not_skip_the_next_one(recorder):
    def search(*args):
        if args[3] == 'human-gut':
            raise RuntimeError('DIAMOND crashed')
    recorder.stub(fasttarget.offtargets, 'microbiome_offtarget_blast_species', search)
    recorder.stub(fasttarget.offtargets, 'microbiome_species_parse',
                  lambda *args, **kwargs: (_table(args[3]),))
    catalogues = [{'name': 'human-gut', 'identity_filter': 30, 'coverage_filter': 70},
                  {'name': 'human-oral', 'identity_filter': 30, 'coverage_filter': 70}]
    config = _config('synth', offtarget=dict(OFFTARGET, microbiome=True, microbiome_catalogues=catalogues))

    tables = fasttarget.offtarget_module(config, '/db', '/out', 1)

    assert [t.columns[1] for t in tables] == ['human-oral']
    assert fasttarget.failed_steps() == ['human-gut microbiome offtarget analysis']


def test_foldseek_without_reference_structures_is_a_recorded_failure(recorder):
    recorder.stub(fasttarget.structures, 'get_all_reference_structures', {'SYN_0001': None})
    recorder.stub(fasttarget.offtargets, 'run_foldseek_human_structures', error=AssertionError('ran'))
    config = _config('synth', structures={'enabled': True},
                     offtarget=dict(OFFTARGET, foldseek_human=True))

    tables = fasttarget.offtarget_module(config, '/db', '/out', 1)

    assert tables == []
    assert fasttarget.failed_steps() == ['Foldseek human offtarget analysis (no reference structures)']


def test_foldseek_needs_the_structures_module(recorder):
    recorder.stub(fasttarget.structures, 'get_all_reference_structures', error=AssertionError('ran'))
    config = _config('synth', offtarget=dict(OFFTARGET, foldseek_human=True))

    assert fasttarget.offtarget_module(config, '/db', '/out', 1) == []
    assert fasttarget.failed_steps() == []


@pytest.fixture
def foldseek(recorder):
    offtargets = fasttarget.offtargets
    recorder.stub(fasttarget.structures, 'get_all_reference_structures',
                  {'SYN_0001': '/s/1.pdb', 'SYN_0002': None})
    recorder.stub(offtargets, 'run_foldseek_human_structures', {'map': 1})
    recorder.stub(offtargets, 'foldseek_human_parser', {})
    recorder.stub(offtargets, 'merge_foldseek_data', {})
    recorder.stub(offtargets, 'final_foldseek_structure_table', _table('foldseek'))
    recorder.stub(offtargets, 'run_foldseek_human_colabfold_structures', {'map': 2})
    recorder.stub(offtargets, 'foldseek_human_colabfold_parser', {})
    recorder.stub(offtargets, 'merge_foldseek_colabfold_data', {})
    recorder.stub(offtargets, 'final_foldseek_colabfold_structure_table', _table('foldseek_cf'))
    recorder.stub(fasttarget.foldseek_pocket_alignment, 'screen_to_tsv')
    return recorder


def test_foldseek_searches_the_reference_structures_and_screens_pockets(foldseek, capsys):
    config = _config('synth', structures={'enabled': True},
                     offtarget=dict(OFFTARGET, foldseek_human=True))

    tables = fasttarget.offtarget_module(config, '/db', '/out', 1)

    assert [t.columns[1] for t in tables] == ['foldseek']
    assert 'run_foldseek_human_colabfold_structures' not in foldseek.names()
    args, _ = foldseek.call('screen_to_tsv')
    assert args == ('/out/synth', '/db/human_structures', '/out/synth/offtarget/pocket_human_alignment.tsv')
    assert 'Foldseek will cover 1 of 2 genes' in capsys.readouterr().out


def test_colabfold_models_are_searched_too_when_all_are_built(foldseek):
    config = _config('synth', structures={'enabled': True},
                     colabfold={'enabled': True, 'colabfold_run_all': True},
                     offtarget=dict(OFFTARGET, foldseek_human=True))

    tables = fasttarget.offtarget_module(config, '/db', '/out', 1)

    assert [t.columns[1] for t in tables] == ['foldseek', 'foldseek_cf']


def test_a_failed_pocket_screen_keeps_the_foldseek_table(foldseek):
    foldseek.stub(fasttarget.foldseek_pocket_alignment, 'screen_to_tsv', error=RuntimeError('cif'))
    config = _config('synth', structures={'enabled': True},
                     offtarget=dict(OFFTARGET, foldseek_human=True))

    tables = fasttarget.offtarget_module(config, '/db', '/out', 1)

    assert [t.columns[1] for t in tables] == ['foldseek']
    assert fasttarget.failed_steps() == ['Foldseek pocket-human alignment screen']


# ------------------------------------------------------------ essentiality and localization

def test_essentiality_runs_blast_once_and_parses_with_the_configured_filters(recorder, monkeypatch):
    recorder.stub(fasttarget.essentiality, 'essential_deg_blast')
    recorder.stub(fasttarget.essentiality, 'deg_parse', _table('deg'))
    monkeypatch.setattr(fasttarget.files, 'step_completed', lambda path: False)
    config = _config('synth', deg={'enabled': True, 'deg_identity_filter': 50, 'deg_coverage_filter': 60})

    tables = fasttarget.essentiality_module(config, '/db', '/out', 3)

    assert recorder.call('essential_deg_blast')[0] == ('/db', '/out', 'synth', 3)
    assert recorder.call('deg_parse')[0] == ('/out', 'synth', 50, 60)
    assert len(tables) == 1


def test_localization_uses_the_configured_gram_type(recorder):
    recorder.stub(fasttarget.genome, 'localization_prediction', _table('psortb'))
    config = _config('synth', psortb={'enabled': True, 'gram_type': 'p'})

    tables = fasttarget.localization_module(config, '/out')

    args, kwargs = recorder.call('localization_prediction')
    assert args == ('/out', 'synth', 'p')
    assert kwargs == {'container_engine': 'singularity'}
    assert len(tables) == 1


# ------------------------------------------------------------ user metadata

@pytest.mark.parametrize('separator', ['\t', ',', ';'])
def test_metadata_tables_are_read_with_their_separator_and_copied(organism, tmp_path, separator):
    output_path, organism_name = organism
    table = tmp_path / 'meta.txt'
    table.write_text(f'gene{separator}essential\nSYN_0001{separator}yes\n')
    config = _config(organism_name, metadata={'enabled': True, 'meta_tables': [str(table)]})

    tables = fasttarget.metadata_loading(config, output_path)

    assert tables[0].to_dict('records') == [{'gene': 'SYN_0001', 'essential': 'yes'}]
    assert os.path.isfile(os.path.join(output_path, organism_name, 'metadata', 'meta.txt'))


def test_a_metadata_table_without_a_known_separator_is_recorded(organism, tmp_path):
    output_path, organism_name = organism
    table = tmp_path / 'meta.txt'
    table.write_text('gene essential\nSYN_0001 yes\n')
    config = _config(organism_name, metadata={'enabled': True, 'meta_tables': [str(table)]})

    assert fasttarget.metadata_loading(config, output_path) == []
    assert fasttarget.failed_steps() == [f'metadata table {table}']


def test_a_bad_metadata_table_does_not_drop_the_next_one(organism, tmp_path):
    output_path, organism_name = organism
    bad = tmp_path / 'bad.txt'
    bad.write_text('gene essential\nSYN_0001 yes\n')
    good = tmp_path / 'good.tsv'
    good.write_text('gene\tessential\nSYN_0002\tno\n')
    config = _config(organism_name, metadata={'enabled': True, 'meta_tables': [str(bad), str(good)]})

    tables = fasttarget.metadata_loading(config, output_path)

    assert [t['gene'].tolist() for t in tables] == [['SYN_0002']]
    assert fasttarget.failed_steps() == [f'metadata table {bad}']


# ------------------------------------------------------------ ligand sources

def _ligands(organism, tmp_path, **chembl):
    output_path, organism_name = organism
    database = tmp_path / 'chembl.db'
    database.write_text('')
    return _config(organism_name, ligands={
        'enabled': True, 'taxonomy_dir': str(tmp_path / 'tax'),
        'chembl': dict({'enabled': True, 'database': str(database)}, **chembl)})


def _summary(genes=GENES):
    return pd.DataFrame({'gene': genes, 'chembl_status': 'found', 'chembl_target_count': 1,
                         'chembl_compounds': 'CHEMBL1', 'chembl_compound_count': 1})


def test_a_ligand_source_gets_the_genome_proteins_and_its_options(organism, tmp_path, recorder):
    from ftscripts import chembl
    recorder.stub(chembl, 'run_chembl', {'summary': _summary()})
    output_path, organism_name = organism
    config = _ligands(organism, tmp_path, include_human=True, min_identity=80)

    tables = fasttarget.ligands_module(config, output_path, 6, databases_path=tmp_path)

    args, kwargs = recorder.call('run_chembl')
    assert args[1] == 287
    assert kwargs['proteins_fasta'].name == f'{organism_name}.faa'
    assert (kwargs['include_human'], kwargs['min_identity'], kwargs['threads']) == (True, 80, 6)
    assert 'strict_errors' not in kwargs and 'enabled' not in kwargs
    assert len(tables) == 1
    status = json.loads((tmp_path / organism_name / 'ligands' / 'chembl' / 'pipeline_status.json').read_text())
    assert status == {'status': 'completed'}


def test_a_summary_missing_loci_becomes_an_error_row_per_locus(organism, tmp_path, recorder):
    from ftscripts import chembl
    recorder.stub(chembl, 'run_chembl', {'summary': _summary(GENES[:2])})
    output_path, organism_name = organism

    tables = fasttarget.ligands_module(_ligands(organism, tmp_path), output_path, 1, databases_path=tmp_path)

    assert tables[0]['gene'].tolist() == GENES
    assert set(tables[0]['chembl_status']) == {'error'}
    assert fasttarget.failed_steps() == ['chembl ligand analysis']
    destination = tmp_path / organism_name / 'ligands' / 'chembl'
    assert json.loads((destination / 'pipeline_status.json').read_text())['status'] == 'failed'
    assert (destination / 'chembl_summary.tsv').is_file()


def test_strict_errors_stop_the_run_on_a_ligand_failure(organism, tmp_path, recorder):
    from ftscripts import chembl
    recorder.stub(chembl, 'run_chembl', error=RuntimeError('locked database'))
    output_path, _ = organism

    with pytest.raises(RuntimeError, match='locked database'):
        fasttarget.ligands_module(_ligands(organism, tmp_path, strict_errors=True),
                                  output_path, 1, databases_path=tmp_path)


def test_an_unknown_ligand_option_is_a_recorded_failure(organism, tmp_path, recorder):
    from ftscripts import chembl
    recorder.stub(chembl, 'run_chembl', error=AssertionError('ran'))
    output_path, _ = organism

    tables = fasttarget.ligands_module(_ligands(organism, tmp_path, min_identiy=80),
                                       output_path, 1, databases_path=tmp_path)

    assert set(tables[0]['chembl_status']) == {'error'}
    assert recorder.names() == []
