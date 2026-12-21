"""MetaGraphTools results: choosing the run folder and reading its tables.

An external SBML is analysed by MetaGraphTools in a container, which writes a
timestamped MGT_results_* folder. The pipeline picks the newest complete folder,
deletes incomplete or older ones, and reads two tables from it. A gene appears
once per reaction in both tables, so a gene's value has to summarise all its
rows. The fixtures follow the layout of a real run: one row per gene and
reaction, True/False chokepoint columns, and the extra EC/KEGG/Rhea columns.

Nothing here runs a container: the folders are written by hand.
"""

import os

import pandas as pd
import pytest

from ftscripts import pathways

EXPECTED_FILES = [
    'all_metabolite_frequencies.tsv', 'betweenness_centrality.tsv', 'chokepoint_genes.tsv',
    'chokepoint_reactions.tsv', 'metabolic_network_filter.html', 'metabolic_network_filter.sif',
    'metabolic_network.html', 'metabolic_network.sif', 'metabolite_reactant_product.tsv',
]
EXTRA = ['EC_Number', 'KEGG_id', 'Rhea_id', 'Biocyc_id']

# SYN_0001 catalyses two reactions: a production chokepoint and a consumption one.
CHOKEPOINTS = [
    ('SYN_0001', 'R1', False, True),
    ('SYN_0001', 'R2', True, False),
    ('SYN_0002', 'R3', False, False),
]
CENTRALITY = [
    ('SYN_0001', 'R1', 0.2, 3),
    ('SYN_0001', 'R2', 0.5, 2),
    ('SYN_0002', 'R3', 0.0, 1),
]


def _write_table(path, columns, rows):
    frame = pd.DataFrame(rows, columns=columns)
    for column in EXTRA:
        frame.insert(2, column, '')
    frame.to_csv(path, sep='\t', index=False)


def _mgt_dir(parent, name='MGT_results_2026-11-11_21-57-47', skip=(), mtime=None,
             chokepoints=CHOKEPOINTS, centrality=CENTRALITY):
    folder = parent / name
    folder.mkdir(parents=True)
    for filename in EXPECTED_FILES:
        if filename not in skip:
            (folder / filename).write_text('')
    if 'chokepoint_genes.tsv' not in skip:
        _write_table(folder / 'chokepoint_genes.tsv',
                     ['Gene', 'Reaction', 'Consumption_Chokepoint', 'Production_Chokepoint'], chokepoints)
    if 'betweenness_centrality.tsv' not in skip:
        _write_table(folder / 'betweenness_centrality.tsv',
                     ['Gene', 'Reaction', 'Betweenness_Centrality', 'Degree'], centrality)
    if 'metabolic_network_filter.sif' not in skip:
        (folder / 'metabolic_network_filter.sif').write_text('R1 pp R2\nR2 pp R3\n')
    if mtime is not None:
        os.utime(folder, (mtime, mtime))
    return folder


# ------------------------------------------------------------ reading a run

def test_a_gene_is_a_chokepoint_if_any_of_its_reactions_is(tmp_path):
    consumption, production, _, _ = pathways.parse_mgt_results(str(_mgt_dir(tmp_path)))

    assert consumption == {'SYN_0001': True}
    assert production == {'SYN_0001': True}


def test_a_gene_keeps_its_highest_centrality_and_degree(tmp_path):
    _, _, centrality, degree = pathways.parse_mgt_results(str(_mgt_dir(tmp_path)))

    assert centrality == {'SYN_0001': 0.5, 'SYN_0002': 0.0}
    assert degree == {'SYN_0001': 3, 'SYN_0002': 1}


def test_a_chokepoint_cell_left_empty_is_not_a_chokepoint(tmp_path):
    folder = _mgt_dir(tmp_path, chokepoints=[('SYN_0001', 'R1', True, True),
                                             ('SYN_0002', 'R3', None, None)])

    consumption, production, _, _ = pathways.parse_mgt_results(str(folder))

    assert consumption == {'SYN_0001': True}
    assert production == {'SYN_0001': True}


def test_missing_tables_give_empty_results_not_an_error(tmp_path):
    folder = _mgt_dir(tmp_path, skip=('chokepoint_genes.tsv', 'betweenness_centrality.tsv'))

    assert pathways.parse_mgt_results(str(folder)) == ({}, {}, {}, {})


def test_a_table_without_the_expected_columns_gives_empty_results(tmp_path):
    folder = _mgt_dir(tmp_path)
    (folder / 'betweenness_centrality.tsv').write_text('Gene\tScore\nSYN_0001\t1\n')

    _, _, centrality, degree = pathways.parse_mgt_results(str(folder))

    assert (centrality, degree) == ({}, {})


# ------------------------------------------------------------ choosing a run

def test_no_run_folder_means_no_results(tmp_path):
    (tmp_path / 'other_folder').mkdir()

    assert pathways.pick_mgt_results_dir(str(tmp_path)) is None


def test_an_incomplete_run_is_removed(tmp_path):
    incomplete = _mgt_dir(tmp_path, skip=('metabolic_network.sif',))

    assert pathways.pick_mgt_results_dir(str(tmp_path)) is None
    assert not incomplete.exists()


def test_the_newest_complete_run_is_kept_and_older_ones_removed(tmp_path):
    old = _mgt_dir(tmp_path, 'MGT_results_2026-01-01', mtime=1_000_000)
    new = _mgt_dir(tmp_path, 'MGT_results_2026-02-01', mtime=2_000_000)
    broken = _mgt_dir(tmp_path, 'MGT_results_2026-03-01', mtime=3_000_000,
                      skip=('chokepoint_reactions.tsv',))

    chosen = pathways.pick_mgt_results_dir(str(tmp_path))

    assert chosen == str(new)
    assert not old.exists()
    assert not broken.exists()


def test_files_named_like_a_run_are_ignored(tmp_path):
    (tmp_path / 'MGT_results_notes.txt').write_text('not a folder')
    run = _mgt_dir(tmp_path)

    assert pathways.pick_mgt_results_dir(str(tmp_path)) == str(run)
    assert (tmp_path / 'MGT_results_notes.txt').exists()


# ------------------------------------------------------------ the module tables

SBML = """<?xml version="1.0" encoding="UTF-8"?>
<sbml xmlns="http://www.sbml.org/sbml/level3/version1/core"
      xmlns:fbc="http://www.sbml.org/sbml/level3/version1/fbc/version2" level="3" version="1">
  <model id="synth">
    <fbc:listOfGeneProducts>
      <fbc:geneProduct fbc:id="G_SYN_0001" fbc:label="SYN_0001"/>
      <fbc:geneProduct fbc:id="G_SYN_0002" fbc:label="SYN_0002"/>
      <fbc:geneProduct fbc:id="G_SYN_0003" fbc:label="SYN_0003"/>
    </fbc:listOfGeneProducts>
  </model>
</sbml>
"""


@pytest.fixture
def mgt_run(organism, tmp_path, monkeypatch):
    output_path, organism_name = organism
    metabolism = tmp_path / organism_name / 'metabolism'
    _mgt_dir(metabolism)
    sbml = tmp_path / 'model.xml'
    sbml.write_text(SBML)

    def no_container(*args, **kwargs):
        raise AssertionError('MetaGraphTools must not run when a complete run exists')
    monkeypatch.setattr(pathways, 'process_external_sbml', no_container)
    return output_path, organism_name, str(sbml)


def test_an_existing_run_is_read_without_running_the_container(mgt_run):
    output_path, organism_name, sbml = mgt_run

    centrality, degree, consumption, production = pathways.run_metabolism_sbml(
        output_path, organism_name, sbml, None)

    assert centrality.set_index('gene').loc['SYN_0001', 'MGT_betweenness_centrality'] == 0.5
    assert degree.set_index('gene').loc['SYN_0001', 'MGT_edges'] == 3
    assert consumption.set_index('gene').loc['SYN_0001', 'MGT_consuming_chokepoints'] == True
    assert production.set_index('gene').loc['SYN_0001', 'MGT_producing_chokepoints'] == True


def test_model_genes_that_are_not_chokepoints_say_false_and_the_rest_stay_empty(mgt_run):
    """An empty cell means 'outside the model'; False means 'in it, not a chokepoint'."""
    output_path, organism_name, sbml = mgt_run

    _, _, consumption, _ = pathways.run_metabolism_sbml(output_path, organism_name, sbml, None)

    values = consumption.set_index('gene')['MGT_consuming_chokepoints']
    assert values['SYN_0002'] == 'False'
    assert values['SYN_0003'] == 'False'      # in the SBML, absent from the MGT tables
    assert values[['SYN_0004', 'SYN_0005']].isna().all()


def test_membership_in_the_model_is_stated_explicitly(mgt_run):
    output_path, organism_name, sbml = mgt_run

    centrality, _, _, _ = pathways.run_metabolism_sbml(output_path, organism_name, sbml, None)

    table = centrality.set_index('gene')
    assert table['MGT_in_model'].to_dict() == {
        'SYN_0001': True, 'SYN_0002': True, 'SYN_0003': True,
        'SYN_0004': False, 'SYN_0005': False}
    assert pd.isna(table.loc['SYN_0003', 'MGT_betweenness_centrality'])
    saved = pd.read_csv(os.path.join(output_path, organism_name, 'metabolism',
                                     'MGT_betweenness_centrality.tsv'), sep='\t')
    assert 'MGT_in_model' in saved.columns


def test_a_malformed_network_file_stops_the_module(mgt_run):
    output_path, organism_name, sbml = mgt_run
    run_dir = pathways.pick_mgt_results_dir(os.path.join(output_path, organism_name, 'metabolism'))
    with open(os.path.join(run_dir, 'metabolic_network_filter.sif'), 'w') as handle:
        handle.write('R1 R2\n')

    with pytest.raises(ValueError, match='Malformed filtered MGT SIF'):
        pathways.run_metabolism_sbml(output_path, organism_name, sbml, None)


def test_without_a_run_and_with_a_failing_container_the_module_returns_nothing(
        organism, tmp_path, monkeypatch):
    output_path, organism_name = organism
    calls = []
    monkeypatch.setattr(pathways, 'process_external_sbml',
                        lambda *args, **kwargs: calls.append(args))

    result = pathways.run_metabolism_sbml(output_path, organism_name, str(tmp_path / 'm.xml'), None)

    assert result == (None, None, None, None)
    assert len(calls) == 1


# ------------------------------------------------------------ PTOOLS input

def test_the_sbml_is_copied_and_the_ubiquitous_file_required(organism, tmp_path, monkeypatch):
    output_path, organism_name = organism
    sbml = tmp_path / 'model.xml'
    sbml.write_text(SBML)
    metabolism = os.path.join(output_path, organism_name, 'metabolism')

    def writes_compounds(sbml_path, out_dir):
        with open(os.path.join(out_dir, 'ubiquitous_compounds.txt'), 'w') as handle:
            handle.write('h2o\natp\n')
    monkeypatch.setattr(pathways.programs, 'run_ubiquitous', writes_compounds)

    pathways.process_sbml(output_path, organism_name, str(sbml))

    assert open(os.path.join(metabolism, f'{organism_name}.sbml')).read() == SBML


def test_a_ubiquitous_run_that_writes_nothing_is_an_error(organism, tmp_path, monkeypatch):
    output_path, organism_name = organism
    sbml = tmp_path / 'model.xml'
    sbml.write_text(SBML)
    monkeypatch.setattr(pathways.programs, 'run_ubiquitous', lambda *a, **k: None)

    with pytest.raises(FileNotFoundError, match='was not written'):
        pathways.process_sbml(output_path, organism_name, str(sbml))


def test_a_missing_sbml_is_an_error(organism, tmp_path):
    output_path, organism_name = organism

    with pytest.raises(FileNotFoundError, match='not found'):
        pathways.process_sbml(output_path, organism_name, str(tmp_path / 'absent.xml'))
