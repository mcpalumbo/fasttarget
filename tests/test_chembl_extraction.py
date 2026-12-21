"""ChEMBL extraction run end to end on a hand-built SQLite release.

tests/test_chembl.py checks the filters and labels on DataFrames. This file runs
the SQL that feeds them: which targets and activities are selected for the
organism's taxids, how salts collapse onto their parent compound, what the human
cross-activity and the species context pick up, and what the per-locus summary
says. The database has a handful of rows, each there for one reason:

    tid 1  P. aeruginosa enzyme   (sequence of SYN_0001)  direct and homology activities
    tid 5  P. aeruginosa enzyme   (sequence of SYN_0002)  one activity of the same parent
    tid 2  human protein                                    the same parent, measured in human
    tid 3  P. aeruginosa organism                           a MIC of the same parent
    tid 4  E. coli enzyme                                   outside the selected taxids

Compound 101 is a salt of parent 100, so its measurement counts as CHEMBL100.
"""

import json
import shutil
import sqlite3
import sys
from pathlib import Path

import pandas as pd
import pytest

from ftscripts import bindingdb, chembl
from conftest import SEQUENCES

PAERUGINOSA, ECOLI, HUMAN = 287, 562, 9606
HUMAN_SEQUENCE = 'MDEKQLRSGTPAVWYFHNICMDEKQLRSGTPAVWYFHNICMDEKQLRSGTPAVWYFHNIC'
ECOLI_SEQUENCE = 'MWWPPGGHHKKRRDDEEWWPPGGHHKKRRDDEEWWPPGGHHKKRRDDEEWWPPGGHHKKR'

ROWS = {
    'version': [{'name': 'ChEMBL_35'}],
    'target_type': [
        {'target_type': 'MOLECULAR', 'parent_type': None},
        {'target_type': 'PROTEIN', 'parent_type': 'MOLECULAR'},
        {'target_type': 'SINGLE PROTEIN', 'parent_type': 'PROTEIN'},
        {'target_type': 'NON-MOLECULAR', 'parent_type': None},
        {'target_type': 'ORGANISM', 'parent_type': 'NON-MOLECULAR'},
    ],
    'target_dictionary': [
        {'tid': 1, 'chembl_id': 'CHEMBL_T1', 'tax_id': PAERUGINOSA, 'target_type': 'SINGLE PROTEIN', 'pref_name': 'Enzyme A'},
        {'tid': 2, 'chembl_id': 'CHEMBL_T2', 'tax_id': HUMAN, 'target_type': 'SINGLE PROTEIN', 'pref_name': 'Human enzyme'},
        {'tid': 3, 'chembl_id': 'CHEMBL_T3', 'tax_id': PAERUGINOSA, 'target_type': 'ORGANISM', 'pref_name': 'P. aeruginosa'},
        {'tid': 4, 'chembl_id': 'CHEMBL_T4', 'tax_id': ECOLI, 'target_type': 'SINGLE PROTEIN', 'pref_name': 'E. coli enzyme'},
        {'tid': 5, 'chembl_id': 'CHEMBL_T5', 'tax_id': PAERUGINOSA, 'target_type': 'SINGLE PROTEIN', 'pref_name': 'Enzyme B'},
    ],
    'component_sequences': [
        {'component_id': 10, 'accession': 'P00010', 'sequence': SEQUENCES['SYN_0001'], 'tax_id': PAERUGINOSA, 'component_type': 'PROTEIN'},
        {'component_id': 20, 'accession': 'P00020', 'sequence': HUMAN_SEQUENCE, 'tax_id': HUMAN, 'component_type': 'PROTEIN'},
        {'component_id': 40, 'accession': 'P00040', 'sequence': ECOLI_SEQUENCE, 'tax_id': ECOLI, 'component_type': 'PROTEIN'},
        {'component_id': 50, 'accession': 'P00050', 'sequence': SEQUENCES['SYN_0002'], 'tax_id': PAERUGINOSA, 'component_type': 'PROTEIN'},
    ],
    'target_components': [
        {'tid': 1, 'component_id': 10, 'targcomp_id': 1, 'homologue': 0},
        {'tid': 2, 'component_id': 20, 'targcomp_id': 2, 'homologue': 0},
        {'tid': 4, 'component_id': 40, 'targcomp_id': 4, 'homologue': 0},
        {'tid': 5, 'component_id': 50, 'targcomp_id': 5, 'homologue': 0},
    ],
    'molecule_dictionary': [
        {'molregno': 100, 'chembl_id': 'CHEMBL100', 'pref_name': 'Parent drug'},
        {'molregno': 101, 'chembl_id': 'CHEMBL101', 'pref_name': 'Parent drug sodium'},
        {'molregno': 200, 'chembl_id': 'CHEMBL200', 'pref_name': 'Second drug'},
    ],
    'molecule_hierarchy': [
        {'molregno': 100, 'parent_molregno': 100},
        {'molregno': 101, 'parent_molregno': 100},
        {'molregno': 200, 'parent_molregno': 200},
    ],
    'compound_structures': [
        {'molregno': 100, 'canonical_smiles': 'CCO', 'standard_inchi_key': 'KEY-100'},
        {'molregno': 200, 'canonical_smiles': 'CCN', 'standard_inchi_key': 'KEY-200'},
    ],
    'bioassay_ontology': [
        {'bao_id': 'BAO_0000357', 'label': 'single protein format'},
        {'bao_id': 'BAO_0000218', 'label': 'organism-based format'},
    ],
    'docs': [{'doc_id': 1, 'chembl_id': 'CHEMBL_D1', 'doi': '10.0/test', 'pubmed_id': 1}],
    'variant_sequences': [],
}


def _assay(assay_id, tid, relationship, tax_id, bao='BAO_0000357', confidence=9):
    return {'assay_id': assay_id, 'tid': tid, 'chembl_id': f'CHEMBL_A{assay_id}',
            'description': f'assay {assay_id}', 'doc_id': 1, 'relationship_type': relationship,
            'confidence_score': confidence, 'assay_tax_id': tax_id, 'assay_organism': None,
            'assay_strain': None, 'assay_type': 'B', 'variant_id': None, 'bao_format': bao,
            'cell_id': None, 'assay_cell_type': None}


ROWS['assays'] = [
    _assay(1, 1, 'D', PAERUGINOSA),
    _assay(2, 1, 'H', PAERUGINOSA, confidence=8),
    _assay(3, 2, 'D', HUMAN),
    _assay(4, 3, 'N', PAERUGINOSA, bao='BAO_0000218', confidence=1),
    _assay(5, 4, 'D', ECOLI),
    _assay(6, 5, 'D', PAERUGINOSA),
]


def _activity(activity_id, assay_id, molregno, validity=None, kind='IC50', pchembl=7.0):
    return {'activity_id': activity_id, 'assay_id': assay_id, 'molregno': molregno,
            'standard_type': kind, 'standard_value': 100.0, 'standard_relation': '=',
            'standard_units': 'nM', 'pchembl_value': pchembl, 'data_validity_comment': validity,
            'potential_duplicate': 0, 'doc_id': 1}


ROWS['activities'] = [
    _activity(1, 1, 101),                                         # salt of 100, direct
    _activity(2, 2, 200),                                         # homology
    _activity(3, 1, 100, validity='Outside typical range'),       # excluded
    _activity(4, 3, 100),                                         # human
    _activity(5, 4, 100, kind='MIC', pchembl=None),               # organism
    _activity(6, 5, 200),                                         # E. coli, not selected
    _activity(7, 6, 100),                                         # second P. aeruginosa enzyme
]


def _build(path, omit_table=None):
    connection = sqlite3.connect(path)
    for table, columns in chembl.REQUIRED.items():
        if table == omit_table:
            continue
        definition = ', '.join(f'"{column}"' for column in sorted(columns))
        connection.execute(f'CREATE TABLE "{table}" ({definition})')
        for row in ROWS.get(table, []):
            names = ', '.join(f'"{k}"' for k in row)
            connection.execute(f'INSERT INTO "{table}" ({names}) VALUES ({",".join("?" * len(row))})',
                               list(row.values()))
    connection.commit()
    connection.close()
    return path


@pytest.fixture
def database(tmp_path):
    return _build(tmp_path / 'chembl_35.db')


def _run(database, output, **kwargs):
    kwargs.setdefault('taxids', [PAERUGINOSA])
    return chembl.run_chembl(database, PAERUGINOSA, output, **kwargs)


def _table(result, name):
    return pd.read_csv(result['output_dir'] / f'{name}.tsv', sep='\t')


@pytest.fixture
def run(database, tmp_path):
    return _run(database, tmp_path / 'out', include_human=True)


# ------------------------------------------------------------ selection

def test_only_single_protein_targets_of_the_taxids_are_selected(run):
    targets = _table(run, 'chembl_targets')

    assert targets['chembl_id'].tolist() == ['CHEMBL_T1', 'CHEMBL_T5']


def test_problematic_measurements_are_audited_not_kept(run):
    audit = _table(run, 'chembl_activities_all').set_index('activity_id')
    kept = _table(run, 'chembl_activities')

    assert sorted(audit.index) == [1, 2, 3, 7]
    assert audit.loc[3, 'filter_reasons'] == 'problematic_data_validity'
    assert sorted(kept['activity_id']) == [1, 2, 7]


def test_the_assignment_origin_follows_the_relationship_type(run):
    kept = _table(run, 'chembl_activities').set_index('activity_id')

    assert kept.loc[1, 'assignment_origin'] == 'direct'
    assert kept.loc[2, 'assignment_origin'] == 'homology'


def test_a_salt_is_counted_under_its_parent_and_keeps_its_own_id(run):
    kept = _table(run, 'chembl_activities').set_index('activity_id')
    ligands = _table(run, 'chembl_ligands').set_index('compound_id')

    assert kept.loc[1, 'compound_id'] == 'CHEMBL100'
    assert kept.loc[1, 'original_compound_id'] == 'CHEMBL101'
    assert kept.loc[1, 'compound_mapping_status'] == 'resolved'
    assert sorted(ligands.index) == ['CHEMBL100', 'CHEMBL200']
    assert ligands.loc['CHEMBL100', 'original_compound_ids'] == 'CHEMBL100;CHEMBL101'
    assert ligands.loc['CHEMBL100', 'canonical_smiles'] == 'CCO'
    assert ligands.loc['CHEMBL100', 'bacterial_target_count'] == 2


def test_the_human_measurement_of_a_selected_compound_is_reported(run):
    ligands = _table(run, 'chembl_ligands').set_index('compound_id')
    cross = _table(run, 'chembl_human_crossactivity')

    assert ligands.loc['CHEMBL100', 'human_target_count'] == 1
    assert ligands.loc['CHEMBL100', 'human_direct_measurement_count'] == 1
    assert ligands.loc['CHEMBL200', 'human_target_count'] == 0
    assert set(zip(cross['compound_id'], cross['bacterial_tid'], cross['human_tid'])) == {
        ('CHEMBL100', 1, 2), ('CHEMBL100', 5, 2)}


def test_without_human_the_human_counts_are_unknown_not_zero(database, tmp_path):
    result = _run(database, tmp_path / 'out', include_human=False)
    ligands = _table(result, 'chembl_ligands')

    assert ligands['human_target_count'].isna().all()


# ------------------------------------------------------------ species context

def test_an_organism_assay_in_the_species_is_phenotypic_context(run):
    phenotype = _table(run, 'chembl_cellular_organism_activities')
    ligands = _table(run, 'chembl_ligands').set_index('compound_id')

    assert phenotype['activity_id'].tolist() == [5]
    assert phenotype.loc[0, 'evidence_scope'] == 'organism_or_cellular_not_attributed_to_protein'
    assert ligands.loc['CHEMBL100', 'species_organism_assay_count'] == 1
    assert ligands.loc['CHEMBL100', 'species_no_molecular_target_assay_count'] == 1
    assert ligands.loc['CHEMBL200', 'species_organism_assay_count'] == 0


def test_measurements_in_other_species_are_not_context(run):
    context = _table(run, 'chembl_species_context_all')

    assert 6 not in set(context['activity_id'])     # E. coli
    assert 4 not in set(context['activity_id'])     # human


def test_the_molecular_targets_of_each_compound_in_the_species_are_listed(run):
    ligands = _table(run, 'chembl_ligands').set_index('compound_id')

    assert ligands.loc['CHEMBL100', 'species_molecular_target_ids'] == 'CHEMBL_T1;CHEMBL_T5'
    assert ligands.loc['CHEMBL100', 'species_molecular_target_count'] == 2
    assert ligands.loc['CHEMBL200', 'species_molecular_target_ids'] == 'CHEMBL_T1'


def test_species_context_can_be_switched_off(database, tmp_path):
    result = _run(database, tmp_path / 'out', include_species_context=False)

    assert _table(result, 'chembl_species_context').empty
    assert _table(result, 'chembl_ligands')['species_organism_assay_count'].isna().all()


def test_species_context_needs_an_explicit_compound_selection(database):
    connection = sqlite3.connect(database)
    targets = pd.DataFrame({'tid': [1]})
    try:
        with pytest.raises(ValueError, match='explicit compound selection'):
            chembl._activities(connection, targets, species_taxids=[PAERUGINOSA])
    finally:
        connection.close()


# ------------------------------------------------------------ run bookkeeping

def test_the_run_is_recorded_as_completed_with_its_release(run):
    metadata = json.loads((run['output_dir'] / 'run_metadata.json').read_text())

    assert metadata['status'] == 'completed'
    assert metadata['chembl_release'] == ['ChEMBL_35']
    assert metadata['counts']['activities'] == 3
    assert metadata['counts']['activities_before_filters'] == 4
    assert metadata['taxonomy']['method'] == 'explicit_taxids'


def test_an_unchanged_run_is_reused(database, tmp_path):
    first = _run(database, tmp_path / 'out')
    (first['output_dir'] / 'chembl_targets.tsv').write_text('sentinel\n')

    second = _run(database, tmp_path / 'out')

    assert second['metadata']['started_at'] == first['metadata']['started_at']
    assert (second['output_dir'] / 'chembl_targets.tsv').read_text() == 'sentinel\n'


def test_a_changed_option_runs_again(database, tmp_path):
    first = _run(database, tmp_path / 'out')

    second = _run(database, tmp_path / 'out', direct_only=True)

    assert second['metadata']['cache_key'] != first['metadata']['cache_key']
    assert sorted(_table(second, 'chembl_activities')['activity_id']) == [1, 7]


def test_a_failed_run_is_recorded_as_failed(tmp_path):
    database = _build(tmp_path / 'broken.db', omit_table='docs')

    with pytest.raises(ValueError, match='docs missing'):
        _run(database, tmp_path / 'out')

    metadata = json.loads((tmp_path / 'out' / 'run_metadata.json').read_text())
    assert metadata['status'] == 'failed'
    assert 'docs' in metadata['error']


@pytest.mark.parametrize('kwargs,message', [
    ({'min_confidence_score': 10}, 'between 0 and 9'),
])
def test_invalid_options_are_refused_before_reading(database, tmp_path, kwargs, message):
    with pytest.raises(ValueError, match=message):
        _run(database, tmp_path / 'out', **kwargs)


def test_a_missing_database_is_refused(tmp_path):
    with pytest.raises(FileNotFoundError):
        _run(tmp_path / 'absent.db', tmp_path / 'out')


# ------------------------------------------------------------ genome mapping

HAS_BLAST = all((Path(sys.prefix) / 'bin' / tool).is_file() for tool in ('blastp', 'makeblastdb'))


@pytest.fixture
def proteins(tmp_path):
    path = tmp_path / 'proteins.faa'
    path.write_text(''.join(f'>{gene}\n{SEQUENCES[gene]}\n'
                            for gene in ('SYN_0001', 'SYN_0002', 'SYN_0005')))
    return path


@pytest.mark.skipif(not HAS_BLAST, reason='blastp and makeblastdb not in this environment')
def test_each_locus_is_summarised_from_the_targets_it_maps_to(database, proteins, tmp_path):
    result = _run(database, tmp_path / 'out', proteins_fasta=proteins)

    summary = result['summary'].set_index('gene')
    assert summary.loc['SYN_0001', 'chembl_status'] == 'found'
    assert summary.loc['SYN_0001', 'chembl_compounds'] == 'CHEMBL100;CHEMBL200'
    assert summary.loc['SYN_0002', 'chembl_compounds'] == 'CHEMBL100'
    assert summary.loc['SYN_0005', 'chembl_status'] == 'no_target_mapping'
    assert summary.loc['SYN_0005', 'chembl_compound_count'] == 0

    levels = _table(result, 'chembl_evidence_levels')
    syn1 = levels[levels['gene'] == 'SYN_0001'].set_index('evidence_level')
    assert syn1.loc['direct_identical_sequence', 'chembl_compounds'] == 'CHEMBL100'
    assert syn1.loc['homology_identical_sequence', 'chembl_compounds'] == 'CHEMBL200'


@pytest.mark.skipif(not HAS_BLAST, reason='blastp and makeblastdb not in this environment')
def test_another_target_of_the_same_compound_is_named_by_the_locus_it_maps_to(
        database, proteins, tmp_path):
    result = _run(database, tmp_path / 'out', proteins_fasta=proteins)

    other = _table(result, 'chembl_other_target_context')
    pairs = {(row.gene, row.compound_id, row.other_target_chembl_id): row
             for row in other.itertuples()}
    syn1 = pairs[('SYN_0001', 'CHEMBL100', 'CHEMBL_T5')]
    assert syn1.relationship_to_reference == 'different_mapped_locus'
    assert syn1.other_mapped_genes == 'SYN_0002'
    # A locus is never listed as an "other" target of itself.
    assert ('SYN_0001', 'CHEMBL100', 'CHEMBL_T1') not in pairs
    assert pairs[('SYN_0002', 'CHEMBL100', 'CHEMBL_T1')].other_mapped_genes == 'SYN_0001'


@pytest.mark.parametrize('kwargs', [{'min_identity': 0}, {'min_coverage': 101}, {'threads': 0}])
def test_mapping_refuses_thresholds_outside_their_range(proteins, tmp_path, kwargs):
    with pytest.raises(ValueError, match='Identity/coverage'):
        chembl.map_proteins(proteins, pd.DataFrame(columns=chembl.DONOR_COLUMNS), tmp_path, **kwargs)


def test_mapping_refuses_duplicate_locus_tags(tmp_path):
    fasta = tmp_path / 'dup.faa'
    fasta.write_text('>A\nMKV\n>A\nMKL\n')

    with pytest.raises(ValueError, match='unique locus_tag'):
        chembl.map_proteins(fasta, pd.DataFrame(columns=chembl.DONOR_COLUMNS), tmp_path)


def test_mapping_without_usable_donor_sequences_maps_nothing(proteins, tmp_path):
    donors = pd.DataFrame([{**dict.fromkeys(chembl.DONOR_COLUMNS), 'donor_id': 1,
                            'sequence': 'ACGTACGTAC'}])   # nucleotides, not protein

    mapping, genes = chembl.map_proteins(proteins, donors, tmp_path / 'map')

    assert mapping.empty
    assert genes == ['SYN_0001', 'SYN_0002', 'SYN_0005']


# ------------------------------------------------------------ taxid expansion

def _taxonomy(directory, nodes, merged=()):
    directory.mkdir()
    (directory / 'nodes.dmp').write_text(''.join(f'{c}\t|\t{p}\t|\tspecies\t|\n' for c, p in nodes))
    if merged:
        (directory / 'merged.dmp').write_text(''.join(f'{o}\t|\t{n}\t|\n' for o, n in merged))
    (directory / 'names.dmp').write_text('287\t|\tPseudomonas aeruginosa\t|\t\t|\tscientific name\t|\n')
    return directory


@pytest.fixture
def no_taxonkit(monkeypatch):
    monkeypatch.setattr(bindingdb, '_environment_tool', lambda *a, **k: None)


def test_a_species_expands_to_every_descendant(tmp_path, no_taxonkit):
    directory = _taxonomy(tmp_path / 'tax', [(1, 1), (286, 1), (287, 286), (208964, 287),
                                             (1000, 208964), (999, 286)])

    taxids, metadata = bindingdb.expand_taxids(287, directory)

    assert taxids == [287, 1000, 208964]
    assert metadata['method'] == 'ncbi_nodes'
    assert metadata['descendants_verified'] is True
    assert metadata['scientific_name'] == 'Pseudomonas aeruginosa'


def test_a_merged_taxid_is_followed_to_its_replacement(tmp_path, no_taxonkit):
    directory = _taxonomy(tmp_path / 'tax', [(1, 1), (287, 1), (208964, 287)], merged=[(5, 287)])

    taxids, metadata = bindingdb.expand_taxids(5, directory)

    assert taxids == [287, 208964]
    assert (metadata['requested_taxid'], metadata['resolved_taxid']) == (5, 287)


def test_an_unknown_taxid_is_an_error(tmp_path, no_taxonkit):
    directory = _taxonomy(tmp_path / 'tax', [(1, 1), (287, 1)])

    with pytest.raises(ValueError, match='Unknown or deleted'):
        bindingdb.expand_taxids(4242, directory)


def test_a_merge_cycle_is_an_error(tmp_path, no_taxonkit):
    directory = _taxonomy(tmp_path / 'tax', [(1, 1)], merged=[(5, 6), (6, 5)])

    with pytest.raises(ValueError, match='Cycle'):
        bindingdb.expand_taxids(5, directory)


def test_without_taxonomy_files_expansion_is_never_skipped(tmp_path):
    with pytest.raises(FileNotFoundError, match='never silently skipped'):
        bindingdb.expand_taxids(287, tmp_path / 'missing')


@pytest.mark.parametrize('taxid,taxids', [(0, None), (True, None), (287, [0])])
def test_taxids_must_be_positive_integers(taxid, taxids):
    with pytest.raises(ValueError, match='positive'):
        bindingdb.expand_taxids(taxid, None, taxids)
