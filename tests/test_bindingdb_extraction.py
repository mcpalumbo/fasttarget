"""BindingDB from the MySQL dump to the per-locus summary.

tests/test_bindingdb.py covers the value parser and best-hit selection. This file
writes a tiny mysqldump, lets prepare_bindingdb import it, and runs the
extraction on the result, so the SQL that picks targets, measurements, ligands
and human evidence is exercised. The dump holds:

    polymer 1  P. aeruginosa  sequence of SYN_0001      Ki + IC50, an empty record, an ITC
    polymer 2  P. aeruginosa  a nucleotide string       not a protein: never selected
    polymer 3  human                                     IC50 of compound 10
    polymer 4  E. coli                                   outside the taxids
    complex 1  human polymer 5 + polymer 6 of no taxid  IC50 of compound 10
"""

import json
import sqlite3
import sys
from pathlib import Path

import pandas as pd
import pytest

from ftscripts import bindingdb
from conftest import SEQUENCES

HUMAN_SEQUENCE = 'MDEKQLRSGTPAVWYFHNICMDEKQLRSGTPAVWYFHNICMDEKQLRSGTPAVWYFHNIC'
HUMAN_SUBUNIT = 'MPPQQRRSSTTVVWWYYAACCPPQQRRSSTTVVWWYYAACCPPQQRRSSTTVVWWYYAACC'
ECOLI_SEQUENCE = 'MWWPPGGHHKKRRDDEEWWPPGGHHKKRRDDEEWWPPGGHHKKRRDDEEWWPPGGHHKKR'

TABLES = {
    'polymer': (['polymerid', 'unpid1', 'unpid2', 'display_name', 'scientific_name',
                 'source_organism', 'taxid', 'type', 'sequence', 'chembl_id'], ['polymerid'], [
        (1, 'Q00001', None, 'Enzyme A', 'Pseudomonas aeruginosa', None, '287', 'Enzyme', SEQUENCES['SYN_0001'], None),
        (2, None, None, 'Aptamer', 'Pseudomonas aeruginosa', None, '287', 'Enzyme', 'ACGTACGTACGTACGT', None),
        (3, 'P00003', None, 'Human enzyme', 'Homo sapiens', None, '9606', 'Enzyme', HUMAN_SEQUENCE, None),
        (4, 'P00004', None, 'E. coli enzyme', 'Escherichia coli', None, '562', 'Enzyme', ECOLI_SEQUENCE, None),
        (5, 'P00005', None, 'Human subunit', 'Homo sapiens', None, ' 9606 ', 'Enzyme', HUMAN_SUBUNIT, None),
        (6, None, None, 'Unknown subunit', None, None, None, 'Enzyme', HUMAN_SUBUNIT, None),
    ]),
    'monomer': (['monomerid', 'display_name', 'chembl_id', 'inchi_key', 'inchi', 'smiles_string'], ['monomerid'], [
        (10, "Compound 'A'", 'CHEMBL10', 'KEY10', 'InChI=10', 'CCO'),
        (11, 'Compound B', None, 'KEY11', 'InChI=11', 'CCN'),
        (12, 'Compound C', None, 'KEY12', 'InChI=12', 'CCC'),
    ]),
    'enzyme_reactant_set': (['reactant_set_id', 'entryid', 'enzyme_polymerid', 'enzyme_complexid',
                             'inhibitor_monomerid'], ['reactant_set_id'], [
        (1, 100, 1, 0, 10),
        (2, 100, 1, 0, 11),
        (3, 101, 3, 0, 10),
        (4, 102, 4, 0, 12),
        (5, 103, None, 1, 10),
        (6, 100, 2, 0, 12),
    ]),
    'ki_result': (['ki_result_id', 'reactant_set_id', 'entryid', 'assayid', 'ki', 'ki_uncert', 'kd',
                   'kd_uncert', 'ic50', 'ic50_uncert', 'ec50', 'ec50_uncert'], ['ki_result_id'], [
        (1, 1, 100, 1, '12.5', None, None, None, '1000', '>', None, None),
        (2, 2, 100, 1, None, None, None, None, None, None, None, None),
        (3, 3, 101, 1, None, None, None, None, '50', None, None, None),
        (4, 4, 102, 1, '7', None, None, None, None, None, None, None),
        (5, 5, 103, 1, None, None, None, None, '5', None, None, None),
        (6, 6, 100, 1, '3', None, None, None, None, None, None, None),
    ]),
    'assay': (['assayid', 'entryid', 'assay_name', 'description'], ['assayid', 'entryid'], [
        (1, 100, 'Enzyme assay', 'Inhibition'), (1, 101, 'Human assay', 'Inhibition'),
        (1, 102, 'Coli assay', 'Inhibition'), (1, 103, 'Complex assay', 'Inhibition'),
    ]),
    'entry_citation': (['entryid', 'articleid'], [], [(100, 1), (101, 2)]),
    'article': (['articleid', 'title', 'doi'], ['articleid'], [(1, 'Paper one', '10.1/one'),
                                                               (2, 'Paper two', '10.1/two')]),
    'complex': (['complexid', 'display_name'], ['complexid'], [(1, 'Human complex')]),
    'complex_component': (['componentid', 'complexid', 'polymerid', 'monomerid'], ['componentid'], [
        (1, 1, 5, None), (2, 1, 6, None)]),
    'itc_result_a_b_ab': (['itc_result_a_b_ab_id', 'entryid', 'cell_polymerid', 'syr_polymerid',
                           'cell_complexid', 'syr_complexid', 'cell_monomerid', 'syr_monomerid',
                           'k', 'k_uncert', 'comments'], ['itc_result_a_b_ab_id'], [
        (1, 100, 1, None, 0, 0, None, 11, '1.2E6', None, 'calorimetry'),
    ]),
}
INTEGER = {'polymerid', 'monomerid', 'reactant_set_id', 'entryid', 'enzyme_polymerid', 'enzyme_complexid',
           'inhibitor_monomerid', 'ki_result_id', 'assayid', 'articleid', 'complexid', 'componentid',
           'itc_result_a_b_ab_id', 'cell_polymerid', 'syr_polymerid', 'cell_complexid', 'syr_complexid',
           'cell_monomerid', 'syr_monomerid'}


def _literal(value):
    if value is None:
        return 'NULL'
    if isinstance(value, int):
        return str(value)
    return "'" + str(value).replace('\\', '\\\\').replace("'", "\\'") + "'"


def _dump(path, tables=TABLES, completed=True, extra=''):
    lines = ['-- MySQL dump 10.13', '']
    for table, (columns, primary, rows) in tables.items():
        lines.append(f'CREATE TABLE `{table}` (')
        for column in columns:
            kind = 'int' if column in INTEGER else 'varchar(1000)'
            lines.append(f'  `{column}` {kind} DEFAULT NULL,')
        if primary:
            lines.append('  PRIMARY KEY (' + ','.join(f'`{c}`' for c in primary) + ')')
        lines.append(') ENGINE=InnoDB DEFAULT CHARSET=utf8mb4;')
        if rows:
            values = ','.join('(' + ','.join(_literal(v) for v in row) + ')' for row in rows)
            lines.append(f'INSERT INTO `{table}` VALUES {values};')
    lines.append(extra)
    if completed:
        lines.append('-- Dump completed on 2026-11-01 12:00:00')
    path.write_text('\n'.join(lines) + '\n', encoding='utf-8')
    return path


@pytest.fixture
def dump(tmp_path):
    return _dump(tmp_path / 'BDB-mySQL_All_202611.dmp')


def _run(database, output, **kwargs):
    kwargs.setdefault('taxids', [287])
    return bindingdb.run_bindingdb(database, 287, output, **kwargs)


def _table(result, name):
    return pd.read_csv(result['output_dir'] / f'{name}.tsv', sep='\t')


@pytest.fixture
def run(dump, tmp_path):
    return _run(dump, tmp_path / 'out', include_human=True)


# ------------------------------------------------------------ preparation

def test_the_dump_is_imported_with_its_row_counts(dump):
    database = bindingdb.prepare_bindingdb(dump)

    assert database == dump.with_suffix('.sqlite')
    manifest = json.loads(database.with_suffix('.sqlite.metadata.json').read_text())
    assert manifest['row_counts']['polymer'] == 6
    assert manifest['row_counts']['ki_result'] == 6
    assert manifest['integrity_check'] == 'ok'
    connection = sqlite3.connect(database)
    try:
        name = connection.execute('SELECT display_name FROM monomer WHERE monomerid=10').fetchone()[0]
        missing = connection.execute('SELECT taxid FROM polymer WHERE polymerid=6').fetchone()[0]
    finally:
        connection.close()
    assert name == "Compound 'A'"      # the escaped quote is decoded
    assert missing is None             # NULL stays NULL, not the string 'NULL'


def test_a_prepared_database_is_reused_for_the_same_dump(dump):
    first = bindingdb.prepare_bindingdb(dump)
    stamp = first.stat().st_mtime_ns

    again = bindingdb.prepare_bindingdb(dump)

    assert again == first
    assert again.stat().st_mtime_ns == stamp


def test_a_prepared_database_from_another_dump_is_not_overwritten(dump):
    bindingdb.prepare_bindingdb(dump)
    _dump(dump, extra='-- a different release')

    with pytest.raises(ValueError, match='does not match this dump'):
        bindingdb.prepare_bindingdb(dump)


def test_a_truncated_dump_leaves_no_database(tmp_path):
    dump = _dump(tmp_path / 'cut.dmp', completed=False)

    with pytest.raises(ValueError, match='completion marker'):
        bindingdb.prepare_bindingdb(dump)

    assert not dump.with_suffix('.sqlite').exists()
    assert not (tmp_path / 'cut.sqlite.part').exists()


def test_a_dump_without_a_required_table_is_refused(tmp_path):
    tables = {name: spec for name, spec in TABLES.items() if name != 'ki_result'}
    dump = _dump(tmp_path / 'partial.dmp', tables=tables)

    with pytest.raises(ValueError, match='Missing BindingDB tables'):
        bindingdb.prepare_bindingdb(dump)


def test_a_row_with_the_wrong_width_is_refused(tmp_path):
    columns, primary, rows = TABLES['article']
    tables = dict(TABLES, article=(columns, primary, [(1, 'Paper one')]))
    dump = _dump(tmp_path / 'narrow.dmp', tables=tables)

    with pytest.raises(ValueError, match='Column mismatch in article'):
        bindingdb.prepare_bindingdb(dump)


def test_the_database_cannot_overwrite_its_dump(dump):
    with pytest.raises(ValueError, match='must differ'):
        bindingdb.prepare_bindingdb(dump, dump)


# ------------------------------------------------------------ extraction

def test_only_protein_sequences_of_the_taxids_are_targets(run):
    proteins = _table(run, 'bindingdb_proteins')

    assert proteins['polymerid'].tolist() == [1]
    assert (run['output_dir'] / 'bindingdb_proteins.faa').read_text() == f">BDBP1\n{SEQUENCES['SYN_0001']}\n"


def test_each_endpoint_of_a_measurement_is_a_row_with_its_own_status(run):
    activities = _table(run, 'bindingdb_activities')
    ki1 = activities[activities['measurement_id'] == 'ki:1'].set_index('endpoint')

    assert sorted(ki1.index) == ['IC50', 'KI']
    assert ki1.loc['KI', 'value_status'] == 'exact'
    assert ki1.loc['KI', 'pactivity'] == pytest.approx(9 - 1.09691, abs=1e-4)
    assert ki1.loc['IC50', 'relation'] == '>'
    assert ki1.loc['IC50', 'value_status'] == 'bound_or_approximate'
    assert pd.isna(ki1.loc['IC50', 'pactivity'])


def test_a_record_with_no_value_is_kept_as_missing(run):
    activities = _table(run, 'bindingdb_activities')
    empty = activities[activities['measurement_id'] == 'ki:2'].iloc[0]

    assert empty['endpoint'] == 'OTHER'
    assert empty['value_status'] == 'missing'


def test_itc_is_kept_in_its_source_units(run):
    activities = pd.read_csv(run['output_dir'] / 'bindingdb_activities.tsv', sep='\t',
                             dtype={'value_raw': str})
    itc = activities[activities['measurement_source'] == 'itc_result_a_b_ab'].iloc[0]

    assert itc['compound_id'] == 'BDBM11'
    assert itc['value_raw'] == '1.2E6'
    assert itc['value_status'] == 'source_units_not_normalized'


def test_activities_of_other_species_and_of_non_proteins_are_excluded(run):
    activities = _table(run, 'bindingdb_activities')

    assert set(activities['measurement_id']) == {'ki:1', 'ki:2', 'itc:100:1'}


def test_ligands_count_measurements_not_endpoint_rows(run):
    ligands = _table(run, 'bindingdb_ligands').set_index('compound_id')

    assert sorted(ligands.index) == ['BDBM10', 'BDBM11']
    assert ligands.loc['BDBM10', 'bacterial_measurement_count'] == 1
    assert ligands.loc['BDBM10', 'bacterial_quantitative_measurement_count'] == 1
    assert ligands.loc['BDBM11', 'bacterial_measurement_count'] == 2
    assert ligands.loc['BDBM11', 'bacterial_quantitative_measurement_count'] == 0
    assert ligands.loc['BDBM10', 'display_name'] == "Compound 'A'"


def test_human_proteins_and_complexes_are_counted_separately(run):
    ligands = _table(run, 'bindingdb_ligands').set_index('compound_id')

    assert ligands.loc['BDBM10', 'human_target_count'] == 2
    assert ligands.loc['BDBM10', 'human_protein_target_count'] == 1
    assert ligands.loc['BDBM10', 'human_complex_target_count'] == 1
    assert ligands.loc['BDBM10', 'human_measurement_count'] == 2
    assert ligands.loc['BDBM11', 'human_target_count'] == 0


def test_a_complex_with_an_unannotated_subunit_says_so(run):
    complexes = _table(run, 'bindingdb_human_complexes').iloc[0]

    assert complexes['human_scope'] == 'partially_unknown'
    assert complexes['human_component_count'] == 1
    assert complexes['unknown_taxid_component_count'] == 1
    assert len(_table(run, 'bindingdb_human_complex_components')) == 2


def test_cross_activity_pairs_the_bacterial_and_human_targets(run):
    cross = _table(run, 'bindingdb_human_crossactivity')

    assert set(zip(cross['compound_id'], cross['bacterial_polymerid'], cross['human_target_id'])) == {
        ('BDBM10', 1, 'BDBP3'), ('BDBM10', 1, 'BDBC1')}


def test_without_human_the_human_outputs_are_emptied(dump, tmp_path):
    _run(dump, tmp_path / 'out', include_human=True)

    result = _run(dump, tmp_path / 'out', include_human=False)

    assert _table(result, 'bindingdb_human_activities').empty
    assert _table(result, 'bindingdb_ligands')['human_target_count'].isna().all()


def test_references_are_those_of_the_selected_entries(run):
    references = _table(run, 'bindingdb_references')

    assert set(references['doi']) == {'10.1/one', '10.1/two'}


def test_the_run_records_its_counts_and_preparation(run):
    metadata = json.loads((run['output_dir'] / 'run_metadata.json').read_text())

    assert metadata['status'] == 'completed'
    assert metadata['counts']['targets'] == 1
    assert metadata['counts']['measurements'] == 3
    assert metadata['counts']['human_complex_targets'] == 1
    assert metadata['database_preparation']['row_counts']['polymer'] == 6


def test_a_ligand_missing_from_the_monomer_table_fails_the_run(tmp_path):
    columns, primary, rows = TABLES['monomer']
    tables = dict(TABLES, monomer=(columns, primary, [row for row in rows if row[0] != 11]))
    dump = _dump(tmp_path / 'gap.dmp', tables=tables)

    with pytest.raises(ValueError, match='missing from the monomer table'):
        _run(dump, tmp_path / 'out')

    metadata = json.loads((tmp_path / 'out' / 'run_metadata.json').read_text())
    assert metadata['status'] == 'failed'


def test_an_unknown_target_kind_is_refused(dump):
    database = bindingdb.prepare_bindingdb(dump)
    connection = sqlite3.connect(database)
    try:
        with pytest.raises(ValueError, match='target_kind'):
            bindingdb._activities(connection, pd.DataFrame({'polymerid': [1]}), target_kind='cell')
    finally:
        connection.close()


# ------------------------------------------------------------ genome mapping

HAS_BLAST = all((Path(sys.prefix) / 'bin' / tool).is_file() for tool in ('blastp', 'makeblastdb'))


@pytest.mark.skipif(not HAS_BLAST, reason='blastp and makeblastdb not in this environment')
def test_each_locus_is_summarised_from_the_targets_it_maps_to(dump, tmp_path):
    proteins = tmp_path / 'proteins.faa'
    proteins.write_text(''.join(f'>{g}\n{SEQUENCES[g]}\n' for g in ('SYN_0001', 'SYN_0002')))

    result = _run(dump, tmp_path / 'out', proteins_fasta=proteins)

    summary = result['summary'].set_index('gene')
    assert summary.loc['SYN_0001', 'bindingdb_status'] == 'found'
    assert summary.loc['SYN_0001', 'bindingdb_compounds'] == 'BDBM10;BDBM11'
    assert summary.loc['SYN_0001', 'bindingdb_target_count'] == 1
    assert summary.loc['SYN_0002', 'bindingdb_status'] == 'no_target_mapping'
    mapping = _table(result, 'bindingdb_mapping').iloc[0]
    assert (mapping['gene'], mapping['polymerid'], mapping['identity']) == ('SYN_0001', 1, 100.0)
