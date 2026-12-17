"""The per-gene structure table the pipeline hands to the final merge.

Which structure becomes the reference is covered by test_structure_selection.py.
These tests cover the step after it: turning the chosen reference and the merged
pocket data into the columns of <organism>_final_structure_summary.tsv, which
goes straight into the results table, and into the structure report.
"""

import os
import re

import pandas as pd
import pytest

from conftest import GENES
from ftscripts import files, structures


SUMMARY_COLUMNS = ['locus_tag', 'uniprot_id', 'structure_type', 'structure_id', 'method',
                   'resolution', 'chain', 'residue_range', 'coverage', 'sequence_length',
                   'is_reference', 'plddt']


def _summary(structure_dir, locus, rows):
    """Write a locus structure summary from partial rows."""
    locus_dir = os.path.join(structure_dir, locus)
    os.makedirs(locus_dir, exist_ok=True)
    full = []
    for row in rows:
        entry = dict.fromkeys(SUMMARY_COLUMNS)
        entry.update(locus_tag=locus, method='X-ray', chain='A', coverage=100.0,
                     sequence_length=60, is_reference=False)
        entry.update(row)
        full.append(entry)
    pd.DataFrame(full, columns=SUMMARY_COLUMNS).to_csv(
        os.path.join(locus_dir, f'{locus}_structure_summary.tsv'), sep='\t', index=False)


def _pocket(score_key, score, pocket='Pocket 1', mean_plddt=None, frac_plddt_lt50=None):
    """One best-pocket entry, with the pLDDT cutoff the caches are keyed on."""
    return {score_key: score, 'pocket': pocket, 'mean_plddt': mean_plddt,
            'frac_plddt_lt50': frac_plddt_lt50,
            'plddt_cutoff': structures.POCKET_MIN_MEAN_PLDDT}


def _merged(structure_dir, organism_name, data):
    files.dict_to_json(structure_dir, f'{organism_name}_structure_data.json', data)


def _mapping(structure_dir, organism_name, mapping):
    uniprot_dir = os.path.join(structure_dir, 'uniprot_files')
    os.makedirs(uniprot_dir, exist_ok=True)
    files.dict_to_json(uniprot_dir, f'uniprot_{organism_name}_id_mapping.json', mapping)


@pytest.fixture
def structure_dir(organism):
    output_path, organism_name = organism
    return os.path.join(output_path, organism_name, 'structures')


def _table(organism, **kwargs):
    output_path, organism_name = organism
    return structures.final_structure_table(output_path, organism_name, **kwargs)


def _row(table, gene):
    rows = table[table['gene'] == gene]
    assert len(rows) == 1
    return rows.iloc[0]


# ---------------------------------------------------------------- default mode


def test_every_annotated_gene_has_a_row_whatever_was_found(organism, structure_dir):
    """The table is joined to the other modules by gene, so a gene with no
    structure needs a row with empty columns, not a missing row."""
    gene = GENES[0]
    _summary(structure_dir, gene, [
        {'uniprot_id': 'P1', 'structure_type': 'PDB', 'structure_id': '1ABC', 'resolution': 2.0,
         'is_reference': True},
    ])
    _merged(structure_dir, organism[1], {gene: {'fpocket_best_pockets': {'1ABC': _pocket('maxDS', 0.42)}}})

    table = _table(organism)

    assert list(table['gene']) == GENES
    assert _row(table, gene)['druggability_score'] == 0.42
    for other in GENES[1:]:
        row = _row(table, other)
        assert pd.isna(row['structure'])
        assert pd.isna(row['druggability_score'])
        assert pd.isna(row['fpocket_pocket'])


def test_a_gene_without_a_structure_leaves_the_column_empty_not_the_word_none(organism, structure_dir):
    """This column reaches the results table, where the string 'None' would read
    as a structure named None rather than as a gene without one."""
    _merged(structure_dir, organism[1], {})

    table = _table(organism)
    path = os.path.join(structure_dir, f'{organism[1]}_final_structure_summary.tsv')
    written = pd.read_csv(path, sep='\t', dtype={'structure': str}, keep_default_na=False,
                          na_values=[''])

    assert table['structure'].isna().all()
    assert written['structure'].isna().all()
    assert 'None' not in open(path).read()


def test_the_pockets_reported_are_the_reference_structures(organism, structure_dir):
    """A locus keeps the pocket folders of structures that were references
    before, and their scores must not be the ones reported."""
    gene = GENES[0]
    _summary(structure_dir, gene, [
        {'uniprot_id': 'P1', 'structure_type': 'PDB', 'structure_id': '1ABC', 'resolution': 2.0,
         'is_reference': True},
        {'uniprot_id': 'P1', 'structure_type': 'AlphaFold', 'structure_id': 'P1'},
    ])
    _merged(structure_dir, organism[1], {gene: {
        'fpocket_best_pockets': {'1ABC': _pocket('maxDS', 0.30, 'Pocket 2'),
                                 'P1': _pocket('maxDS', 0.95, 'Pocket 7')},
        'p2rank_best_pockets': {'1ABC': _pocket('max_probability', 0.11, 'Pocket pocket1'),
                                'P1': _pocket('max_probability', 0.99, 'Pocket pocket9')},
    }})

    row = _row(_table(organism), gene)

    assert row['structure'] == '1ABC'
    assert row['druggability_score'] == 0.30
    assert row['fpocket_pocket'] == 'Pocket 2'
    assert row['p2rank_probability'] == 0.11
    assert row['p2rank_pocket'] == 'Pocket pocket1'


def test_an_alphafold_reference_takes_the_pockets_keyed_by_its_accession(organism, structure_dir):
    """Pocket data is keyed by PDB code for experimental structures and by UniProt
    accession for models, so the key follows the structure type."""
    gene = GENES[0]
    # The AlphaFold entry id of the summary is not always the accession the model
    # file and its pocket folder are named after.
    _summary(structure_dir, gene, [
        {'uniprot_id': 'P1', 'structure_type': 'PDB', 'structure_id': '1ABC', 'resolution': 2.0},
        {'uniprot_id': 'P1', 'structure_type': 'AlphaFold', 'structure_id': 'AFDB_1',
         'is_reference': True},
    ])
    _merged(structure_dir, organism[1], {gene: {
        'fpocket_best_pockets': {'1ABC': _pocket('maxDS', 0.30),
                                 'AFDB_1': _pocket('maxDS', 0.10),
                                 'P1': _pocket('maxDS', 0.95, mean_plddt=82.5,
                                               frac_plddt_lt50=0.08)},
    }})

    row = _row(_table(organism), gene)

    assert row['structure'] == 'AFDB_1'
    assert row['druggability_score'] == 0.95
    assert row['fpocket_mean_plddt'] == 82.5
    assert row['fpocket_frac_plddt_lt50'] == 0.08


def test_an_experimental_reference_leaves_the_pocket_plddt_empty(organism, structure_dir):
    """There is no pLDDT to report for a crystal structure, and a zero there would
    read as a badly modelled pocket."""
    gene = GENES[0]
    _summary(structure_dir, gene, [
        {'uniprot_id': 'P1', 'structure_type': 'PDB', 'structure_id': '1ABC', 'resolution': 2.0,
         'is_reference': True},
    ])
    _merged(structure_dir, organism[1], {gene: {
        'fpocket_best_pockets': {'1ABC': _pocket('maxDS', 0.42)},
        'p2rank_best_pockets': {'1ABC': _pocket('max_probability', 0.77)},
    }})

    row = _row(_table(organism), gene)

    assert row['druggability_score'] == 0.42
    for column in structures.POCKET_PLDDT_COLUMNS:
        assert pd.isna(row[column])


def test_a_search_that_found_no_pockets_is_recorded_as_such(organism, structure_dir):
    """'No_pockets' means the search ran and found nothing, which is not the same
    as a gene whose structure was never searched."""
    gene = GENES[0]
    _summary(structure_dir, gene, [
        {'uniprot_id': 'P1', 'structure_type': 'PDB', 'structure_id': '1ABC', 'resolution': 2.0,
         'is_reference': True},
    ])
    _merged(structure_dir, organism[1], {gene: {
        'fpocket_best_pockets': {'1ABC': 'No_pockets'},
        'p2rank_best_pockets': {'1ABC': 'No_pockets'},
    }})

    row = _row(_table(organism), gene)

    assert row['fpocket_pocket'] == 'No_pockets'
    assert row['p2rank_pocket'] == 'No_pockets'
    assert pd.isna(row['druggability_score'])
    assert pd.isna(row['p2rank_probability'])


def test_pockets_of_a_structure_that_is_not_the_reference_are_not_reported(organism, structure_dir):
    """Only the reference is scanned in default mode: pocket data under another
    structure's key belongs to a structure the table does not describe."""
    gene = GENES[0]
    _summary(structure_dir, gene, [
        {'uniprot_id': 'P1', 'structure_type': 'PDB', 'structure_id': '1ABC', 'resolution': 2.0,
         'is_reference': True},
    ])
    _merged(structure_dir, organism[1], {gene: {
        'fpocket_best_pockets': {'9XYZ': _pocket('maxDS', 0.95)},
    }})

    row = _row(_table(organism), gene)

    assert row['structure'] == '1ABC'
    assert pd.isna(row['druggability_score'])
    assert pd.isna(row['fpocket_pocket'])


def test_the_accession_of_the_reference_wins_over_the_proteome_mapping(organism, structure_dir, capsys):
    """The pockets were computed on the reference, so the row has to name the
    accession that structure belongs to."""
    gene = GENES[0]
    _mapping(structure_dir, organism[1], {gene: 'P9'})
    _summary(structure_dir, gene, [
        {'uniprot_id': 'P1', 'structure_type': 'AlphaFold', 'structure_id': 'P1',
         'is_reference': True},
    ])
    _merged(structure_dir, organism[1], {gene: {
        'fpocket_best_pockets': {'P1': _pocket('maxDS', 0.42, mean_plddt=90.0)},
    }})

    row = _row(_table(organism), gene)

    assert row['uniprot'] == 'P1'
    assert row['druggability_score'] == 0.42
    assert 'P9' in capsys.readouterr().out


def test_a_gene_with_no_structure_still_carries_its_accession(organism, structure_dir):
    """Without a structure the row is the only record that the gene was mapped."""
    gene = GENES[0]
    _mapping(structure_dir, organism[1], {gene: ['P9', 'P8']})
    _merged(structure_dir, organism[1], {})

    row = _row(_table(organism), gene)

    assert row['uniprot'] == 'P9'
    assert pd.isna(row['structure'])


def test_the_agreement_columns_are_empty_without_pocket_folders(organism, structure_dir):
    """Overlap between the two methods is measured on the pocket residues; with no
    folders to read it is unknown, not zero."""
    gene = GENES[0]
    _summary(structure_dir, gene, [
        {'uniprot_id': 'P1', 'structure_type': 'PDB', 'structure_id': '1ABC', 'resolution': 2.0,
         'is_reference': True},
    ])
    _merged(structure_dir, organism[1], {gene: {
        'fpocket_best_pockets': {'1ABC': _pocket('maxDS', 0.42)},
        'p2rank_best_pockets': {'1ABC': _pocket('max_probability', 0.77)},
    }})

    row = _row(_table(organism), gene)

    for column in structures.POCKET_AGREEMENT_COLUMNS:
        assert pd.isna(row[column])


# ------------------------------------------------------------------- full mode


def test_full_mode_reports_the_best_structure_of_each_method(organism, structure_dir):
    """With every structure scanned, fpocket and P2Rank can disagree on which one
    scores best, and each column has to name the structure its score comes from."""
    gene = GENES[0]
    _summary(structure_dir, gene, [
        {'uniprot_id': 'P1', 'structure_type': 'PDB', 'structure_id': '1ABC', 'resolution': 2.0,
         'is_reference': True},
        {'uniprot_id': 'P2', 'structure_type': 'PDB', 'structure_id': '2DEF', 'resolution': 2.5},
    ])
    _merged(structure_dir, organism[1], {gene: {
        'fpocket_best_pockets': {'1ABC': _pocket('maxDS', 0.42, 'Pocket 2')},
        'p2rank_best_pockets': {'2DEF': _pocket('max_probability', 0.77, 'Pocket pocket3')},
    }})

    row = _row(_table(organism, full_mode=True), gene)

    assert row['best_fpocket_structure'] == '1ABC'
    assert row['druggability_score'] == 0.42
    assert row['fpocket_pocket'] == 'Pocket 2'
    assert row['best_p2rank_structure'] == '2DEF'
    assert row['p2rank_probability'] == 0.77
    assert row['p2rank_pocket'] == 'Pocket pocket3'
    # Both accessions are named, because the two scores come from both structures.
    assert row['uniprot'] == 'P1|P2'
    assert set(str(row['structure']).strip("{}").replace("'", "").split(', ')) == {'1ABC', '2DEF'}


def test_full_mode_does_not_compare_pockets_from_different_structures(organism, structure_dir):
    """The overlap only means something within one structure's numbering."""
    gene = GENES[0]
    _summary(structure_dir, gene, [
        {'uniprot_id': 'P1', 'structure_type': 'PDB', 'structure_id': '1ABC', 'resolution': 2.0,
         'is_reference': True},
        {'uniprot_id': 'P1', 'structure_type': 'PDB', 'structure_id': '2DEF', 'resolution': 2.5},
    ])
    _merged(structure_dir, organism[1], {gene: {
        'fpocket_best_pockets': {'1ABC': _pocket('maxDS', 0.42)},
        'p2rank_best_pockets': {'2DEF': _pocket('max_probability', 0.77)},
    }})

    row = _row(_table(organism, full_mode=True), gene)

    for column in structures.POCKET_AGREEMENT_COLUMNS:
        assert pd.isna(row[column])


# --------------------------------------------------------------------- reuse


def _current_table(structure_dir, organism_name, gene):
    """A finished table, with every column final_structure_table_current checks."""
    columns = (['gene', 'uniprot', 'structure', 'druggability_score', 'fpocket_pocket',
                'p2rank_probability', 'p2rank_pocket']
               + list(structures.POCKET_PLDDT_COLUMNS)
               + list(structures.POCKET_AGREEMENT_COLUMNS))
    row = dict.fromkeys(columns)
    row.update(gene=gene, structure='SENTINEL')
    pd.DataFrame([row], columns=columns).to_csv(
        os.path.join(structure_dir, f'{organism_name}_final_structure_summary.tsv'),
        sep='\t', index=False)


def test_a_finished_table_is_reused(organism, structure_dir):
    """The table is the gate for the whole structure stage: rebuilding it on every
    run would re-read every locus summary for nothing."""
    gene = GENES[0]
    _current_table(structure_dir, organism[1], gene)
    _merged(structure_dir, organism[1], {gene: {
        'fpocket_best_pockets': {'1ABC': _pocket('maxDS', 0.42)},
    }})

    table = _table(organism)

    assert list(table['gene']) == [gene]
    assert table.iloc[0]['structure'] == 'SENTINEL'


def test_a_table_written_before_the_pocket_plddt_columns_is_rebuilt(organism, structure_dir):
    """An older table has no pocket pLDDT, so its scores may come from pockets in
    badly modelled regions."""
    gene = GENES[0]
    path = os.path.join(structure_dir, f'{organism[1]}_final_structure_summary.tsv')
    pd.DataFrame([{'gene': gene, 'uniprot': 'P1', 'structure': 'SENTINEL',
                   'druggability_score': 0.42}]).to_csv(path, sep='\t', index=False)
    _summary(structure_dir, gene, [
        {'uniprot_id': 'P1', 'structure_type': 'PDB', 'structure_id': '1ABC', 'resolution': 2.0,
         'is_reference': True},
    ])
    _merged(structure_dir, organism[1], {gene: {
        'fpocket_best_pockets': {'1ABC': _pocket('maxDS', 0.42)},
    }})

    table = _table(organism)

    assert list(table['gene']) == GENES
    assert table.iloc[0]['structure'] == '1ABC'
    assert all(column in table.columns for column in structures.POCKET_PLDDT_COLUMNS)


def test_merged_pocket_data_written_before_the_plddt_cutoff_is_not_reused(organism, structure_dir):
    """Best pockets chosen without the cutoff are not comparable with current ones."""
    gene = GENES[0]
    stale = {gene: {'fpocket_best_pockets': {'1ABC': {'maxDS': 0.9, 'pocket': 'Pocket 1'}}}}
    _merged(structure_dir, organism[1], stale)

    assert structures._merged_structure_data_current(
        os.path.join(structure_dir, f'{organism[1]}_structure_data.json')) is False

    _merged(structure_dir, organism[1], {gene: {
        'fpocket_best_pockets': {'1ABC': _pocket('maxDS', 0.9)}}})

    assert structures._merged_structure_data_current(
        os.path.join(structure_dir, f'{organism[1]}_structure_data.json')) is True


# -------------------------------------------------------------------- report


def _write_table(structure_dir, organism_name, rows):
    columns = (['gene', 'uniprot', 'structure', 'druggability_score', 'fpocket_pocket',
                'p2rank_probability', 'p2rank_pocket']
               + list(structures.POCKET_PLDDT_COLUMNS)
               + list(structures.POCKET_AGREEMENT_COLUMNS))
    full = []
    for row in rows:
        entry = dict.fromkeys(columns)
        entry.update(row)
        full.append(entry)
    pd.DataFrame(full, columns=columns).to_csv(
        os.path.join(structure_dir, f'{organism_name}_final_structure_summary.tsv'),
        sep='\t', index=False)


def _report(organism, structure_dir):
    path = structures.generate_structure_report(*organism)
    assert path == os.path.join(structure_dir, f'{organism[1]}_STRUCTURE_REPORT.txt')
    return open(path).read()


def _count(report, label):
    """The count on the report line carrying label ('<label>: 4  ( 80.0%)')."""
    for line in report.splitlines():
        if label in line:
            match = re.search(r':\s+(\d+)\s+\(', line)
            assert match, f'no count on {line!r}'
            return int(match.group(1))
    raise AssertionError(f'{label!r} not in the report')


def test_the_report_counts_experimental_and_modelled_structures(organism, structure_dir):
    """A PDB entry id, a UniProt accession and a ColabFold model are told apart by
    the shape of the id, which is all the table carries."""
    _write_table(structure_dir, organism[1], [
        {'gene': GENES[0], 'structure': '1ABC'},
        {'gene': GENES[1], 'structure': '3E59'},
        {'gene': GENES[2], 'structure': 'P12345'},
        {'gene': GENES[3], 'structure': f'CB_{GENES[3]}'},
        {'gene': GENES[4], 'structure': None},
    ])

    report = _report(organism, structure_dir)

    assert _count(report, 'Proteins WITH any structure') == 4
    assert _count(report, 'With PDB structures') == 2
    assert _count(report, 'With AlphaFold structures') == 1
    assert _count(report, 'With ColabFold structures') == 1
    assert _count(report, 'Proteins WITHOUT any structure') == 1


def test_the_report_does_not_count_a_gene_whose_search_found_no_pockets(organism, structure_dir):
    """'No_pockets' is a finished search with no result, and counting it as a
    pocket made the report disagree with the run summary."""
    _write_table(structure_dir, organism[1], [
        {'gene': GENES[0], 'structure': '1ABC', 'fpocket_pocket': 'Pocket 1',
         'p2rank_pocket': 'Pocket pocket1'},
        {'gene': GENES[1], 'structure': '2DEF', 'fpocket_pocket': 'No_pockets',
         'p2rank_pocket': 'No_pockets'},
        {'gene': GENES[2], 'structure': '3GHI', 'fpocket_pocket': 'Pocket 2',
         'p2rank_pocket': 'No_pockets'},
    ])

    report = _report(organism, structure_dir)

    assert _count(report, 'Proteins WITH pockets') == 2
    assert _count(report, 'With FPocket predictions') == 2
    assert _count(report, 'With P2Rank predictions') == 1
    assert _count(report, 'Proteins WITHOUT pockets') == 1


def test_no_report_is_written_without_a_table(organism):
    assert structures.generate_structure_report(*organism) is None


# ------------------------------------------------------- merging pocket runs


def _atom(serial, resnum, bfactor):
    return (f'ATOM  {serial:5d} CA   ALA A{resnum:4d}    '
            f'{0.0:8.3f}{0.0:8.3f}{0.0:8.3f}{1.0:6.2f}{bfactor:6.2f}           C\n')


def _model(path, residues=6, plddt=95.0):
    """A model whose residues all pass the pocket pLDDT cutoff."""
    os.makedirs(os.path.dirname(path), exist_ok=True)
    with open(path, 'w') as handle:
        for resnum in range(1, residues + 1):
            handle.write(_atom(resnum, resnum, plddt))
        handle.write('END\n')


def _fpocket_folder(locus_dir, name, pockets):
    """An fpocket output folder: pockets {number: (druggability, [residues])}."""
    folder = os.path.join(locus_dir, 'pockets', f'{name}_fpocket')
    os.makedirs(os.path.join(folder, 'pockets'), exist_ok=True)
    info = []
    for number, (score, residues) in pockets.items():
        info.append(f'Pocket {number} :\n\tScore : \t0.1\n\tDruggability Score : \t{score:.3f}\n')
        with open(os.path.join(folder, 'pockets', f'pocket{number}_atm.pdb'), 'w') as handle:
            for serial, resnum in enumerate(residues, 1):
                handle.write(_atom(serial, resnum, 0.0))
    with open(os.path.join(folder, f'{name}_info.txt'), 'w') as handle:
        handle.write('\n'.join(info))
    return folder


def _p2rank_folder(locus_dir, name, pockets):
    """A P2Rank output folder: pockets {number: (probability, [residues])}."""
    folder = os.path.join(locus_dir, 'pockets', f'{name}_p2rank')
    os.makedirs(folder, exist_ok=True)
    lines = ['name,rank,score,probability,sas_points,surf_atoms,residue_ids']
    for number, (probability, residues) in pockets.items():
        ids = ' '.join(f'A_{residue}' for residue in residues)
        lines.append(f'pocket{number},{number},10.0,{probability},20,30,{ids}')
    with open(os.path.join(folder, f'{name}.pdb_predictions.csv'), 'w') as handle:
        handle.write('\n'.join(lines) + '\n')
    return folder


def _alphafold_locus(structure_dir, gene, accession='P1'):
    """A locus whose reference is the AlphaFold model of accession."""
    locus_dir = os.path.join(structure_dir, gene)
    _model(os.path.join(locus_dir, accession, f'AF_{accession}.pdb'))
    _summary(structure_dir, gene, [
        {'uniprot_id': accession, 'structure_type': 'AlphaFold', 'structure_id': accession,
         'method': 'AlphaFold', 'is_reference': True},
    ])
    return locus_dir


def _merge(organism, **kwargs):
    output_path, organism_name = organism
    return structures.merge_structure_data(output_path, organism_name, **kwargs)


def test_the_best_pocket_of_each_method_is_merged_under_the_structure(organism, structure_dir):
    """What the final table reads: one best fpocket pocket and one best P2Rank
    pocket per structure, keyed by the structure the scan ran on."""
    gene = GENES[0]
    locus_dir = _alphafold_locus(structure_dir, gene)
    _fpocket_folder(locus_dir, 'AF_P1', {1: (0.30, [1, 2]), 2: (0.80, [3, 4])})
    _p2rank_folder(locus_dir, 'AF_P1', {1: (0.40, [1, 2]), 2: (0.90, [3, 4])})

    merged = _merge(organism)

    assert merged[gene]['fpocket_best_pockets']['P1']['maxDS'] == 0.80
    assert merged[gene]['fpocket_best_pockets']['P1']['pocket'] == 'Pocket 2'
    assert merged[gene]['p2rank_best_pockets']['P1']['max_probability'] == 0.90
    # The per-locus caches are what a later run reuses instead of parsing again.
    pockets_dir = os.path.join(locus_dir, 'pockets')
    assert os.path.isfile(os.path.join(pockets_dir, f'best_DS_fpocket_{gene}.json'))
    assert os.path.isfile(os.path.join(pockets_dir, f'best_prob_p2rank_{gene}.json'))
    assert os.path.isfile(os.path.join(structure_dir, f'{organism[1]}_structure_data.json'))


def test_a_pocket_folder_left_by_a_former_reference_is_ignored(organism, structure_dir):
    """When the reference changes, the old structure's folder stays behind. Its
    score describes a structure the table no longer names."""
    gene = GENES[0]
    locus_dir = _alphafold_locus(structure_dir, gene)
    _model(os.path.join(locus_dir, 'P0', 'AF_P0.pdb'))
    _fpocket_folder(locus_dir, 'AF_P1', {1: (0.30, [1, 2])})
    _fpocket_folder(locus_dir, 'AF_P0', {1: (0.90, [1, 2])})

    merged = _merge(organism)

    assert list(merged[gene]['fpocket_best_pockets']) == ['P1']
    assert merged[gene]['fpocket_best_pockets']['P1']['maxDS'] == 0.30


def test_full_mode_takes_the_best_pocket_across_every_structure(organism, structure_dir):
    """Full mode scans every structure of the locus, so the best score is the best
    of all of them, whichever structure is the reference."""
    gene = GENES[0]
    locus_dir = _alphafold_locus(structure_dir, gene)
    _model(os.path.join(locus_dir, 'P0', 'AF_P0.pdb'))
    _fpocket_folder(locus_dir, 'AF_P1', {1: (0.30, [1, 2])})
    _fpocket_folder(locus_dir, 'AF_P0', {1: (0.90, [1, 2])})

    merged = _merge(organism, full_mode=True)

    best = merged[gene]['fpocket_best_pockets']
    assert list(best) == ['P0']
    assert best['P0']['maxDS'] == 0.90


def test_colabfold_pocket_folders_are_left_out_unless_colabfold_is_enabled(organism, structure_dir):
    """The ColabFold track is a parallel set of results; without the option the run
    did not produce them and the merged data must not carry them."""
    gene = GENES[0]
    locus_dir = _alphafold_locus(structure_dir, gene)
    _fpocket_folder(locus_dir, 'AF_P1', {1: (0.30, [1, 2])})
    _model(os.path.join(locus_dir, f'CB_{gene}.pdb'))
    _fpocket_folder(locus_dir, f'CB_{gene}', {1: (0.90, [1, 2])})

    merged = _merge(organism)
    assert 'fpocket_colabfold_pockets' not in merged[gene]
    assert merged[gene]['fpocket_best_pockets']['P1']['maxDS'] == 0.30

    os.remove(os.path.join(structure_dir, f'{organism[1]}_structure_data.json'))
    merged = _merge(organism, colabfold=True)
    assert 'fpocket_colabfold_pockets' in merged[gene]


def test_a_best_pocket_cache_written_before_the_plddt_cutoff_is_rebuilt(organism, structure_dir):
    """A cached best pocket from before the filter may sit in a disordered region."""
    gene = GENES[0]
    locus_dir = _alphafold_locus(structure_dir, gene)
    _fpocket_folder(locus_dir, 'AF_P1', {1: (0.30, [1, 2]), 2: (0.80, [3, 4])})
    files.dict_to_json(os.path.join(locus_dir, 'pockets'), f'best_DS_fpocket_{gene}.json',
                       {'P1': {'maxDS': 0.99, 'pocket': 'Pocket 9'}})

    merged = _merge(organism)

    assert merged[gene]['fpocket_best_pockets']['P1']['maxDS'] == 0.80
    assert merged[gene]['fpocket_best_pockets']['P1']['plddt_cutoff'] == structures.POCKET_MIN_MEAN_PLDDT


def test_a_best_pocket_cache_with_the_current_cutoff_is_reused(organism, structure_dir):
    """Parsing the fpocket output of every locus again on each run is the cost this
    cache exists to avoid."""
    gene = GENES[0]
    locus_dir = _alphafold_locus(structure_dir, gene)
    _fpocket_folder(locus_dir, 'AF_P1', {1: (0.30, [1, 2])})
    files.dict_to_json(os.path.join(locus_dir, 'pockets'), f'best_DS_fpocket_{gene}.json',
                       {'P1': _pocket('maxDS', 0.55, 'Pocket 4')})

    merged = _merge(organism)

    assert merged[gene]['fpocket_best_pockets']['P1']['maxDS'] == 0.55
    assert merged[gene]['fpocket_best_pockets']['P1']['pocket'] == 'Pocket 4'


def test_a_colabfold_pocket_is_filed_under_the_key_the_final_table_looks_up(
        organism, structure_dir):
    """ColabFold models are written as CB_<locus>_unrelaxed1.pdb, so their pocket
    folders carry that suffix, and the parsers recover the structure id by stripping
    one underscore-separated token. The final table looks the pockets up under
    'CB_<locus>'. If either side changed, every ColabFold gene would come out with
    no pocket and no error.
    """
    gene = GENES[0]
    locus_dir = _alphafold_locus(structure_dir, gene)
    model = f'CB_{gene}_unrelaxed1'
    _model(os.path.join(locus_dir, f'{model}.pdb'))
    _fpocket_folder(locus_dir, model, {1: (0.90, [1, 2])})
    _p2rank_folder(locus_dir, model, {1: (0.75, [1, 2])})

    merged = _merge(organism, colabfold=True)

    assert list(merged[gene]['fpocket_colabfold_pockets']) == [f'CB_{gene}']
    assert list(merged[gene]['p2rank_colabfold_pockets']) == [f'CB_{gene}']


def test_the_colabfold_scores_reach_the_final_table(organism, structure_dir):
    gene = GENES[0]
    locus_dir = _alphafold_locus(structure_dir, gene)
    model = f'CB_{gene}_unrelaxed1'
    _model(os.path.join(locus_dir, f'{model}.pdb'))
    _fpocket_folder(locus_dir, model, {1: (0.90, [1, 2])})
    _p2rank_folder(locus_dir, model, {1: (0.75, [1, 2])})
    _summary(structure_dir, gene, [
        {'uniprot_id': 'P1', 'structure_type': 'ColabFold', 'structure_id': f'CB_{gene}',
         'method': 'ColabFold', 'is_reference': True},
    ])

    _merge(organism, colabfold=True)
    table = _table(organism, colabfold=True)

    row = _row(table, gene)
    assert row['druggability_score'] == 0.90
    assert row['p2rank_probability'] == 0.75
