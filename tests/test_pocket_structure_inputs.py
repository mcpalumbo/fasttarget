"""Which structures reach the pocket predictors, and what ColabFold adds.

select_structures_for_pockets decides, in full mode, which files fpocket and
P2Rank run on: PDB chains that pass the cutoffs, else the AlphaFold model, else
ColabFold. extract_chain_from_cif writes the chain files that selection reads,
and the ColabFold helpers add the predicted model to the locus summary. Every
file here is built on disk from scratch; nothing runs a container.
"""

import json
import os

import pandas as pd
import pytest

from ftscripts import structures

LOCUS = 'SYN_0001'
UNIPROT = 'P00001'

SUMMARY_COLUMNS = [
    'locus_tag', 'uniprot_id', 'structure_type', 'structure_id', 'method',
    'resolution', 'chain', 'residue_range', 'coverage', 'sequence_length',
    'is_reference',
]


def _row(structure_type, structure_id, resolution=None, coverage=None,
         uniprot_id=UNIPROT, chain='A', is_reference=False):
    return {
        'locus_tag': LOCUS, 'uniprot_id': uniprot_id,
        'structure_type': structure_type, 'structure_id': structure_id,
        'method': 'X-ray' if structure_type == 'PDB' else 'predicted',
        'resolution': resolution, 'chain': chain, 'residue_range': '1-60',
        'coverage': coverage, 'sequence_length': 60, 'is_reference': is_reference,
    }


def _locus(tmp_path, rows):
    locus_dir = tmp_path / LOCUS
    (locus_dir / UNIPROT).mkdir(parents=True)
    pd.DataFrame(rows, columns=SUMMARY_COLUMNS).to_csv(
        locus_dir / f'{LOCUS}_structure_summary.tsv', sep='\t', index=False)
    return locus_dir


def _touch(path, text='ATOM\n'):
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(text)
    return path


def _select(locus_dir, **kwargs):
    kwargs.setdefault('full_mode', True)
    return structures.select_structures_for_pockets(str(locus_dir), **kwargs)


# ------------------------------------------------- full-mode selection

def test_full_mode_takes_every_pdb_chain_that_passes_both_cutoffs(tmp_path):
    locus_dir = _locus(tmp_path, [
        _row('PDB', '1AAA', resolution=2.0, coverage=90.0),
        _row('PDB', '2BBB', resolution=3.0, coverage=50.0),
        _row('PDB', '3CCC', resolution=4.5, coverage=90.0),   # too coarse
        _row('PDB', '4DDD', resolution=2.0, coverage=10.0),   # too partial
        _row('AlphaFold', f'AF_{UNIPROT}', coverage=100.0),
    ])
    for pdb in ('1AAA', '2BBB', '3CCC', '4DDD'):
        _touch(locus_dir / UNIPROT / f'PDB_{pdb}_chain_A.pdb')
    _touch(locus_dir / UNIPROT / f'AF_{UNIPROT}.pdb')

    paths, ids = _select(locus_dir)

    assert sorted(ids) == ['1AAA', '2BBB']
    assert sorted(os.path.basename(p) for p in paths) == [
        'PDB_1AAA_chain_A.pdb', 'PDB_2BBB_chain_A.pdb']


def test_the_cutoffs_passed_in_replace_the_defaults(tmp_path):
    locus_dir = _locus(tmp_path, [
        _row('PDB', '1AAA', resolution=2.0, coverage=90.0),
        _row('PDB', '2BBB', resolution=3.0, coverage=50.0),
    ])
    for pdb in ('1AAA', '2BBB'):
        _touch(locus_dir / UNIPROT / f'PDB_{pdb}_chain_A.pdb')

    _, ids = _select(locus_dir, resolution_cutoff=2.5, coverage_cutoff=80.0)

    assert ids == ['1AAA']


def test_a_missing_cutoff_falls_back_to_the_default(tmp_path):
    locus_dir = _locus(tmp_path, [
        _row('PDB', '1AAA', resolution=3.5, coverage=40.0),
        _row('PDB', '2BBB', resolution=3.6, coverage=90.0),
    ])
    for pdb in ('1AAA', '2BBB'):
        _touch(locus_dir / UNIPROT / f'PDB_{pdb}_chain_A.pdb')

    _, ids = _select(locus_dir, resolution_cutoff=None, coverage_cutoff=None)

    assert ids == ['1AAA']


def test_a_cif_chain_is_used_when_the_pdb_chain_is_absent(tmp_path):
    """Multi-character chains are only writable as mmCIF, so that file has to count."""
    locus_dir = _locus(tmp_path, [_row('PDB', '7ZZZ', resolution=3.0, coverage=80.0, chain='AA')])
    cif = _touch(locus_dir / UNIPROT / 'PDB_7ZZZ_chain_AA.cif', 'data_7ZZZ\n')

    paths, ids = _select(locus_dir)

    assert ids == ['7ZZZ']
    assert paths == [str(cif)]


def test_the_pdb_chain_is_preferred_over_the_cif_of_the_same_entry(tmp_path):
    locus_dir = _locus(tmp_path, [_row('PDB', '1AAA', resolution=2.0, coverage=90.0)])
    pdb = _touch(locus_dir / UNIPROT / 'PDB_1AAA_chain_A.pdb')
    _touch(locus_dir / UNIPROT / 'PDB_1AAA_chain_A.cif', 'data_1AAA\n')

    paths, _ = _select(locus_dir)

    assert paths == [str(pdb)]


def test_an_empty_chain_file_is_not_selected(tmp_path):
    """An interrupted extraction leaves a zero-byte file; fpocket must not get it."""
    locus_dir = _locus(tmp_path, [_row('PDB', '1AAA', resolution=2.0, coverage=90.0)])
    _touch(locus_dir / UNIPROT / 'PDB_1AAA_chain_A.pdb', '')

    paths, ids = _select(locus_dir)

    assert (paths, ids) == ([], [])


def test_a_pdb_row_without_uniprot_is_skipped(tmp_path):
    locus_dir = _locus(tmp_path, [
        _row('PDB', '1AAA', resolution=2.0, coverage=90.0, uniprot_id=''),
        _row('PDB', '2BBB', resolution=2.0, coverage=90.0),
    ])
    _touch(locus_dir / UNIPROT / 'PDB_2BBB_chain_A.pdb')

    _, ids = _select(locus_dir)

    assert ids == ['2BBB']


def test_alphafold_is_used_only_when_no_pdb_qualifies(tmp_path):
    locus_dir = _locus(tmp_path, [
        _row('PDB', '3CCC', resolution=4.5, coverage=90.0),
        _row('AlphaFold', f'AF_{UNIPROT}', coverage=100.0),
        _row('ColabFold', f'CB_{LOCUS}', coverage=100.0),
    ])
    _touch(locus_dir / UNIPROT / 'PDB_3CCC_chain_A.pdb')
    af = _touch(locus_dir / UNIPROT / f'AF_{UNIPROT}.pdb')
    _touch(locus_dir / f'CB_{LOCUS}.pdb')

    paths, ids = _select(locus_dir)

    assert paths == [str(af)]
    assert ids == [f'AF_{UNIPROT}']


def test_alphafold_is_not_added_next_to_a_qualifying_pdb(tmp_path):
    locus_dir = _locus(tmp_path, [
        _row('PDB', '1AAA', resolution=2.0, coverage=90.0),
        _row('AlphaFold', f'AF_{UNIPROT}', coverage=100.0),
    ])
    _touch(locus_dir / UNIPROT / 'PDB_1AAA_chain_A.pdb')
    _touch(locus_dir / UNIPROT / f'AF_{UNIPROT}.pdb')

    _, ids = _select(locus_dir)

    assert ids == ['1AAA']


def test_colabfold_is_the_last_resort(tmp_path):
    locus_dir = _locus(tmp_path, [
        _row('AlphaFold', f'AF_{UNIPROT}', coverage=100.0),   # listed, but no file
        _row('ColabFold', f'CB_{LOCUS}', coverage=100.0),
    ])
    cb = _touch(locus_dir / f'CB_{LOCUS}.pdb')

    paths, ids = _select(locus_dir)

    assert paths == [str(cb)]
    assert ids == [f'CB_{LOCUS}']


def test_nothing_is_selected_when_no_file_exists(tmp_path):
    locus_dir = _locus(tmp_path, [
        _row('PDB', '1AAA', resolution=2.0, coverage=90.0),
        _row('AlphaFold', f'AF_{UNIPROT}', coverage=100.0),
        _row('ColabFold', f'CB_{LOCUS}', coverage=100.0),
    ])

    assert _select(locus_dir) == ([], [])


def test_full_mode_without_a_summary_selects_nothing(tmp_path):
    locus_dir = tmp_path / LOCUS
    locus_dir.mkdir()
    _touch(locus_dir / f'CB_{LOCUS}.pdb')

    assert _select(locus_dir) == ([], [])


def test_reference_mode_returns_the_reference_file(tmp_path):
    locus_dir = _locus(tmp_path, [
        _row('PDB', '1AAA', resolution=2.0, coverage=90.0),
        _row('AlphaFold', f'AF_{UNIPROT}', coverage=100.0, is_reference=True),
    ])
    _touch(locus_dir / UNIPROT / 'PDB_1AAA_chain_A.pdb')
    af = _touch(locus_dir / UNIPROT / f'AF_{UNIPROT}.pdb')

    paths, _ = _select(locus_dir, full_mode=False)

    assert paths == [str(af)]


# ------------------------------------------------- CIF chain extraction

def _cif_with_chains(path, chain_ids):
    """A two-residue mmCIF with one chain per id, written by Biopython."""
    from Bio.PDB import MMCIFIO
    from Bio.PDB.StructureBuilder import StructureBuilder

    builder = StructureBuilder()
    builder.init_structure('test')
    builder.init_model(0)
    for offset, chain_id in enumerate(chain_ids):
        builder.init_chain(chain_id)
        builder.init_seg('    ')
        for number in (1, 2):
            builder.init_residue('ALA', ' ', number, ' ')
            builder.init_atom('CA', [float(number), float(offset), 0.0], 20.0, 1.0,
                              ' ', ' CA ', element='C')
    io = MMCIFIO()
    io.set_structure(builder.get_structure())
    io.save(str(path))
    return path


def _chains_in(path):
    from Bio.PDB import MMCIFParser, PDBParser
    parser = MMCIFParser(QUIET=True) if str(path).endswith('.cif') else PDBParser(QUIET=True)
    return sorted(chain.id for chain in parser.get_structure('out', str(path))[0])


def test_cif_extraction_keeps_only_the_requested_chain(tmp_path):
    cif = _cif_with_chains(tmp_path / 'in.cif', ['A', 'B', 'C'])
    out = tmp_path / 'out.pdb'

    structures.extract_chain_from_cif(str(cif), 'B', str(out))

    assert _chains_in(out) == ['B']


def test_cif_extraction_accepts_a_semicolon_list(tmp_path):
    cif = _cif_with_chains(tmp_path / 'in.cif', ['A', 'B', 'C'])
    out = tmp_path / 'out.pdb'

    structures.extract_chain_from_cif(str(cif), 'A; C', str(out))

    assert _chains_in(out) == ['A', 'C']


def test_a_multi_character_chain_is_written_as_cif(tmp_path):
    """PDB format has one column for the chain id, so 'AA' would be truncated."""
    cif = _cif_with_chains(tmp_path / 'in.cif', ['AA', 'B'])
    requested = tmp_path / 'out.pdb'

    structures.extract_chain_from_cif(str(cif), ['AA'], str(requested))

    written = tmp_path / 'out.cif'
    assert not requested.exists()
    assert _chains_in(written) == ['AA']


def test_missing_chains_are_dropped_and_the_rest_extracted(tmp_path):
    cif = _cif_with_chains(tmp_path / 'in.cif', ['A', 'B'])
    out = tmp_path / 'out.pdb'

    structures.extract_chain_from_cif(str(cif), ['B', 'Z'], str(out))

    assert _chains_in(out) == ['B']


def test_no_requested_chain_present_is_an_error(tmp_path):
    cif = _cif_with_chains(tmp_path / 'in.cif', ['A'])

    with pytest.raises(ValueError, match='None of the requested chains'):
        structures.extract_chain_from_cif(str(cif), ['Y', 'Z'], str(tmp_path / 'out.pdb'))


# ------------------------------------------------- ColabFold pLDDT and summary

def test_plddt_is_the_rounded_mean_of_the_rank_one_model(tmp_path):
    (tmp_path / 'x_scores_rank_001_alphafold2_model_3.json').write_text(
        json.dumps({'plddt': [90.0, 80.0, 71.0]}))
    (tmp_path / 'x_scores_rank_002_alphafold2_model_1.json').write_text(
        json.dumps({'plddt': [10.0, 10.0, 10.0]}))

    assert structures.get_colabfold_plddt(str(tmp_path)) == 80.33


@pytest.mark.parametrize('content', [
    None,                                # no scores file at all
    json.dumps({'pae': [[0.0]]}),        # no plddt key
    json.dumps({'plddt': []}),           # empty list
    '{not json',                         # truncated write
])
def test_plddt_is_none_when_it_cannot_be_read(tmp_path, content):
    if content is not None:
        (tmp_path / 'x_scores_rank_001_alphafold2_model_1.json').write_text(content)

    assert structures.get_colabfold_plddt(str(tmp_path)) is None


def _read_summary(locus_dir):
    return pd.read_csv(locus_dir / f'{LOCUS}_structure_summary.tsv', sep='\t')


def test_colabfold_becomes_the_reference_of_a_locus_without_summary(tmp_path):
    locus_dir = tmp_path / LOCUS
    locus_dir.mkdir()

    structures.update_summary_table_with_colabfold(
        str(locus_dir), LOCUS, UNIPROT, str(locus_dir / f'CB_{LOCUS}.pdb'), 87.5)

    summary = _read_summary(locus_dir)
    assert len(summary) == 1
    row = summary.iloc[0]
    assert row['structure_type'] == 'ColabFold'
    assert row['structure_id'] == f'CB_{LOCUS}'
    assert bool(row['is_reference']) is True
    assert row['plddt'] == 87.5


def test_colabfold_does_not_displace_an_existing_reference(tmp_path):
    locus_dir = _locus(tmp_path, [
        _row('PDB', '1AAA', resolution=2.0, coverage=90.0, is_reference=True)])

    structures.update_summary_table_with_colabfold(
        str(locus_dir), LOCUS, UNIPROT, str(locus_dir / f'CB_{LOCUS}.pdb'), 70.0)

    summary = _read_summary(locus_dir)
    assert summary['structure_type'].tolist() == ['PDB', 'ColabFold']
    references = summary.set_index('structure_type')['is_reference'].astype(str)
    assert references.to_dict() == {'PDB': 'True', 'ColabFold': 'False'}


def test_colabfold_is_the_reference_when_the_summary_marks_none(tmp_path):
    locus_dir = _locus(tmp_path, [_row('PDB', '3CCC', resolution=4.5, coverage=90.0)])

    structures.update_summary_table_with_colabfold(
        str(locus_dir), LOCUS, UNIPROT, str(locus_dir / f'CB_{LOCUS}.pdb'), 70.0)

    summary = _read_summary(locus_dir).set_index('structure_type')
    assert str(summary.loc['ColabFold', 'is_reference']) == 'True'


def test_the_colabfold_row_is_added_once(tmp_path):
    locus_dir = tmp_path / LOCUS
    locus_dir.mkdir()
    for score in (80.0, 60.0):
        structures.update_summary_table_with_colabfold(
            str(locus_dir), LOCUS, UNIPROT, str(locus_dir / f'CB_{LOCUS}.pdb'), score)

    summary = _read_summary(locus_dir)
    assert len(summary) == 1
    assert summary.iloc[0]['plddt'] == 80.0


def test_the_colabfold_reference_it_writes_is_the_one_the_lookup_finds(tmp_path):
    """Writer and reader of the summary have to agree, or pockets run on nothing."""
    locus_dir = tmp_path / LOCUS
    locus_dir.mkdir()
    cb = _touch(locus_dir / f'CB_{LOCUS}.pdb')
    structures.update_summary_table_with_colabfold(
        str(locus_dir), LOCUS, UNIPROT, str(cb), 80.0)

    found = structures.find_reference_structure_from_summary(str(locus_dir), colabfold=True)

    assert found == [str(cb)]


def test_colabfold_lookup_ignores_models_under_pockets_and_raw_outputs(tmp_path):
    locus_dir = tmp_path / LOCUS
    _touch(locus_dir / 'pockets' / 'CB_old.pdb')
    _touch(locus_dir / 'colabfold_models' / 'CB_raw.pdb')
    assert structures.find_colabfold_for_locus(str(locus_dir)) is None

    second = _touch(locus_dir / f'CB_{LOCUS}_b.pdb')
    first = _touch(locus_dir / f'CB_{LOCUS}_a.pdb')

    assert structures.find_colabfold_for_locus(str(locus_dir)) == [str(first)]
    assert second.exists()
