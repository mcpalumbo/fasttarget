"""Reference structures are checked against the residues actually resolved."""
import csv
import os

import pandas as pd

from ftscripts import structures


def _pdb(path, chain, n_residues, ligand=None):
    """Write a minimal PDB with n_residues alanines (N, CA, C) in one chain."""
    lines, serial = [], 1
    for i in range(1, n_residues + 1):
        for atom in ('N', 'CA', 'C'):
            lines.append(f"ATOM  {serial:5d}  {atom:<3} ALA {chain}{i:4d}    "
                         f"{i * 3.8:8.3f}{0.0:8.3f}{0.0:8.3f}  1.00 20.00           {atom[0]}")
            serial += 1
    if ligand:
        lines.append(f"HETATM{serial:5d}  C1  {ligand:<3} {chain}{900:4d}    "
                     f"{0.0:8.3f}{5.0:8.3f}{0.0:8.3f}  1.00 20.00           C")
    lines.append('END')
    with open(path, 'w') as handle:
        handle.write('\n'.join(lines) + '\n')


def _summary(locus_dir, locus, rows):
    columns = ['uniprot_id', 'structure_type', 'structure_id', 'method', 'resolution', 'chain',
               'residue_range', 'coverage', 'sequence_length', 'is_reference']
    pd.DataFrame(rows, columns=columns).to_csv(
        os.path.join(locus_dir, f'{locus}_structure_summary.tsv'), sep='\t', index=False,
        quoting=csv.QUOTE_NONNUMERIC)


def _reference(locus_dir, locus):
    df = pd.read_csv(os.path.join(locus_dir, f'{locus}_structure_summary.tsv'), sep='\t',
                     keep_default_na=False, dtype=str)
    ref = df[df.is_reference.str.lower() == 'true']
    assert len(ref) == 1
    return ref.iloc[0]


def test_observed_coverage_counts_resolved_residues(tmp_path):
    path = tmp_path / 'PDB_1ABC.pdb'
    _pdb(path, 'A', 10)
    assert structures.observed_chain_coverage(str(path), ['A'], 100) == 10.0
    assert structures.observed_chain_coverage(str(path), ['B'], 100) == 0.0


def test_fragment_reference_falls_back_to_alphafold(tmp_path):
    locus = 'LOC_1'
    locus_dir = tmp_path / locus
    (locus_dir / 'P1').mkdir(parents=True)
    _pdb(locus_dir / 'P1' / 'PDB_1ABC.pdb', 'A', 7)       # declared 1-300, 7 resolved
    _pdb(locus_dir / 'P1' / 'AF_P1.pdb', 'A', 300)
    _summary(str(locus_dir), locus, [
        ['P1', 'PDB', '1ABC', 'X-ray', 2.0, 'A', '1-300', 100.0, 300, True],
        ['P1', 'AlphaFold', 'P1', 'AlphaFold', '', 'A', '1-300', 100.0, 300, False],
    ])
    (locus_dir / 'pockets').mkdir()
    stale = locus_dir / 'pockets' / f'best_DS_fpocket_{locus}.json'
    stale.write_text('{"1ABC": "No_pockets"}')
    assert structures.validate_reference_structure_for_locus(locus, str(locus_dir), 3.5, 40.0)
    ref = _reference(str(locus_dir), locus)
    assert ref.structure_type == 'AlphaFold'
    assert not stale.exists()  # best pockets of the former reference are not reused


def test_fragment_reference_prefers_a_pdb_that_really_passes(tmp_path):
    locus = 'LOC_2'
    locus_dir = tmp_path / locus
    (locus_dir / 'P1').mkdir(parents=True)
    _pdb(locus_dir / 'P1' / 'PDB_1ABC.pdb', 'A', 7)
    _pdb(locus_dir / 'P1' / 'PDB_2DEF.pdb', 'A', 200)
    _summary(str(locus_dir), locus, [
        ['P1', 'PDB', '1ABC', 'X-ray', 1.5, 'A', '1-300', 100.0, 300, True],
        ['P1', 'PDB', '2DEF', 'X-ray', 3.0, 'A', '1-200', 66.7, 300, False],
    ])
    assert structures.validate_reference_structure_for_locus(locus, str(locus_dir), 3.5, 40.0)
    ref = _reference(str(locus_dir), locus)
    assert ref.structure_id == '2DEF'
    assert os.path.isfile(locus_dir / 'P1' / 'PDB_2DEF_A_ref.pdb')


def test_complete_reference_is_kept(tmp_path):
    locus = 'LOC_3'
    locus_dir = tmp_path / locus
    (locus_dir / 'P1').mkdir(parents=True)
    _pdb(locus_dir / 'P1' / 'PDB_1ABC.pdb', 'A', 280)
    _summary(str(locus_dir), locus, [
        ['P1', 'PDB', '1ABC', 'X-ray', 2.0, 'A', '1-300', 100.0, 300, True],
    ])
    assert not structures.validate_reference_structure_for_locus(locus, str(locus_dir), 3.5, 40.0)
    assert _reference(str(locus_dir), locus).structure_id == '1ABC'


def test_missing_reference_row_is_selected_again(tmp_path):
    # The strain AlphaFold row chosen as reference was dropped after a 404.
    locus = 'LOC_4'
    locus_dir = tmp_path / locus
    (locus_dir / 'P1').mkdir(parents=True)
    _pdb(locus_dir / 'P1' / 'PDB_1ABC.pdb', 'A', 60)       # 20%: not a valid reference
    _pdb(locus_dir / 'P1' / 'AF_P1.pdb', 'A', 300)
    _summary(str(locus_dir), locus, [
        ['P1', 'PDB', '1ABC', 'X-ray', 2.0, 'A', '1-60', 20.0, 300, False],
        ['P1', 'AlphaFold', 'P1', 'AlphaFold', '', 'A', '1-300', 100.0, 300, False],
    ])
    assert structures.validate_reference_structure_for_locus(locus, str(locus_dir), 3.5, 40.0)
    assert _reference(str(locus_dir), locus).structure_type == 'AlphaFold'


def test_long_ccd_codes_are_detected_and_filtered(tmp_path):
    from Bio.PDB.Residue import Residue
    good = tmp_path / 'good_ref.pdb'
    _pdb(good, 'A', 5, ligand='HEM')
    assert not structures.pdb_file_has_overflowing_resnames(str(good))
    # A five-character CCD code as Biopython writes it: it fills column 21
    bad = tmp_path / 'bad_ref.pdb'
    bad.write_text(good.read_text() +
                   'HETATM 5213  CAB A1H49 A 803     -73.024 -14.895  -3.443  0.83 32.19           C\n')
    assert structures.pdb_file_has_overflowing_resnames(str(bad))
    assert structures.pdb_format_residue(Residue(('H_HEM', 900, ' '), 'HEM', ' '))
    assert not structures.pdb_format_residue(Residue(('H_A1H49', 803, ' '), 'A1H49', ' '))


def _with_dbref(path, records):
    """Prepend DBREF records (chain, start, end, db, accession) to a PDB file."""
    lines = [f"DBREF  1ABC {c} {b:4d}  {e:4d}  {db:<6} {acc:<8} XXXX_XXXXX  {b:5d}  {e:5d}"
             for c, b, e, db, acc in records]
    path.write_text('\n'.join(lines) + '\n' + path.read_text())


def test_chimeric_chains_need_two_proteins_in_one_chain(tmp_path):
    path = tmp_path / 'PDB_1ABC.pdb'
    _pdb(path, 'A', 80)
    # Same protein mapped to another strain's accession plus a short tag: not chimeric
    _with_dbref(path, [('A', 1, 75, 'UNP', 'A0A0H2Z'), ('A', 76, 80, 'UNP', 'P99999')])
    assert structures.chimeric_chains(str(path), ['A']) == {}
    path2 = tmp_path / 'PDB_2DEF.pdb'
    _pdb(path2, 'A', 80)
    _with_dbref(path2, [('A', 1, 18, 'UNP', 'P15452'), ('A', 19, 80, 'UNP', 'P00099')])
    assert structures.chimeric_chains(str(path2), ['A']) == {'A': [('UNP', 'P00099'), ('UNP', 'P15452')]}
    assert structures.chimeric_chains(str(path2), ['B']) == {}


def test_chimeric_reference_is_replaced(tmp_path):
    locus = 'LOC_5'
    locus_dir = tmp_path / locus
    (locus_dir / 'P1').mkdir(parents=True)
    _pdb(locus_dir / 'P1' / 'PDB_1ABC.pdb', 'A', 280)
    _with_dbref(locus_dir / 'P1' / 'PDB_1ABC.pdb',
                [('A', 1, 30, 'UNP', 'P15452'), ('A', 31, 280, 'UNP', 'P1')])
    _pdb(locus_dir / 'P1' / 'PDB_2DEF.pdb', 'A', 200)
    _summary(str(locus_dir), locus, [
        ['P1', 'PDB', '1ABC', 'X-ray', 1.1, 'A', '1-300', 100.0, 300, True],
        ['P1', 'PDB', '2DEF', 'X-ray', 2.2, 'A', '1-200', 66.7, 300, False],
    ])
    assert structures.validate_reference_structure_for_locus(locus, str(locus_dir), 3.5, 40.0)
    assert _reference(str(locus_dir), locus).structure_id == '2DEF'
    # A second validation keeps the decision (chimeric is stored in the summary)
    assert not structures.validate_reference_structure_for_locus(locus, str(locus_dir), 3.5, 40.0)


def test_recheck_leaves_loci_without_reference_untouched(tmp_path):
    # e.g. a locus whose model was added outside the pipeline (manual AF3)
    locus = 'LOC_6'
    locus_dir = tmp_path / locus
    (locus_dir / 'P1').mkdir(parents=True)
    _pdb(locus_dir / 'P1' / 'PDB_1ABC.pdb', 'A', 30)
    _summary(str(locus_dir), locus, [
        ['P1', 'PDB', '1ABC', 'X-ray', 2.0, 'A', '1-30', 10.0, 300, False],
    ])
    summary = locus_dir / f'{locus}_structure_summary.tsv'
    before = summary.read_text()
    assert not structures.validate_reference_structure_for_locus(
        locus, str(locus_dir), 3.5, 40.0, pdb_references_only=True)
    assert summary.read_text() == before


# --- Reference lookup when something is wrong in the locus folder -----------------

def _lookup(locus_dir, caplog):
    import logging
    caplog.clear()
    with caplog.at_level(logging.INFO):
        found = structures.find_reference_structure_from_summary(str(locus_dir))
    warnings = [r.getMessage() for r in caplog.records if r.levelno >= logging.WARNING]
    return found, warnings, caplog.text


def test_lookup_reference_file_missing_is_reported(tmp_path, caplog):
    locus_dir = tmp_path / 'LOC_A'
    (locus_dir / 'P1').mkdir(parents=True)
    _pdb(locus_dir / 'P1' / 'PDB_1ABC.pdb', 'A', 200)          # entry, but no _ref extracted
    _summary(str(locus_dir), 'LOC_A', [['P1', 'PDB', '1ABC', 'X-ray', 2.0, 'A', '1-200', 100.0, 200, True]])
    found, warnings, _ = _lookup(locus_dir, caplog)
    assert found is None
    assert any('PDB_1ABC_A_ref.pdb' in w for w in warnings)


def test_lookup_several_reference_rows_warns_and_uses_first(tmp_path, caplog):
    locus_dir = tmp_path / 'LOC_B'
    (locus_dir / 'P1').mkdir(parents=True)
    for pdb in ('1ABC', '2DEF'):
        _pdb(locus_dir / 'P1' / f'PDB_{pdb}_A_ref.pdb', 'A', 200)
    _summary(str(locus_dir), 'LOC_B', [['P1', 'PDB', '1ABC', 'X-ray', 2.0, 'A', '1-200', 100.0, 200, True],
                                       ['P1', 'PDB', '2DEF', 'X-ray', 2.0, 'A', '1-200', 100.0, 200, True]])
    found, warnings, _ = _lookup(locus_dir, caplog)
    assert found and found[0].endswith('PDB_1ABC_A_ref.pdb')
    assert any('2 structures are marked as reference' in w for w in warnings)


def test_lookup_ignores_stale_reference_files(tmp_path, caplog):
    locus_dir = tmp_path / 'LOC_C'
    (locus_dir / 'P1').mkdir(parents=True)
    _pdb(locus_dir / 'P1' / 'PDB_1ABC_A_ref.pdb', 'A', 200)    # former reference (e.g. chimeric)
    _pdb(locus_dir / 'P1' / 'PDB_2DEF_A_ref.pdb', 'A', 200)
    _summary(str(locus_dir), 'LOC_C', [['P1', 'PDB', '1ABC', 'X-ray', 2.0, 'A', '1-200', 100.0, 200, False],
                                       ['P1', 'PDB', '2DEF', 'X-ray', 2.0, 'A', '1-200', 100.0, 200, True]])
    found, warnings, _ = _lookup(locus_dir, caplog)
    assert found and found[0].endswith('PDB_2DEF_A_ref.pdb')
    assert not warnings


def test_lookup_no_reference_because_nothing_passes_is_not_an_error(tmp_path, caplog):
    locus_dir = tmp_path / 'LOC_D'
    (locus_dir / 'P1').mkdir(parents=True)
    _pdb(locus_dir / 'P1' / 'PDB_1ABC.pdb', 'A', 30)
    _summary(str(locus_dir), 'LOC_D', [['P1', 'PDB', '1ABC', 'X-ray', 2.0, 'A', '1-30', 10.0, 300, False]])
    found, warnings, text = _lookup(locus_dir, caplog)
    assert found is None and not warnings
    assert 'enable ColabFold' in text


def test_lookup_no_reference_although_a_pdb_passes_is_a_warning(tmp_path, caplog):
    locus_dir = tmp_path / 'LOC_E'
    (locus_dir / 'P1').mkdir(parents=True)
    _pdb(locus_dir / 'P1' / 'PDB_1ABC.pdb', 'A', 280)
    _summary(str(locus_dir), 'LOC_E', [['P1', 'PDB', '1ABC', 'X-ray', 2.0, 'A', '1-300', 93.0, 300, False]])
    found, warnings, text = _lookup(locus_dir, caplog)
    assert found is None
    assert any('marks no reference structure, but PDB 1ABC passes' in w for w in warnings)
    assert 'enable ColabFold' not in text


def test_lookup_legacy_reference_file_without_reference_row_is_used(tmp_path, caplog):
    locus_dir = tmp_path / 'LOC_F'
    (locus_dir / 'P1').mkdir(parents=True)
    _pdb(locus_dir / 'P1' / 'PDB_1ABC_A_ref.pdb', 'A', 30)
    _summary(str(locus_dir), 'LOC_F', [['P1', 'PDB', '1ABC', 'X-ray', 2.0, 'A', '1-30', 10.0, 300, False]])
    found, _, _ = _lookup(locus_dir, caplog)
    assert found and found[0].endswith('PDB_1ABC_A_ref.pdb')


# --- Reference lookup after a pocket_full_mode run --------------------------------
#
# full_mode extracts every structure of the locus with get_chain_all_pdbs, under
# PDB_<id>_chain_<chains>.pdb, and writes no '_ref' file. The reference is then known
# only from the summary table, and everything downstream that wants the reference
# (Foldseek human off-target, the ColabFold gate, the pocket-to-reference match) has
# to find it under the name that run wrote.


def test_lookup_finds_the_reference_a_full_mode_run_extracted(tmp_path, caplog):
    locus_dir = tmp_path / 'LOC_G'
    (locus_dir / 'P1').mkdir(parents=True)
    _pdb(locus_dir / 'P1' / 'PDB_1ABC.pdb', 'A', 200)
    _pdb(locus_dir / 'P1' / 'PDB_1ABC_chain_A.pdb', 'A', 200)
    _summary(str(locus_dir), 'LOC_G', [['P1', 'PDB', '1ABC', 'X-ray', 2.0, 'A', '1-200', 100.0, 200, True]])
    found, warnings, _ = _lookup(locus_dir, caplog)
    assert found and found[0].endswith('PDB_1ABC_chain_A.pdb')
    assert not warnings


def test_a_ref_file_is_preferred_over_the_full_mode_name(tmp_path, caplog):
    """A locus that has both keeps using the '_ref' file, as a non-full run always did."""
    locus_dir = tmp_path / 'LOC_H'
    (locus_dir / 'P1').mkdir(parents=True)
    _pdb(locus_dir / 'P1' / 'PDB_1ABC_A_ref.pdb', 'A', 200)
    _pdb(locus_dir / 'P1' / 'PDB_1ABC_chain_A.pdb', 'A', 200)
    _summary(str(locus_dir), 'LOC_H', [['P1', 'PDB', '1ABC', 'X-ray', 2.0, 'A', '1-200', 100.0, 200, True]])
    found, _, _ = _lookup(locus_dir, caplog)
    assert found and found[0].endswith('PDB_1ABC_A_ref.pdb')


def test_the_full_mode_extractor_writes_the_name_the_lookup_builds(tmp_path):
    """
    The contract between the two: get_chain_all_pdbs_for_locus names the file and
    find_reference_structure_from_summary rebuilds that name from the summary row.
    Either side drifting leaves the locus with no reference.
    """
    locus = 'LOC_I'
    locus_dir = tmp_path / locus
    (locus_dir / 'P1').mkdir(parents=True)
    _pdb(locus_dir / 'P1' / 'PDB_1ABC.pdb', 'A', 200)
    _pdb(locus_dir / 'P1' / 'PDB_2DEF.pdb', 'A', 150)
    _summary(str(locus_dir), locus, [
        ['P1', 'PDB', '1ABC', 'X-ray', 2.0, 'A', '1-200', 100.0, 200, False],
        ['P1', 'PDB', '2DEF', 'X-ray', 1.5, 'A', '1-150', 75.0, 200, True],
    ])

    structures.get_chain_all_pdbs_for_locus(locus, str(locus_dir))

    extracted = sorted(os.path.basename(p) for p in
                       os.listdir(locus_dir / 'P1') if '_chain_' in p)
    assert extracted == ['PDB_1ABC_chain_A.pdb', 'PDB_2DEF_chain_A.pdb']

    found = structures.find_reference_structure_from_summary(str(locus_dir))
    assert found and found[0].endswith('PDB_2DEF_chain_A.pdb')


def test_both_chain_namings_agree_on_the_chain_suffix():
    """
    The reference name and the full-mode name differ only in where the chains go, so
    they must compact a long chain list the same way or the lookup builds a name that
    was never written.
    """
    for chains in (['A'], ['A', 'B'], ['A', 'B', 'C', 'D', 'E'], list('ABCDEFGH'), ['0'], ['NA']):
        reference = structures.reference_chain_filename('1ABC', chains)
        full_mode = structures.all_chains_filename('1ABC', chains)
        suffix = structures.chains_filename_suffix(chains)
        assert reference == f'PDB_1ABC_{suffix}_ref.pdb'
        assert full_mode == f'PDB_1ABC_chain_{suffix}.pdb'

    assert structures.chains_filename_suffix(list('ABCDEFGH')) == 'A_to_H_multi'
