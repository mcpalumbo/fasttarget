"""Regressions for gap-aware pocket mapping and Foldseek/PDB sequence offsets."""

import unittest
from unittest.mock import patch

from ftscripts import foldseek_pocket_alignment as screen


class FoldseekPocketAlignmentTests(unittest.TestCase):
    def test_gaps_preserve_residue_numbers_and_lddt_position(self):
        query = tuple(screen.Residue(("A", i, ""), aa, 90) for i, aa in enumerate("ACDE", 1))
        target = tuple(screen.Residue(("B", i + 10, ""), aa, 85)
                       for i, aa in enumerate("AGDE", 1))
        row = {"qaln": "AC-DE", "taln": "A-GDE", "qstart": "1", "tstart": "1",
               "qlen": "4", "tlen": "4", "lddtfull": "0.9,0.8,0.7"}
        pairs, error = screen.alignment_pairs(row, query, target)
        self.assertIsNone(error)
        self.assertEqual([(q.key[1], t.key[1], l) for q, t, l in pairs],
                         [(1, 11, 0.9), (3, 13, 0.8), (4, 14, 0.7)])

    def test_target_sequence_insertions_do_not_shift_pdb_numbering(self):
        observed = tuple(screen.Residue(("A", i, ""), aa, 0)
                         for i, aa in enumerate("ACXDE", 1))
        with patch.object(screen, "pdb_residues", return_value=observed), \
             patch.object(screen, "foldseek_target_sequence", return_value="ACDE"):
            mapped, error = screen.target_residues_in_foldseek_order.__wrapped__(
                "target.cif", "human_db", "target")
        self.assertIsNone(error)
        self.assertEqual([r.key[1] for r in mapped], [1, 2, 4, 5])

    def test_short_pocket_retains_residue_count_without_default_cutoff(self):
        query = tuple(screen.Residue(("A", i, ""), "K", 95) for i in range(1, 5))
        target = tuple(screen.Residue(("B", i, ""), "R", 95) for i in range(1, 5))
        pairs = [(q, t, 0.9) for q, t in zip(query, target)]
        row = {"query": "AF_query", "target": "AF_target", "qtmscore": "0.9"}
        result = screen.assess(row, "p2rank", "pocket1", 0.9, "probability",
                               {q.key for q in query}, query, target, pairs, None,
                               0.7, 0.5, 0.5, 70)
        self.assertEqual(result["assessment"], "structural_candidate")
        self.assertEqual(result["mapped_residues"], 4)
        self.assertEqual(result["pocket_blosum62_positives"], 1.0)

    def _write_pdb(self, path, residues):
        """residues: (record, resname, number, x) with N/CA/C along x (peptide-bonded when consecutive)."""
        lines, serial = [], 1
        for record, resname, number, x in residues:
            for atom, dx in ((" N  ", 0.0), (" CA ", 1.45), (" C  ", 2.5)):
                lines.append(f"{record:<6}{serial:5d} {atom} {resname:>3} A{number:4d}    "
                             f"{x + dx:8.3f}{0.0:8.3f}{0.0:8.3f}  1.00 50.00           C")
                serial += 1
        path.write_text("\n".join(lines) + "\nEND\n")

    def test_ligands_with_a_ca_atom_are_not_chain_residues(self):
        import tempfile
        from pathlib import Path
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / "q.pdb"
            # ALA-CSD-GLY bonded (C of one 1.3 A from N of next); FLC far away
            self._write_pdb(path, [("ATOM", "ALA", 1, 0.0), ("HETATM", "CSD", 2, 3.8),
                                   ("ATOM", "GLY", 3, 7.6), ("HETATM", "FLC", 900, 50.0)])
            screen.pdb_ligand_keys.cache_clear()
            screen.pdb_residues.cache_clear()
            residues = screen.pdb_residues(str(path))
            self.assertEqual("".join(r.aa for r in residues), "ACGX")
            self.assertEqual(screen.pdb_ligand_keys(str(path)), frozenset({("A", 900, "")}))
            # Foldseek indexed 3 residues: the ligand is dropped, numbering kept
            view = screen.foldseek_view(residues, str(path), 3)
            self.assertEqual([r.key[1] for r in view], [1, 2, 3])
            # Foldseek skipped the unknown in-chain residue: standard residues only
            view = screen.foldseek_view(residues, str(path), 2)
            self.assertEqual([r.key[1] for r in view], [1, 3])


if __name__ == "__main__":
    unittest.main()


def _screen_setup(tmp_path, monkeypatch):
    """Two Foldseek queries; the per-query screen is replaced by a fake that records
    which queries it screens and writes rows derived from the TSV content."""
    import os
    from ftscripts import foldseek_pocket_alignment as fpa
    organism = tmp_path / "ORG"
    for query in ("AF_Q1", "AF_Q2"):
        folder = organism / "offtarget" / "foldseek_results" / f"{query}_output_foldseek"
        folder.mkdir(parents=True)
        (folder / f"{query}_vs_DB_results.tsv").write_text(f"{query}\tv1\n")
    human = tmp_path / "human"
    (human / "DB_foldseek").mkdir(parents=True)
    (human / "DB_foldseek" / "DB_human_reference").write_text("db")
    (organism / "structures").mkdir()
    screened = []

    def fake_screen(args, result_file, queries, human_dir, writer, stats):
        query = result_file.parent.name.removesuffix("_output_foldseek")
        screened.append(query)
        version = result_file.read_text().split("\t")[1].strip()
        for index in range(2):
            row = dict.fromkeys(fpa.FIELDS)
            row.update(gene="G", query=query, pocket=f"p{index}", reason=f"{version}, \"quoted\"",
                       assessment="weak_or_uncertain")
            writer.writerow(row)
            stats["weak_or_uncertain"] += 1
        stats["queries_processed"] += 1

    monkeypatch.setattr(fpa, "_screen_query", fake_screen)
    monkeypatch.setattr(fpa, "current_references", lambda org: {"AF_Q1", "AF_Q2"})
    output = organism / "offtarget" / "pocket_human_alignment.tsv"
    return fpa, organism, human, output, screened


def test_screen_reuses_unchanged_queries(tmp_path, monkeypatch):
    import json
    import os
    fpa, organism, human, output, screened = _screen_setup(tmp_path, monkeypatch)
    first = fpa.screen_to_tsv(organism, human, output)
    assert screened == ["AF_Q1", "AF_Q2"]
    assert first == {"stale_foldseek_results_skipped": 0, "weak_or_uncertain": 4, "queries_processed": 2}

    # Unchanged: nothing screened, output kept.
    screened.clear()
    assert fpa.screen_to_tsv(organism, human, output) is None
    assert screened == []

    # One query's Foldseek TSV changes: only that query is screened.
    tsv = organism / "offtarget" / "foldseek_results" / "AF_Q2_output_foldseek" / "AF_Q2_vs_DB_results.tsv"
    tsv.write_text("AF_Q2\tv2\n")
    st = tsv.stat()
    os.utime(tsv, ns=(st.st_atime_ns, st.st_mtime_ns + 1_000_000))
    screened.clear()
    stats = fpa.screen_to_tsv(organism, human, output)
    assert screened == ["AF_Q2"]
    assert stats == first
    incremental = output.read_text()
    assert "v2" in incremental and "v1" in incremental

    # Same output as screening everything from scratch.
    output.unlink()
    output.with_name(output.name + fpa.QUERY_CACHE_SUFFIX).unlink()
    screened.clear()
    fpa.screen_to_tsv(organism, human, output)
    assert screened == ["AF_Q1", "AF_Q2"]
    assert output.read_text() == incremental


def test_screen_rescreens_everything_when_shared_inputs_change(tmp_path, monkeypatch):
    import os
    fpa, organism, human, output, screened = _screen_setup(tmp_path, monkeypatch)
    fpa.screen_to_tsv(organism, human, output)
    db = human / "DB_foldseek" / "DB_human_reference"
    st = db.stat()
    os.utime(db, ns=(st.st_atime_ns, st.st_mtime_ns + 1_000_000))
    screened.clear()
    fpa.screen_to_tsv(organism, human, output)
    assert screened == ["AF_Q1", "AF_Q2"]


def test_query_index_finds_any_locus_prefix_and_skips_uniprot_files(tmp_path):
    """The index used to glob PA14_*, so every other organism got an empty index and
    the screen reported query_structure_missing for all of its queries."""
    from ftscripts import foldseek_pocket_alignment as fpa

    structures = tmp_path / "structures"
    gene = structures / "MPN_0010"
    (gene / "P12345").mkdir(parents=True)
    (gene / "P12345" / "PDB_1ABC.pdb").write_text("")
    (gene / "P12345" / "AF_P12345.pdb").write_text("")
    # Pocket PDBs and the UniProt tables are not query structures
    (gene / "pockets").mkdir()
    (gene / "pockets" / "pocket1.pdb").write_text("")
    (structures / "uniprot_files" / "sub").mkdir(parents=True)
    (structures / "uniprot_files" / "sub" / "PDB_9XYZ.pdb").write_text("")
    (structures / "ORG_final_structure_summary.tsv").write_text("")

    index = fpa.query_index(structures)
    assert sorted(index) == ["AF_P12345", "PDB_1ABC"]
    assert index["PDB_1ABC"] == [("MPN_0010", gene / "P12345" / "PDB_1ABC.pdb", gene / "pockets")]
    assert index["AF_P12345"] == [("MPN_0010", gene / "P12345" / "AF_P12345.pdb", gene / "pockets")]
    assert fpa.query_index(tmp_path / "absent") == {}


def test_named_query_is_screened_even_when_it_is_not_a_reference(tmp_path, monkeypatch):
    """Without --query only current references are screened, so a replaced structure is
    left out; a named query is screened as asked."""
    import argparse
    from ftscripts import foldseek_pocket_alignment as fpa

    organism = tmp_path / "ORG"
    for query in ("AF_Q1", "PDB_2DEF_A_ref"):
        folder = organism / "offtarget" / "foldseek_results" / f"{query}_output_foldseek"
        folder.mkdir(parents=True)
        (folder / f"{query}_vs_DB_results.tsv").write_text("")
    monkeypatch.setattr(fpa, "current_references", lambda org: {"AF_Q1"})

    files, skipped, _ = fpa._select_files(argparse.Namespace(query=None), organism)
    assert [f.parent.name for f in files] == ["AF_Q1_output_foldseek"]
    assert skipped == 1

    files, skipped, _ = fpa._select_files(
        argparse.Namespace(query="PDB_2DEF_A_ref"), organism)
    assert [f.parent.name for f in files] == ["PDB_2DEF_A_ref_output_foldseek"]
    assert skipped == 0
