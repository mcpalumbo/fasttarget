#!/usr/bin/env python3
"""Screen the organism's pockets against the residue-level Foldseek human alignments.

One row is written for every pocket intersecting a significant Foldseek hit.
This tests structural correspondence, not the presence of a human binding pocket
or binding of a particular compound. Run after the Foldseek TSVs have finished.

Usage:
    python -m ftscripts.foldseek_pocket_alignment \
      organism/<organism_name> databases/human_structures \
      organism/<organism_name>/offtarget/pocket_human_alignment.tsv
"""

from __future__ import annotations

import argparse
import csv
import hashlib
import json
import logging
import os
import re
from collections import defaultdict
from dataclasses import dataclass
from functools import lru_cache
from pathlib import Path
from statistics import mean

from Bio.Align import PairwiseAligner, substitution_matrices
from tqdm import tqdm
from Bio.Data.PDBData import protein_letters_3to1_extended


AA3 = dict(zip(
    "ALA ARG ASN ASP CYS GLU GLN GLY HIS ILE LEU LYS MET PHE PRO SER THR TRP TYR VAL".split(),
    "ARNDCEQGHILKMFPSTWYV",
))
AA3.update(MSE="M", FME="M", SEC="U", PYL="O", CSO="C", CME="C",
           KCX="K", LLP="K", MLY="K", TPO="T", SEP="S", PTR="Y")


def residue_letter(resname: str) -> str:
    """One-letter code; post-translationally modified residues map to their parent.

    Anything else that carries a C-alpha (e.g. a D-Ala-D-Ala ligand) becomes
    "X": it keeps its position so indices match Foldseek, which indexes every
    residue with a CA, but X residues are never compared as pocket amino acids.
    """
    resname = resname.strip().upper()
    letter = AA3.get(resname) or protein_letters_3to1_extended.get(resname, "X")
    return letter if len(letter) == 1 and letter.isalpha() else "X"
# Deliberately overlapping classes: histidine is aromatic and may be basic;
# methionine is aliphatic and sulfur-containing. These are descriptive labels,
# not evidence that two residues make the same ligand contacts.
CHEMICAL_GROUPS = {
    "basic": set("KRH"), "acidic": set("DE"), "aromatic": set("FWYH"),
    "aliphatic": set("AVILM"), "polar_uncharged": set("STNQ"),
    "hydroxyl": set("STY"), "amide": set("NQ"), "sulfur": set("CM"),
    "small": set("AGST"),
}
BLOSUM62 = substitution_matrices.load("BLOSUM62")
PREDICTED_PREFIXES = ("AF_", "CB_")
SCREEN_VERSION = 9
POCKET_ID = re.compile(r"([A-Za-z0-9])_(-?\d+)([A-Za-z]?)$")
FIELDS = [
    "gene", "query", "target", "human_uniprot", "method", "pocket", "pocket_score", "score_kind",
    "pocket_residues", "mapped_residues", "mapped_fraction", "mapped_pairs",
    "pocket_identity", "pocket_blosum62_positives", "pocket_blosum62_mean",
    "pocket_substitutions",
    "pocket_lddt_mean", "pocket_lddt_low_fraction",
    "query_pocket_plddt", "query_mapped_plddt", "target_mapped_plddt",
    "query_model_plddt", "target_model_plddt", "query_low_conf_fraction",
    "target_low_conf_fraction", "query_is_model", "target_is_model",
    "evalue", "prob", "alnlen", "qcov", "tcov", "lddt", "qtmscore",
    "ttmscore", "alntmscore", "assessment", "reason",
]


def number(value: str | None) -> float | None:
    try:
        return float(value) if value not in (None, "") else None
    except (TypeError, ValueError):
        return None


def rounded(values, digits=3):
    values = [v for v in values if v is not None]
    return round(mean(values), digits) if values else None


def key_label(key: tuple[str, int, str]) -> str:
    return f"{key[0]}:{key[1]}{key[2]}"


def human_uniprot(target: str) -> str | None:
    if target.startswith("AF_"):
        return target[3:]
    if target.startswith("PDB_"):
        return target.split("_", 2)[1]
    return None


def shared_chemistry(first: str, second: str) -> list[str]:
    """Chemical properties shared by two different amino acids."""
    return [name for name, group in CHEMICAL_GROUPS.items()
            if first in group and second in group]


def blosum62_score(first: str, second: str) -> float | None:
    try:
        return float(BLOSUM62[first, second])
    except (KeyError, IndexError):
        return None


@dataclass(frozen=True)
class Residue:
    key: tuple[str, int, str]
    aa: str
    confidence: float | None


@lru_cache(maxsize=256)
def pdb_ligand_keys(path: str) -> frozenset:
    """HETATM residues with a CA atom that are not peptide-bonded to the chain.

    Free ligands such as citrate, pyruvate or SAH carry an atom named " CA ".
    A HETATM residue is part of the polymer (a modified amino acid such as CSD
    or MLZ) when its N lies within 2 A of the previous residue's C, or its C
    within 2 A of the next residue's N.
    """
    if Path(path).suffix.lower() in (".cif", ".mmcif"):
        return frozenset()
    order, atoms, hetero = [], {}, set()
    with open(path, encoding="utf-8", errors="replace") as handle:
        for line in handle:
            if line.startswith("ENDMDL"):
                break
            if not line.startswith(("ATOM  ", "HETATM")):
                continue
            name = line[12:16]
            if name not in (" N  ", " CA ", " C  "):
                continue
            try:
                key = (line[21].strip(), int(line[22:26]), line[26].strip())
                xyz = (float(line[30:38]), float(line[38:46]), float(line[46:54]))
            except (ValueError, IndexError):
                continue
            if key not in atoms:
                atoms[key] = {}
                order.append(key)
            atoms[key].setdefault(name.strip(), xyz)
            if line.startswith("HETATM"):
                hetero.add(key)

    def bonded(first, second):
        c, n = atoms[first].get("C"), atoms[second].get("N")
        return c is not None and n is not None and \
            sum((a - b) ** 2 for a, b in zip(c, n)) <= 4.0

    order = [k for k in order if "CA" in atoms[k]]
    ligands = set()
    for i, key in enumerate(order):
        if key not in hetero:
            continue
        before = order[i - 1] if i and order[i - 1][0] == key[0] else None
        after = order[i + 1] if i + 1 < len(order) and order[i + 1][0] == key[0] else None
        linked = (before is not None and bonded(before, key)) or (after is not None and bonded(key, after))
        if not linked:
            ligands.add(key)
    return frozenset(ligands)


@lru_cache(maxsize=256)
def pdb_nonstandard_keys(path: str) -> frozenset:
    """HETATM residues whose name is not a standard or common modified amino acid (AA3)."""
    if Path(path).suffix.lower() in (".cif", ".mmcif"):
        return frozenset()
    keys = set()
    with open(path, encoding="utf-8", errors="replace") as handle:
        for line in handle:
            if line.startswith("ENDMDL"):
                break
            if line.startswith("HETATM") and line[12:16] == " CA " and line[17:20].strip() not in AA3:
                try:
                    keys.add((line[21].strip(), int(line[22:26]), line[26].strip()))
                except (ValueError, IndexError):
                    pass
    return frozenset(keys)


def foldseek_view(residues: tuple, path: str, length: int | None) -> tuple:
    """Residues indexed as Foldseek did.

    Foldseek's parser indexes some HETATM residues with a CA and skips others:
    it keeps D-Ala-D-Ala ligands and CSD/MLZ in the chain, but drops citrate and
    an unknown in-chain residue such as DDZ (formylglycine). Candidate views, in
    order: everything with a CA; without unbonded ligands; standard residues only.
    The first whose length matches Foldseek's is used; alignment_pairs still
    checks the aligned letters.
    """
    if length is None or len(residues) == length:
        return residues
    ligands = pdb_ligand_keys(path)
    polymer = tuple(r for r in residues if r.key not in ligands)
    if len(polymer) == length:
        return polymer
    nonstandard = pdb_nonstandard_keys(path)
    standard = tuple(r for r in residues if r.key not in nonstandard)
    return standard if len(standard) == length else residues


@lru_cache(maxsize=256)
def pdb_residues(path: str) -> tuple[Residue, ...]:
    """Residues in Foldseek sequence order, retaining original PDB numbering."""
    if Path(path).suffix.lower() in (".cif", ".mmcif"):
        from Bio.PDB import MMCIFParser

        structure = MMCIFParser(QUIET=True).get_structure("human", path)
        model = next(structure.get_models(), None)
        residues = []
        if model is not None:
            for chain in model:
                for residue in chain:
                    if "CA" not in residue or residue["CA"].element != "C" \
                            or residue.resname.strip() == "HOH":
                        continue
                    key = (chain.id.strip(), residue.id[1], residue.id[2].strip())
                    residues.append(Residue(key, residue_letter(residue.resname),
                                            float(residue["CA"].bfactor)))
        return tuple(residues)
    ligands = pdb_ligand_keys(path)
    residues = []
    seen = set()
    with open(path, encoding="utf-8", errors="replace") as handle:
        for line in handle:
            if line.startswith("ENDMDL"):
                break
            # Exact " CA " keeps C-alpha atoms and excludes calcium ions ("CA  ").
            if not line.startswith(("ATOM  ", "HETATM")) or line[12:16] != " CA ":
                continue
            try:
                key = (line[21].strip(), int(line[22:26]), line[26].strip())
                if key in seen:
                    continue
                confidence = float(line[60:66])
            except (ValueError, IndexError):
                continue
            seen.add(key)
            letter = "X" if key in ligands else residue_letter(line[17:20])
            residues.append(Residue(key, letter, confidence))
    if residues and max(r.confidence for r in residues) <= 1:
        residues = [Residue(r.key, r.aa, r.confidence * 100) for r in residues]
    return tuple(residues)


@lru_cache(maxsize=2)
def foldseek_sequence_index(database: str) -> dict[str, tuple[int, int]]:
    """Map a Foldseek target name to its amino-acid DB offset and length."""
    base = Path(database)
    offsets = {}
    with base.with_suffix(".index").open() as handle:
        for line in handle:
            key, offset, length = line.rstrip("\n").split("\t")[:3]
            offsets[int(key)] = (int(offset), int(length))
    names = {}
    with base.with_suffix(".lookup").open() as handle:
        for line in handle:
            key, name, *_ = line.rstrip("\n").split("\t")
            if int(key) in offsets:
                names[name] = offsets[int(key)]
    return names


@lru_cache(maxsize=512)
def foldseek_target_sequence(database: str, target: str) -> str:
    offset, length = foldseek_sequence_index(database)[target]
    with open(database, "rb") as handle:
        handle.seek(offset)
        return handle.read(length).rstrip(b"\n\x00").decode("ascii")


@lru_cache(maxsize=256)
def target_residues_in_foldseek_order(path: str, database: str, target: str,
                                      chain: str | None = None):
    """Map Foldseek target positions to actual PDB/mmCIF residue identifiers.

    Foldseek can retain modified residues or omit atoms differently from a PDB
    parser. Never use raw PDB list offsets when its sequence differs from the
    sequence Foldseek indexed.
    """
    observed = pdb_residues(path)
    if chain is not None:
        observed = tuple(r for r in observed if r.key[0] == chain)
    try:
        sequence = foldseek_target_sequence(database, target)
    except (KeyError, OSError, UnicodeDecodeError):
        return (), "target_missing_from_foldseek_sequence_database"
    observed_sequence = "".join(residue.aa for residue in observed)
    if sequence == observed_sequence:
        return observed, None
    aligner = PairwiseAligner()
    aligner.mode = "global"
    aligner.match_score = 2
    aligner.mismatch_score = -2
    aligner.open_gap_score = -5
    aligner.extend_gap_score = -0.5
    alignment = aligner.align(sequence, observed_sequence)[0]
    mapped = [None] * len(sequence)
    identical = 0
    paired = 0
    for (start, end), (obs_start, obs_end) in zip(*alignment.aligned):
        for index, observed_index in zip(range(start, end), range(obs_start, obs_end)):
            paired += 1
            identical += sequence[index] == observed_sequence[observed_index]
            mapped[index] = observed[observed_index]
    if not paired or identical / paired < 0.98 or paired / len(sequence) < 0.90:
        return (), "target_structure_sequence_not_reconciled"
    return tuple(mapped), None


def human_structure_path(human: Path, target: str) -> tuple[Path | None, str | None]:
    """Locate a target structure; Foldseek names multi-chain files <file>_<chain>."""
    for suffix in (".pdb", ".cif"):
        if (human / f"{target}{suffix}").is_file():
            return human / f"{target}{suffix}", None
    base, _, chain = target.rpartition("_")
    if base and chain:
        for suffix in (".pdb", ".cif"):
            if (human / f"{base}{suffix}").is_file():
                return human / f"{base}{suffix}", chain
    return None, None


def pocket_key(token: str) -> tuple[str, int, str] | None:
    match = POCKET_ID.fullmatch(token.strip())
    return (match[1], int(match[2]), match[3]) if match else None


def load_pockets(pocket_root: Path, query: str):
    """Yield method, pocket name, score, and PDB residue keys."""
    p2rank = pocket_root / f"{query}_p2rank" / f"{query}.pdb_predictions.csv"
    if p2rank.is_file():
        with p2rank.open(newline="") as handle:
            for row in csv.DictReader(handle, skipinitialspace=True):
                row = {k.strip(): v.strip() for k, v in row.items() if k}
                keys = {key for token in row.get("residue_ids", "").split()
                        if (key := pocket_key(token)) is not None}
                if keys:
                    yield "p2rank", row["name"], number(row.get("probability")), "probability", keys

    fp_dir = pocket_root / f"{query}_fpocket"
    properties_path = fp_dir / "all_pockets.json"
    if properties_path.is_file():
        properties = json.loads(properties_path.read_text())
        properties = properties.get(query.removeprefix("AF_").removeprefix("PDB_"),
                                    next(iter(properties.values()), {}))
        if not isinstance(properties, dict):
            properties = {}
        for name, values in properties.items():
            match = re.search(r"(\d+)$", name)
            if not match or not isinstance(values, dict):
                continue
            atom_file = fp_dir / "pockets" / f"pocket{match[1]}_atm.pdb"
            if not atom_file.is_file():
                continue
            keys = set()
            with atom_file.open(errors="replace") as handle:
                for line in handle:
                    if line.startswith("ATOM"):
                        try:
                            keys.add((line[21].strip(), int(line[22:26]), line[26].strip()))
                        except (ValueError, IndexError):
                            pass
            if keys:
                yield "fpocket", name, number(values.get("Druggability Score")), "druggability_score", keys


def query_index(structures_dir: Path):
    """Index only primary query PDBs, never the numerous pocket PDB files.

    Every directory under structures/ is a locus, whatever the organism's locus tag
    prefix, except uniprot_files, which holds the per-organism UniProt tables.
    A missing structures/ gives an empty index, as the earlier glob did.
    """
    result = defaultdict(list)
    if not structures_dir.is_dir():
        return result
    for gene_dir in sorted(structures_dir.iterdir()):
        if not gene_dir.is_dir() or gene_dir.name == "uniprot_files":
            continue
        for subdir in gene_dir.iterdir():
            if not subdir.is_dir() or subdir.name == "pockets":
                continue
            for pdb in list(subdir.glob("*.pdb")) + list(subdir.glob("*.cif")):
                result[pdb.stem].append((gene_dir.name, pdb, gene_dir / "pockets"))
    return result


def alignment_pairs(row: dict, query: tuple[Residue, ...], target: tuple[Residue, ...]):
    """Return (query residue, target residue, lDDT) for each aligned pair.

    Foldseek starts are 1-based sequence indices; verify letters to catch an
    incompatible PDB or shifted numbering before using a residue map.
    """
    qaln, taln = row.get("qaln", ""), row.get("taln", "")
    if not qaln or len(qaln) != len(taln):
        return None, "missing_or_unequal_alignments"
    try:
        qpos, tpos = int(row["qstart"]) - 1, int(row["tstart"]) - 1
        if int(row["qlen"]) != len(query) or int(row["tlen"]) != len(target):
            return None, "foldseek_and_structure_length_mismatch"
        local_lddt = [float(v) for v in row["lddtfull"].split(",") if v]
    except (KeyError, ValueError):
        return None, "invalid_alignment_coordinates_or_lddt"
    pairs = []
    bad_letters = 0
    compared = 0
    li = 0
    for qa, ta in zip(qaln, taln):
        qr = query[qpos] if qa != "-" and 0 <= qpos < len(query) else None
        tr = target[tpos] if ta != "-" and 0 <= tpos < len(target) else None
        if qa != "-" and not 0 <= qpos < len(query) or ta != "-" and not 0 <= tpos < len(target):
            return None, "alignment_outside_structure"
        for letter, residue in ((qa, qr), (ta, tr)):
            if residue is not None and residue.aa != "X" and letter != "X":
                compared += 1
                bad_letters += residue.aa != letter
        if qa != "-" and ta != "-":
            if li >= len(local_lddt):
                return None, "lddtfull_shorter_than_aligned_pairs"
            # Only amino acid vs amino acid: skip ligands/unknowns indexed as X.
            if qr is not None and tr is not None and "X" not in (qr.aa, tr.aa):
                pairs.append((qr, tr, local_lddt[li]))
            li += 1
        qpos += qa != "-"
        tpos += ta != "-"
    if li != len(local_lddt):
        return None, "lddtfull_longer_than_aligned_pairs"
    if compared and bad_letters / compared > 0.05:
        return None, "structure_sequence_mismatch"
    return pairs, None


def assess(row, method, pocket_name, score, score_kind, keys, query, target, pairs, error,
           min_pocket_coverage, min_local_lddt, min_qtm, min_plddt,
           min_mapped_residues=0, max_low_conf_fraction=1.0):
    qmodel = row["query"].startswith(PREDICTED_PREFIXES)
    tmodel = row["target"].startswith(PREDICTED_PREFIXES)
    q_by_key = {r.key: r for r in query}
    pocket_pairs = [(q, t, l) for q, t, l in (pairs or []) if q.key in keys]
    mapped = {q.key for q, _, _ in pocket_pairs}
    q_all_conf = [q_by_key[key].confidence for key in keys if key in q_by_key] if qmodel else []
    q_conf = [q.confidence for q, _, _ in pocket_pairs] if qmodel else []
    t_conf = [t.confidence for _, t, _ in pocket_pairs] if tmodel else []
    local_lddt = [l for _, _, l in pocket_pairs]
    fraction = len(mapped) / len(keys)
    identity = sum(q.aa == t.aa for q, t, _ in pocket_pairs) / len(pocket_pairs) if pocket_pairs else None
    substitution_scores = [blosum62_score(q.aa, t.aa) for q, t, _ in pocket_pairs]
    known_scores = [v for v in substitution_scores if v is not None]
    positives = sum(v > 0 for v in known_scores) / len(known_scores) if known_scores else None
    substitutions = ";".join(
        f"{key_label(q.key)}{q.aa}>{key_label(t.key)}{t.aa}"
        f"[{','.join(shared_chemistry(q.aa, t.aa)) or 'different'}]"
        for q, t, _ in pocket_pairs if q.aa != t.aa
    )
    qtm = number(row.get("qtmscore"))
    reasons = []
    if error:
        assessment = "invalid_mapping"
        reasons.append(error)
    else:
        if fraction < min_pocket_coverage:
            reasons.append("low_pocket_coverage")
        if len(mapped) < min_mapped_residues:
            reasons.append("too_few_mapped_pocket_residues")
        if rounded(local_lddt) is None or rounded(local_lddt) < min_local_lddt:
            reasons.append("low_local_lddt")
        if qmodel and (rounded(q_conf) is None or rounded(q_conf) < min_plddt
                       or rounded(q_all_conf) is None or rounded(q_all_conf) < min_plddt
                       or sum(v < min_plddt for v in q_conf) / len(q_conf) > max_low_conf_fraction):
            reasons.append("low_or_missing_query_plddt")
        if tmodel and (rounded(t_conf) is None or rounded(t_conf) < min_plddt
                       or sum(v < min_plddt for v in t_conf) / len(t_conf) > max_low_conf_fraction):
            reasons.append("low_or_missing_target_plddt")
        if reasons:
            assessment = "weak_or_uncertain"
        elif qtm is None or qtm < min_qtm:
            assessment = "local_match_review"
            reasons.append("low_query_tm_global")
        else:
            assessment = "structural_candidate"
    return {
        "method": method, "pocket": pocket_name, "pocket_score": score, "score_kind": score_kind,
        "pocket_residues": len(keys), "mapped_residues": len(mapped),
        "mapped_fraction": round(fraction, 3),
        "mapped_pairs": ";".join(f"{key_label(q.key)}>{key_label(t.key)}" for q, t, _ in pocket_pairs),
        "pocket_identity": round(identity, 3) if identity is not None else None,
        "pocket_blosum62_positives": round(positives, 3) if positives is not None else None,
        "pocket_blosum62_mean": rounded(known_scores),
        "pocket_substitutions": substitutions,
        "pocket_lddt_mean": rounded(local_lddt),
        "pocket_lddt_low_fraction": round(sum(x < min_local_lddt for x in local_lddt) / len(local_lddt), 3)
        if local_lddt else None,
        "query_pocket_plddt": rounded(q_all_conf) if qmodel else None,
        "query_mapped_plddt": rounded(q_conf) if qmodel else None,
        "target_mapped_plddt": rounded(t_conf) if tmodel else None,
        "query_model_plddt": rounded(r.confidence for r in query) if qmodel else None,
        "target_model_plddt": rounded(r.confidence for r in target if r is not None) if tmodel else None,
        "query_low_conf_fraction": round(sum(v < min_plddt for v in q_conf) / len(q_conf), 3)
        if q_conf else None,
        "target_low_conf_fraction": round(sum(v < min_plddt for v in t_conf) / len(t_conf), 3)
        if t_conf else None,
        "query_is_model": qmodel, "target_is_model": tmodel,
        "assessment": assessment, "reason": ";".join(reasons),
    }


def current_references(organism: Path) -> set[str] | None:
    """Names of the structures marked as reference now, or None if unavailable.

    A reference replaced later (e.g. a chimeric PDB) leaves its Foldseek folder
    behind; those results must not be screened as if they were current.
    """
    import contextlib
    import io
    import logging
    try:
        from . import structures
    except ImportError:
        return None
    try:
        # Loci without a reference were already reported by the structure stage
        logging.disable(logging.WARNING)
        with contextlib.redirect_stdout(io.StringIO()):
            refs = structures.get_all_reference_structures(
                str(organism.parent), organism.name, path_mode=False)
    except Exception:
        return None
    finally:
        logging.disable(logging.NOTSET)
    names = {name for name in refs.values() if name}
    return names or None


def _select_files(args, org: Path):
    """Foldseek result TSVs to screen and the number skipped.

    Without --query, only the structures that are references now are screened. A
    named query is screened as asked, whatever the references say.
    """
    files = sorted((org / "offtarget" / "foldseek_results").glob("*_output_foldseek/*results.tsv"))
    references = current_references(org)
    if args.query:
        files = [p for p in files if p.parent.name == f"{args.query}_output_foldseek"]
        if not files:
            raise FileNotFoundError(f"Foldseek TSV not found for query {args.query}")
        return files, 0, references
    skipped = 0
    if references is not None:
        # A structure the pipeline chose and later replaced leaves its Foldseek folder
        # behind, and its pockets belong to a structure that is no longer in use.
        kept = [p for p in files
                if p.parent.name.removesuffix("_output_foldseek") in references]
        skipped = len(files) - len(kept)
        files = kept
    if not files:
        raise FileNotFoundError(f"No Foldseek TSVs found under {org / 'offtarget' / 'foldseek_results'}")
    return files, skipped, references


def _query_name(result_file: Path) -> str:
    return result_file.parent.name.removesuffix("_output_foldseek")


def _screen_query(args, result_file: Path, queries, human: Path, writer, stats) -> None:
    """Rows of one Foldseek result file (one query structure)."""
    query_name = _query_name(result_file)
    if query_name not in queries:
        blank = dict.fromkeys(FIELDS)
        blank.update(query=query_name, assessment="query_structure_missing",
                     reason="query_pdb_not_found_under_structures")
        writer.writerow(blank)
        stats["query_structure_missing"] += 1
        return
    for gene, query_path, pocket_root in queries.get(query_name, []):
        pockets = [p for p in load_pockets(pocket_root, query_name)
                   if p[2] is not None and p[2] >=
                   (args.min_p2rank_probability if p[0] == "p2rank" else args.min_fpocket_ds)]
        if not pockets:
            blank = dict.fromkeys(FIELDS)
            blank.update(gene=gene, query=query_name, assessment="no_selected_pocket",
                         reason="no_pocket_above_score_threshold_or_pocket_files_missing")
            writer.writerow(blank)
            stats["queries_without_pockets"] += 1
            continue
        query_all = pdb_residues(str(query_path))
        chain_views = {}

        def chain_view(foldseek_query: str, length: int | None = None):
            """Multi-chain queries are split by Foldseek into <query>_<chain>."""
            if (foldseek_query, length) not in chain_views:
                chain = foldseek_query[len(query_name) + 1:] \
                    if foldseek_query.startswith(query_name + "_") else None
                residues = tuple(r for r in query_all if r.key[0] == chain) if chain else query_all
                residues = foldseek_view(residues, str(query_path), length)
                key_to_index = {r.key: i + 1 for i, r in enumerate(residues)}
                chain_views[(foldseek_query, length)] = (residues, [
                    (m, n, s, kind, keys, {key_to_index[k] for k in keys if k in key_to_index})
                    for m, n, s, kind, keys in pockets])
            return chain_views[(foldseek_query, length)]

        query = query_all
        indexed_pockets = chain_view(query_name)[1]
        seen = set()
        with result_file.open(newline="") as handle:
            reader = csv.DictReader(handle, delimiter="\t")
            for hit in reader:
                evalue = number(hit.get("evalue"))
                if evalue is None or evalue > args.max_evalue:
                    continue
                try:
                    qstart, qend = int(hit["qstart"]), int(hit["qend"])
                except (KeyError, ValueError):
                    continue
                query, hit_pockets = chain_view(hit.get("query") or query_name,
                                                int(number(hit.get("qlen")) or 0) or None)
                intersecting = [p for p in hit_pockets if any(qstart <= i <= qend for i in p[5])]
                if not intersecting:
                    continue
                target_path, target_chain = human_structure_path(human, hit["target"])
                if target_path is None:
                    stats["missing_human_structures"] += 1
                    continue
                target, target_error = target_residues_in_foldseek_order(
                    str(target_path), str(human / "DB_foldseek" / "DB_human_reference"),
                    hit["target"], target_chain)
                pairs, error = (None, target_error) if target_error else alignment_pairs(hit, query, target)
                for method, name, score, kind, keys, _ in intersecting:
                    seen.add((method, name))
                    result = assess(hit, method, name, score, kind, keys, query, target,
                                    pairs, error, args.min_pocket_coverage, args.min_local_lddt,
                                    args.min_qtm, args.min_plddt, args.min_mapped_residues,
                                    args.max_low_conf_fraction)
                    result.update(gene=gene, query=query_name, target=hit["target"],
                                  human_uniprot=human_uniprot(hit["target"]))
                    result.update({k: hit.get(k) for k in
                                   ("evalue", "prob", "alnlen", "qcov", "tcov", "lddt",
                                    "qtmscore", "ttmscore", "alntmscore")})
                    writer.writerow(result)
                    stats[result["assessment"]] += 1
        query = query_all
        q_by_key = {r.key: r for r in query}
        for method, name, score, kind, keys, _ in indexed_pockets:
            if (method, name) in seen:
                continue
            qmodel = query_name.startswith(PREDICTED_PREFIXES)
            blank = dict.fromkeys(FIELDS)
            blank.update(gene=gene, query=query_name, method=method, pocket=name,
                         pocket_score=score, score_kind=kind, pocket_residues=len(keys),
                         mapped_residues=0, mapped_fraction=0.0,
                         query_is_model=qmodel,
                         query_pocket_plddt=rounded(q_by_key[k].confidence for k in keys if k in q_by_key)
                         if qmodel else None,
                         query_model_plddt=rounded(r.confidence for r in query) if qmodel else None,
                         assessment="no_evaluable_hit",
                         reason="no_significant_hit_intersects_pocket_or_human_structure_missing")
            writer.writerow(blank)
            stats["no_evaluable_hit"] += 1
        stats["queries_processed"] += 1


def run(args, writer):
    org = Path(args.organism)
    queries = query_index(org / "structures")
    human = Path(args.human_structures)
    files, skipped, references = _select_files(args, org)
    stats = defaultdict(int)
    if references is not None:
        stats["stale_foldseek_results_skipped"] = skipped
    for result_file in files:
        _screen_query(args, result_file, queries, human, writer, stats)
    return dict(stats)


def _stat_line(path: Path) -> str:
    try:
        stat = path.stat()
    except FileNotFoundError:
        return f"{path}:missing\n"
    return f"{path}:{stat.st_size}:{stat.st_mtime_ns}\n"


def _query_signature(result_files: list[Path], indexed) -> str:
    """Stat signature of one query's inputs: its Foldseek TSVs, query structures and
    pocket files (fpocket and P2Rank)."""
    digest = hashlib.sha256()
    for result_file in result_files:
        digest.update(_stat_line(result_file).encode())
        query_name = _query_name(result_file)
        for gene, query_path, pocket_root in indexed.get(query_name, []):
            fpocket_dir = pocket_root / f"{query_name}_fpocket"
            digest.update(gene.encode())
            for path in (query_path, pocket_root / f"{query_name}_p2rank" / f"{query_name}.pdb_predictions.csv",
                         fpocket_dir / "all_pockets.json",
                         *sorted((fpocket_dir / "pockets").glob("pocket*_atm.pdb"))):
                digest.update(_stat_line(path).encode())
    return digest.hexdigest()[:16]


def _previous_groups(output: Path):
    """Yield (query, rows) of an earlier output, rows grouped as written."""
    try:
        handle = output.open(newline="")
    except FileNotFoundError:
        return
    with handle:
        reader = csv.reader(handle, delimiter="\t")
        if next(reader, None) != FIELDS:
            return
        query, rows = None, []
        for row in reader:
            if len(row) != len(FIELDS):
                return  # unexpected layout: nothing more is reused
            if row[1] != query and rows:
                yield query, rows
                rows = []
            query = row[1]
            rows.append(row)
        if rows:
            yield query, rows


class _PreviousRows:
    """Rows of the previous output, read forward in the order they were written."""

    def __init__(self, output: Path):
        self.groups = _previous_groups(output)
        self.pending = None

    def take(self, query: str):
        """Rows of query, or None if the previous output does not hold them next."""
        if self.pending is None:
            self.pending = next(self.groups, None)
        skipped = []
        while self.pending is not None and self.pending[0] != query:
            skipped.append(self.pending)
            self.pending = next(self.groups, None)
        if self.pending is None:
            # Not found ahead: order changed. Put nothing back; the query is recomputed.
            return None
        rows = self.pending[1]
        self.pending = None
        return rows


QUERY_CACHE_SUFFIX = ".queries.json"


def screen_to_tsv(organism: Path, human_structures: Path, output: Path):
    """Run from FastTarget, refreshing the TSV when Foldseek/pocket inputs change.

    Each query structure is fingerprinted separately (stat signature of its Foldseek
    TSV, structure and pocket files). Only queries whose inputs changed are screened
    again; the rows of the others are copied from the previous output. Options, this
    module's code, the human structures and the set of current references apply to
    every query: a change there screens everything again.
    """
    import time
    from . import files as cache_files

    started = time.monotonic()
    organism = Path(organism)
    human_structures = Path(human_structures)
    output = Path(output)
    args = argparse.Namespace(organism=organism, human_structures=human_structures,
                              query=None, max_evalue=0.01, min_pocket_coverage=0.7,
                              min_local_lddt=0.5, min_qtm=0.5, min_plddt=70.0,
                              min_p2rank_probability=0.5, min_fpocket_ds=0.5,
                              min_mapped_residues=0, max_low_conf_fraction=1.0)
    print("Pocket-human alignment: checking which queries changed since the last run")
    result_files = sorted((organism / "offtarget" / "foldseek_results").glob(
        "*_output_foldseek/*results.tsv"))
    if not result_files:
        raise FileNotFoundError("Foldseek pocket screen needs completed Foldseek TSVs")
    files, skipped, references = _select_files(args, organism)
    indexed = query_index(organism / "structures")
    by_query: dict[str, list[Path]] = {}
    for result_file in files:
        by_query.setdefault(_query_name(result_file), []).append(result_file)
    signatures = {query: _query_signature(paths, indexed) for query, paths in by_query.items()}

    shared = hashlib.sha256()
    shared.update(json.dumps({key: str(value) for key, value in vars(args).items()}, sort_keys=True).encode())
    shared.update(cache_files.code_fingerprint(__file__).encode())
    shared.update("\n".join(sorted(references or ())).encode())
    for path in [human_structures / "DB_foldseek" / "DB_human_reference",
                 *sorted(human_structures.glob("*.pdb")), *sorted(human_structures.glob("*.cif"))]:
        shared.update(_stat_line(path).encode())
    shared_signature = shared.hexdigest()[:16]

    digest = hashlib.sha256(shared_signature.encode())
    for query in sorted(signatures):
        digest.update(f"{query}:{signatures[query]}\n".encode())
    parameters = {"screen_version": SCREEN_VERSION, "input_signature": digest.hexdigest()[:16],
                  "foldseek_files": len(result_files)}
    print(f"Pocket-human alignment: {len(signatures)} queries checked "
          f"({time.monotonic() - started:.0f} s)")
    if cache_files.manifest_matches(str(output), parameters, label=output.name):
        print(f"Pocket-human alignment already current: {output}")
        return None

    cache_path = output.with_name(output.name + QUERY_CACHE_SUFFIX)
    previous = {}
    try:
        cached = json.loads(cache_path.read_text())
        if (cached.get("screen_version") == SCREEN_VERSION and cached.get("shared") == shared_signature
                and output.is_file()):
            previous = cached.get("queries", {})
    except (OSError, ValueError, AttributeError):
        previous = {}
    pending = [query for query in by_query
               if previous.get(query, {}).get("signature") != signatures[query]]
    if not previous:
        print("Pocket-human alignment: no reusable previous output (first run, or options, code, "
              "human structures or references changed)")
    print(f"Pocket-human alignment: screening {len(pending)} of {len(by_query)} queries"
          + (" (changed since the last run)" if previous else " (all)"))
    logging.info("Pocket-human alignment: queries screened: %s", ", ".join(pending))

    human = Path(args.human_structures)
    output.parent.mkdir(parents=True, exist_ok=True)
    temporary = output.with_name(output.name + ".tmp")
    stats = defaultdict(int)
    if references is not None:
        stats["stale_foldseek_results_skipped"] = skipped
    query_cache = {}
    try:
        reuse = _PreviousRows(output) if previous else None
        with temporary.open("w", newline="") as handle:
            writer = csv.DictWriter(handle, fieldnames=FIELDS, delimiter="\t")
            writer.writeheader()
            raw = csv.writer(handle, delimiter="\t")
            for query, paths in tqdm(by_query.items(), total=len(by_query),
                                     desc="Pocket-human alignment", unit="query"):
                entry = previous.get(query)
                rows = None
                if reuse is not None and entry and entry.get("signature") == signatures[query]:
                    rows = reuse.take(query)
                if rows is not None:
                    raw.writerows(rows)
                    query_stats = entry.get("stats", {})
                else:
                    query_stats = defaultdict(int)
                    for result_file in paths:
                        _screen_query(args, result_file, indexed, human, writer, query_stats)
                    query_stats = dict(query_stats)
                for key, value in query_stats.items():
                    stats[key] += value
                query_cache[query] = {"signature": signatures[query], "stats": query_stats}
    except BaseException:
        temporary.unlink(missing_ok=True)
        raise
    cache_path.unlink(missing_ok=True)
    os.replace(temporary, output)
    stats = dict(stats)
    cache_files.write_manifest(str(output), parameters, extra={"summary": stats}, hash_output=False)
    cache_tmp = cache_path.with_name(cache_path.name + ".tmp")
    cache_tmp.write_text(json.dumps({"screen_version": SCREEN_VERSION, "shared": shared_signature,
                                     "queries": query_cache}))
    os.replace(cache_tmp, cache_path)
    print(f"Pocket-human alignment saved: {output} ({stats}, {time.monotonic() - started:.0f} s)")
    return stats


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("organism", type=Path)
    parser.add_argument("human_structures", type=Path)
    parser.add_argument("output", type=Path, help="TSV destination, or '-' for stdout")
    parser.add_argument("--query", help="Only process one Foldseek query identifier")
    parser.add_argument("--max-evalue", type=float, default=0.01)
    parser.add_argument("--min-pocket-coverage", type=float, default=0.7)
    parser.add_argument("--min-local-lddt", type=float, default=0.5)
    parser.add_argument("--min-qtm", type=float, default=0.5)
    parser.add_argument("--min-plddt", type=float, default=70.0)
    parser.add_argument("--min-mapped-residues", type=int, default=0)
    parser.add_argument("--max-low-conf-fraction", dest="max_low_conf_fraction", type=float, default=1.0)
    parser.add_argument("--min-p2rank-probability", type=float, default=0.5)
    parser.add_argument("--min-fpocket-ds", type=float, default=0.5)
    args = parser.parse_args()
    if str(args.output) == "-":
        import sys
        writer = csv.DictWriter(sys.stdout, fieldnames=FIELDS, delimiter="\t")
        writer.writeheader()
        stats = run(args, writer)
        print(json.dumps(stats), file=sys.stderr)
    else:
        args.output.parent.mkdir(parents=True, exist_ok=True)
        with args.output.open("w", newline="") as handle:
            writer = csv.DictWriter(handle, fieldnames=FIELDS, delimiter="\t")
            writer.writeheader()
            stats = run(args, writer)
        print(json.dumps(stats))


if __name__ == "__main__":
    main()
