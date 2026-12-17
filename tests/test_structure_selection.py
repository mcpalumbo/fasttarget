"""Choosing the one structure that represents a gene.

Every downstream step uses this choice: pockets are found on it, Foldseek
searches with it, and the druggability score comes from it. The rules are a
priority order with two cutoffs, so the cases that matter are the boundaries and
the fallbacks.

The first five tests are ported from an earlier local suite; the rest extend
them to the cutoff edges and the tie-breaks.
"""

import pytest

from ftscripts.structures import collect_structures_for_uniprot, select_reference_structure


def pdb(method, resolution, coverage):
    return {'structure_type': 'PDB', 'method': method,
            'resolution': resolution, 'coverage': coverage}


def alphafold(coverage=100):
    return {'structure_type': 'AlphaFold', 'method': 'AlphaFold', 'coverage': coverage}


# ------------------------------------------------------------ priority order

def test_an_eligible_xray_beats_a_better_resolution_em_structure():
    """X-ray is preferred over electron microscopy even at worse resolution."""
    structures = [
        pdb('Electron microscopy', 1.8, 100),
        pdb('X-ray diffraction', 1.9, 60),
        pdb('X-ray diffraction', 2.0, 90),
    ]

    assert select_reference_structure(structures) == 2


def test_coverage_decides_between_structures_of_similar_resolution():
    structures = [
        pdb('X-ray diffraction', 2.6, 60),
        pdb('X-ray diffraction', 3.2, 90),
        pdb('X-ray diffraction', 2.9, 80),
    ]

    assert select_reference_structure(structures) == 2


def test_alphafold_is_used_when_no_experimental_structure_passes():
    structures = [
        pdb('X-ray diffraction', 4.0, 100),   # resolution too poor
        pdb('X-ray diffraction', 2.0, 20),    # coverage too low
        alphafold(),
    ]

    assert select_reference_structure(structures) == 2


def test_nothing_is_selected_when_nothing_qualifies():
    """
    A gene with only unusable structures has no reference, which is a result:
    the pipeline reports it rather than picking a bad structure.
    """
    assert select_reference_structure([
        pdb('X-ray diffraction', 4.0, 100),
        pdb('X-ray diffraction', 2.0, 20),
    ]) is None
    assert select_reference_structure([]) is None


# ----------------------------------------------------------------- cutoffs

@pytest.mark.parametrize('resolution,selected', [
    (3.49, True),
    (3.5, True),     # inclusive: exactly at the limit still qualifies
    (3.51, False),
])
def test_the_resolution_cutoff_is_inclusive(resolution, selected):
    structures = [pdb('X-ray diffraction', resolution, 100)]

    assert (select_reference_structure(structures) == 0) is selected


@pytest.mark.parametrize('coverage,selected', [
    (40.1, True),
    (40.0, True),    # inclusive, as passes_cutoffs implements it
    (39.9, False),
])
def test_the_coverage_cutoff_is_inclusive(coverage, selected):
    structures = [pdb('X-ray diffraction', 2.0, coverage)]

    assert (select_reference_structure(structures) == 0) is selected


def test_the_cutoffs_can_be_relaxed_or_tightened():
    structures = [pdb('X-ray diffraction', 4.0, 50)]

    assert select_reference_structure(structures) is None
    assert select_reference_structure(structures, resolution_cutoff=5.0) == 0
    assert select_reference_structure(structures, resolution_cutoff=5.0,
                                      coverage_cutoff=60) is None


def test_a_structure_without_a_resolution_does_not_pass_as_perfect():
    """
    A missing resolution must not read as zero, which would make an unmeasured
    structure the best candidate.
    """
    structures = [
        {'structure_type': 'PDB', 'method': 'X-ray diffraction',
         'resolution': None, 'coverage': 100},
        pdb('X-ray diffraction', 2.0, 80),
    ]

    assert select_reference_structure(structures) == 1


# ---------------------------------------------------- building the candidates

def test_a_good_pdb_structure_is_enough_on_its_own():
    """No AlphaFold candidate is added when an experimental one qualifies."""
    info = {
        'Sequence': 'A' * 100,
        'AlphaFoldDB': 'AF-P1',
        'PDB_id': [{'ID': '1ABC', 'method': 'X-ray', 'resolution': '2.0 A',
                    'chains': 'A=1-80'}],
    }

    rows = collect_structures_for_uniprot('P1', info)

    assert [row['structure_type'] for row in rows] == ['PDB']
    assert rows[0]['coverage'] == 80.0
    assert rows[0]['residue_range'] == '1-80'


def test_alphafold_is_added_when_the_experimental_structure_is_inadequate():
    info = {
        'Sequence': 'A' * 100,
        'PDB_id': [{'ID': '1ABC', 'method': 'X-ray', 'resolution': '4.0 A',
                    'chains': 'A=1-20'}],
    }

    rows = collect_structures_for_uniprot('P1', info)

    assert [row['structure_type'] for row in rows] == ['PDB', 'AlphaFold']
    assert rows[1]['structure_id'] == 'P1', 'the accession is the model identifier'


def test_coverage_is_computed_from_the_chain_range_and_the_sequence():
    info = {
        'Sequence': 'A' * 200,
        'PDB_id': [{'ID': '1ABC', 'method': 'X-ray', 'resolution': '2.0 A',
                    'chains': 'A=1-100'}],
    }

    rows = collect_structures_for_uniprot('P1', info)

    assert rows[0]['coverage'] == 50.0


def test_a_uniprot_entry_with_no_structures_still_offers_the_model():
    """
    With neither a PDB entry nor an AlphaFoldDB cross-reference, the accession
    itself is tried against AlphaFold DB.
    """
    rows = collect_structures_for_uniprot('P1', {'Sequence': 'A' * 100})

    assert [row['structure_type'] for row in rows] == ['AlphaFold']
    assert rows[0]['structure_id'] == 'P1'


# ------------------------------------------------- strain AlphaFold preference

from ftscripts.structures import create_summary_structure_table, _reference_pocket_folder


def annotation(accession, pdb_entries=()):
    return {'AlphaFoldDB': accession, 'Sequence': 'M' * 100,
            'PDB_id': [dict(entry) for entry in pdb_entries]}


def reference_of(summary):
    rows = summary[summary['is_reference'] == True]
    assert len(rows) == 1
    return rows.iloc[0]['structure_type'], rows.iloc[0]['uniprot_id']


def test_the_preferred_accession_wins_the_alphafold_fallback_only():
    structures = [
        {'structure_type': 'AlphaFold', 'method': 'AlphaFold', 'coverage': 100, 'uniprot_id': 'OTHER'},
        {'structure_type': 'AlphaFold', 'method': 'AlphaFold', 'coverage': 100, 'uniprot_id': 'STRAIN'},
    ]
    assert select_reference_structure(structures) == 0
    assert select_reference_structure(structures, preferred_uniprot='STRAIN') == 1
    with_pdb = [pdb('X-ray diffraction', 2.0, 100)] + structures
    assert select_reference_structure(with_pdb, preferred_uniprot='STRAIN') == 0


def test_strain_alphafold_replaces_another_strains_model_when_its_pdb_is_unusable():
    """The case of pilU: mapped to the PAO1 entry for a 4.5 Å structure."""
    annotations = {
        'PAO1': annotation('PAO1', [{'ID': '9N32', 'method': 'X-ray', 'resolution': '4.54 A', 'chains': 'A=1-100'}]),
        'STRAIN': annotation('STRAIN'),
    }
    summary = create_summary_structure_table(annotations, {'g1': ['PAO1']}, 'g1', strain_accession='STRAIN')

    assert reference_of(summary) == ('AlphaFold', 'STRAIN')
    assert set(summary['uniprot_id']) == {'PAO1', 'STRAIN'}


def test_a_usable_pdb_keeps_the_reference_and_adds_no_strain_rows():
    annotations = {
        'PAO1': annotation('PAO1', [{'ID': '1ABC', 'method': 'X-ray', 'resolution': '2.0 A', 'chains': 'A=1-100'}]),
        'STRAIN': annotation('STRAIN'),
    }
    summary = create_summary_structure_table(annotations, {'g1': ['PAO1']}, 'g1', strain_accession='STRAIN')

    assert reference_of(summary) == ('PDB', 'PAO1')
    assert set(summary['uniprot_id']) == {'PAO1'}


def test_without_a_strain_accession_the_mapped_model_is_kept():
    annotations = {'PAO1': annotation('PAO1')}
    summary = create_summary_structure_table(annotations, {'g1': 'PAO1'}, 'g1')

    assert reference_of(summary) == ('AlphaFold', 'PAO1')


# ------------------------------------------- pocket folder of the reference

def _locus_with_summary(tmp_path, reference_uniprot):
    locus = tmp_path / 'g1'
    (locus / reference_uniprot).mkdir(parents=True)
    (locus / reference_uniprot / f'AF_{reference_uniprot}.pdb').write_text('ATOM\n')
    (locus / 'g1_structure_summary.tsv').write_text(
        'uniprot_id\tstructure_type\tstructure_id\tmethod\tresolution\tchain\tresidue_range\tcoverage\tsequence_length\tis_reference\n'
        f'{reference_uniprot}\tAlphaFold\t{reference_uniprot}\tAlphaFold\t\tA\t1-100\t100.0\t100\tTrue\n')
    return locus


def test_the_reference_folder_is_chosen_over_a_stale_one(tmp_path):
    locus = _locus_with_summary(tmp_path, 'NEW')
    folders = ['AF_OLD_fpocket', 'AF_NEW_fpocket']

    assert _reference_pocket_folder(str(locus), folders, '_fpocket') == 'AF_NEW_fpocket'


def test_no_folder_is_chosen_when_none_matches_the_reference(tmp_path):
    locus = _locus_with_summary(tmp_path, 'NEW')

    assert _reference_pocket_folder(str(locus), ['AF_OLD_fpocket', 'AF_OLDER_fpocket'], '_fpocket') is None
    assert _reference_pocket_folder(str(locus), ['AF_OLD_fpocket'], '_fpocket') == 'AF_OLD_fpocket'


# ------------------------------------------------- the chain column's order

def test_the_chains_of_a_fragmented_protein_are_listed_in_a_fixed_order():
    """The chain ids are deduplicated and joined into the chain column of the
    summary table. They went through a set, whose iteration order follows the
    hash seed, so the same entry gave 'A;B;C' on one run and 'C;A;B' on the next.
    """
    info = {
        'Sequence': 'A' * 200,
        'PDB_id': [{'ID': '1ABC', 'method': 'X-ray', 'resolution': '2.0 A',
                    'chains': 'C=1-50, A=51-100, B=101-150'}],
    }

    rows = collect_structures_for_uniprot('P1', info)

    assert rows[0]['chain'] == 'A;B;C'
    assert rows[0]['coverage'] == 75.0, 'all three fragments count towards coverage'
    assert rows[0]['residue_range'] == '1-150', 'the span of the fragments, not of one chain'


def test_a_repeated_chain_id_is_listed_once():
    info = {
        'Sequence': 'A' * 200,
        'PDB_id': [{'ID': '1ABC', 'method': 'X-ray', 'resolution': '2.0 A',
                    'chains': 'B=1-50, A=51-100, B=101-150'}],
    }

    rows = collect_structures_for_uniprot('P1', info)

    assert rows[0]['chain'] == 'A;B'
