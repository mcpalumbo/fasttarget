"""
Building the human PDB index, and the file name the pipeline looks for it under.

The index names one representative structure per human protein, and the Foldseek
human off-target screen compares against exactly those. A protein given the wrong
representative is screened against the wrong structure, with nothing in the output
to say so, so the selection and the naming are both worth pinning.

Two sides have to agree on the name. The builder writes the index with the UniProt
release in it, and databases.find_latest_human_pdb_index finds it again by globbing
human_pdb_index_all_*.csv. Nothing makes them agree except this test.
"""
import os

import pandas as pd
import pytest

import databases
from ftscripts import build_human_pdb_index as builder


def _pdb(coverage, resolution=2.0, method='X-ray diffraction'):
    return {'structure_type': 'PDB', 'method': method,
            'resolution': resolution, 'coverage': coverage}


def _rows(*specs):
    """A frame of candidate structures, one row per (uniprot_id, structure)."""
    return pd.DataFrame([{'uniprot_id': uniprot, **structure}
                         for uniprot, structure in specs])


# ---- the file name the two sides must agree on ----

def test_the_builder_writes_a_name_the_pipeline_finds(tmp_path):
    """The whole point of the release suffix: it has to survive the consumer's glob."""
    written = builder.normalize_release_filename(
        os.path.join(tmp_path, 'human_pdb_index_all.csv'),
        builder.sanitize_release_tag('2026_01'))
    open(written, 'w').write('uniprot_id\n')
    assert databases.find_latest_human_pdb_index(str(tmp_path)) == written


def test_a_release_tag_with_a_space_still_produces_a_name_the_pipeline_finds(tmp_path):
    """UniProt reports releases as '2026_01', but a header with a space must not
    produce a name the glob misses or a path with a separator in it."""
    written = builder.normalize_release_filename(
        os.path.join(tmp_path, 'human_pdb_index_all.csv'),
        builder.sanitize_release_tag('2026 01/beta'))
    open(written, 'w').write('uniprot_id\n')
    assert os.path.basename(written) == 'human_pdb_index_all_2026_01-beta.csv'
    assert databases.find_latest_human_pdb_index(str(tmp_path)) == written


@pytest.mark.parametrize('name', ['human_pdb_index_all_2026_01.csv',
                                  'human_index_2026_01.csv'])
def test_renaming_an_already_tagged_index_leaves_it_alone(tmp_path, name):
    """
    Resuming a build must not append the release a second time. Both shapes are
    reachable, since --out-all-csv takes any path: the default name is re-tagged
    through its '_all_' marker, and a name without that marker only survives
    because an already tagged name is returned untouched.
    """
    tagged = os.path.join(tmp_path, name)
    assert builder.normalize_release_filename(tagged, '2026_01') == tagged


def test_an_absent_release_is_not_turned_into_a_tag():
    """With no release header there is no tag, so the caller keeps the plain name."""
    assert builder.sanitize_release_tag(None) is None
    assert builder.sanitize_release_tag('') is None


def test_an_index_with_no_release_in_its_name_is_not_found(tmp_path):
    """The glob requires the suffix, so an untagged file is invisible to the run.
    Finding nothing has to be an error rather than an empty index."""
    open(os.path.join(tmp_path, 'human_pdb_index_all.csv'), 'w').write('uniprot_id\n')
    with pytest.raises(FileNotFoundError):
        databases.find_latest_human_pdb_index(str(tmp_path))


# ---- choosing the representative structure of each protein ----

def test_each_protein_gets_exactly_one_representative(tmp_path):
    """Two representatives for one protein would screen it twice, and none would
    drop it from the screen entirely."""
    df = _rows(('P1', _pdb(90)), ('P1', _pdb(50)), ('P2', _pdb(80)), ('P2', _pdb(70)))
    result = builder.select_reference_rows(df, resolution_cutoff=3.5, coverage_cutoff=40.0)
    assert result.groupby('uniprot_id')['is_reference'].sum().to_dict() == {'P1': 1, 'P2': 1}


def test_the_representative_is_chosen_within_its_own_protein(tmp_path):
    """Grouping by protein, not one winner for the whole table."""
    df = _rows(('P1', _pdb(90)), ('P2', _pdb(55)))
    result = builder.select_reference_rows(df, resolution_cutoff=3.5, coverage_cutoff=40.0)
    chosen = result[result['is_reference']]
    assert sorted(chosen['uniprot_id']) == ['P1', 'P2']


def test_a_protein_whose_structures_all_fall_short_gets_none(tmp_path):
    """
    No representative is the right answer here, not the best of a bad set: the protein
    stays out of the human comparison rather than being screened against a structure
    covering a tenth of it, which would read as a genuine absence of similarity.
    """
    df = _rows(('P1', _pdb(10)), ('P1', _pdb(20)))
    result = builder.select_reference_rows(df, resolution_cutoff=3.5, coverage_cutoff=40.0)
    assert result['is_reference'].sum() == 0


def test_a_predicted_model_stands_in_when_no_experimental_structure_qualifies(tmp_path):
    """The documented fallback, and what keeps most of the proteome in the screen:
    few human proteins have a PDB entry, nearly all have an AlphaFold model."""
    df = _rows(('P1', _pdb(10)),
               ('P1', {'structure_type': 'AlphaFold', 'method': 'AlphaFold', 'coverage': 95}))
    result = builder.select_reference_rows(df, resolution_cutoff=3.5, coverage_cutoff=40.0)
    chosen = result[result['is_reference']]
    assert len(chosen) == 1
    assert chosen.iloc[0]['structure_type'] == 'AlphaFold'


# ---- resuming a partial build ----

def test_no_existing_index_reports_nothing_processed(tmp_path):
    frame, processed = builder.load_existing_index(
        os.path.join(tmp_path, 'missing.csv'), 'UP000005640')
    assert frame is None and processed == set()


def test_an_existing_index_reports_which_proteins_are_done(tmp_path):
    path = os.path.join(tmp_path, 'human_pdb_index_all_2026_01.csv')
    pd.DataFrame({'uniprot_id': ['P1', 'P2']}).to_csv(path, index=False)
    frame, processed = builder.load_existing_index(path, 'UP000005640')
    assert processed == {'P1', 'P2'}
    # The proteome is recorded even for an index written before the column existed,
    # so a resumed build does not mix two proteomes in one file without saying so.
    assert list(frame['proteome_id']) == ['UP000005640', 'UP000005640']
