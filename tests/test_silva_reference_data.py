"""The reference panels behind the human-gut microbiome columns.

These two TSVs are not a database snapshot that gets refreshed. They are Table S5
of Silva et al. (10.1016/j.chom.2026.01.013), mapped onto MGnify human-gut
v2.0.2 representatives, and the 31 core species are the ones the paper itself
marks as core. The counts are therefore fixed, and the companion JSON already
records them, down to the checksum of the TSV it describes.

Nothing in the pipeline reads that JSON, so the numbers were declared and never
checked against the file. These tests close that: if the TSV is edited without
regenerating the JSON, or the other way round, the suite says so.
"""

import hashlib
import json

import pandas as pd
import pytest

from ftscripts import offtargets


CORE_PATH = offtargets.SILVA_CORE_PANEL_PATH
PREVALENCE_PATH = offtargets.SILVA_PREVALENCE_PANEL_PATH
PREVALENCE_METADATA_PATH = PREVALENCE_PATH.with_name(
    PREVALENCE_PATH.name.replace('.tsv', '.metadata.json'))

# What the paper's core panel is, in this catalogue.
CORE_SPECIES, CORE_GENERA, CORE_FAMILIES = 31, 17, 4


@pytest.fixture(scope='module')
def core():
    # keep_default_na=False, as the summary reads it: one species has no name in
    # Table S5 and an empty cell there is a missing name, not a NaN.
    return pd.read_csv(CORE_PATH, sep='\t', keep_default_na=False)


@pytest.fixture(scope='module')
def prevalence():
    return pd.read_csv(PREVALENCE_PATH, sep='\t')


@pytest.fixture(scope='module')
def declared():
    return json.loads(PREVALENCE_METADATA_PATH.read_text())


# --- the prevalence panel against its own metadata --------------------------

def test_the_prevalence_panel_is_the_file_its_metadata_describes(declared):
    """The JSON carries the checksum of the TSV. Either both were regenerated or
    neither was."""
    digest = hashlib.sha256(PREVALENCE_PATH.read_bytes()).hexdigest()
    assert digest == declared['tsv_sha256']


def test_the_prevalence_panel_has_the_rows_its_metadata_declares(prevalence, declared):
    assert len(prevalence) == declared['representatives']
    available = prevalence['prevalence_global_mean_percent'].notna()
    assert int(available.sum()) == declared['with_prevalence']
    assert int((~available).sum()) == declared['without_prevalence']


def test_every_declared_cutoff_count_is_what_the_panel_holds(prevalence, declared):
    """These are the denominators of the normalized columns. A cutoff read as a
    strict inequality, or a regenerated panel, moves all of them at once."""
    counted = {cutoff: int(prevalence['prevalence_global_mean_percent'].ge(int(cutoff)).sum())
               for cutoff in declared['global_threshold_counts']}
    assert counted == {cutoff: count for cutoff, count
                       in declared['global_threshold_counts'].items()}


def test_the_cutoffs_the_pipeline_reports_are_declared_ones(declared):
    """The summary reports five of the ten cutoffs the panel was built for, so the
    denominators it divides by have to be documented ones."""
    assert set(str(cutoff) for cutoff in offtargets.SILVA_PREVALENCE_CUTOFFS) <= set(
        declared['global_threshold_counts'])


def test_a_representative_appears_once_in_the_prevalence_panel(prevalence):
    assert not prevalence['representative_genome_id'].duplicated().any()


def test_a_missing_prevalence_is_blank_and_never_zero(prevalence, declared):
    """Blank in Table S5 means the species was not measured. Read as zero it would
    pass no cutoff but still swell every denominator."""
    available = prevalence['prevalence_global_mean_percent'].notna()
    assert prevalence['prevalence_status'].eq('available').equals(available)
    assert not prevalence.loc[~available, 'prevalence_global_mean_percent'].eq(0).any()
    assert 'not' in declared['threshold_rule'], 'the rule has to say so in words too'


def test_prevalence_is_a_percentage(prevalence):
    available = prevalence['prevalence_global_mean_percent'].notna()
    assert prevalence.loc[available, 'prevalence_global_mean_percent'].between(0, 100).all()


# --- the core panel ---------------------------------------------------------

def test_the_core_panel_is_the_thirty_one_species_the_paper_marks_core(core):
    assert len(core) == CORE_SPECIES
    assert core['representative_genome_id'].nunique() == CORE_SPECIES
    assert core['silva_genome_id'].nunique() == CORE_SPECIES


def test_the_core_panel_spans_seventeen_genera_and_four_families(core):
    """The denominators of the genus and family columns. They are counted off this
    file at run time, so this is where they are written down."""
    assert core['genus'].nunique() == CORE_GENERA
    assert core['family'].nunique() == CORE_FAMILIES
    assert not core['genus'].eq('').any()
    assert not core['family'].eq('').any()


def test_the_species_per_family_are_the_denominators_of_the_family_breakdown(core):
    assert core.groupby('family')['representative_genome_id'].size().to_dict() == {
        'Butyricicoccaceae': 1, 'Lachnospiraceae': 20,
        'Oscillospiraceae': 1, 'Ruminococcaceae': 9}


def test_the_core_panel_is_the_seventy_percent_subset_of_the_prevalence_panel(core, prevalence):
    """Stated in ftscripts/data/README.md, and the only thing tying the two files
    to each other. It is also why the 70 percent cutoff reports 31 of 31."""
    at_least_seventy = set(prevalence.loc[
        prevalence['prevalence_global_mean_percent'].ge(70), 'representative_genome_id'])
    assert at_least_seventy == set(core['representative_genome_id'])


def test_one_core_species_has_no_name_in_the_paper(core):
    """The summary falls back to the genome id for it. If Table S5 were ever read
    with the default NaN handling this cell would become the string 'nan'."""
    assert core['silva_species'].eq('').sum() == 1


def test_both_panels_are_the_catalogue_version_the_code_pins(core, prevalence, declared):
    assert set(core['catalogue_version']) == {offtargets.SILVA_CATALOGUE_VERSION}
    assert set(prevalence['catalogue_version']) == {offtargets.SILVA_CATALOGUE_VERSION}
    assert declared['catalogue_version'] == offtargets.SILVA_CATALOGUE_VERSION
