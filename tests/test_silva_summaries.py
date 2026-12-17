"""Per-locus summaries of the human-gut microbiome search.

Both read a reference panel shipped with the pipeline and answer, for every gene
of the reference genome, how many species it hits. The answers are counts and
'n/total' strings, so a wrong denominator or a lost zero-hit gene comes out as a
plausible number in a well-formed table.

The panels themselves are checked in tests/test_silva_reference_data.py. Here the
panels are the real ones and only the hits are synthetic, so the denominators the
summaries divide by are the ones a run would use.
"""

import json

import duckdb
import pandas as pd
import pytest

from ftscripts import offtargets


CATALOGUE_URL = ('https://ftp.ebi.ac.uk/pub/databases/metagenomics/mgnify_genomes/'
                 f'human-gut/{offtargets.SILVA_CATALOGUE_VERSION}')

GENES = ['SYN_0001', 'SYN_0002', 'SYN_0003']

# Two core species of one genus and one family. MGYG000000876 is the one Table S5
# leaves unnamed, so the summary has to fall back to its genome id.
DUNCANIAE, UNNAMED = 'MGYG000000022', 'MGYG000000876'
UNNAMED_FALLBACK = 'GUT_GENOME042029'
# The only core species of its family, so its family breakdown is out of one.
LONE_FAMILY = 'MGYG000000185'


@pytest.fixture
def connection():
    with duckdb.connect() as handle:
        yield handle


@pytest.fixture
def core_panel():
    return pd.read_csv(offtargets.SILVA_CORE_PANEL_PATH, sep='\t', keep_default_na=False)


def _core_setup(connection, core_panel, hits, covered=None, taxonomy=None, url=CATALOGUE_URL):
    """Register synthetic hits against the real core panel.

    hits: (gene, representative) pairs. covered: the representatives the search
    manifest reports having looked at, all of the panel's by default.
    """
    connection.register('hits', pd.DataFrame(hits, columns=['gene', 'representative_genome_id']))
    if taxonomy is None:
        taxonomy = core_panel[['representative_genome_id', 'genus', 'family']]
    connection.register('taxonomy', taxonomy)
    representatives = core_panel['representative_genome_id'] if covered is None else covered
    manifest = {'catalogue_url': url,
                'rows_by_representative': {name: 1 for name in representatives}}
    return manifest


def _summarize_core(connection, core_panel, tmp_path, hits, **kwargs):
    manifest = _core_setup(connection, core_panel, hits, **kwargs)
    return offtargets._summarize_silva_core(
        connection, 'hits', 'taxonomy', manifest, GENES, tmp_path / 'silva_core')


# --- the core summary -------------------------------------------------------

def test_one_row_per_gene_of_the_reference_genome(connection, core_panel, tmp_path):
    summary = _summarize_core(connection, core_panel, tmp_path, [('SYN_0001', DUNCANIAE)])
    assert list(summary['gene']) == GENES


def test_a_gene_with_no_hit_is_a_zero_not_a_missing_row(connection, core_panel, tmp_path):
    """Dropping it would shorten the table, and the merge downstream fills the gap
    with a blank, which is not the same claim as zero."""
    summary = _summarize_core(connection, core_panel, tmp_path,
                              [('SYN_0001', DUNCANIAE)]).set_index('gene')
    assert summary.loc['SYN_0002', 'silva_core_species_hit_count'] == 0
    assert summary.loc['SYN_0002', 'silva_core_species_hit_n_over_total'] == '0/31'
    assert summary.loc['SYN_0002', 'silva_core_species_hit_names'] == ''


def test_each_rank_is_counted_out_of_its_own_total(connection, core_panel, tmp_path):
    """Two species of one genus: two of the 31 species, but one of the 17 genera and
    one of the 4 families. Counting any of them out of 31 would read as weaker
    conservation than it is."""
    summary = _summarize_core(connection, core_panel, tmp_path,
                              [('SYN_0001', DUNCANIAE), ('SYN_0001', UNNAMED)]).set_index('gene')
    row = summary.loc['SYN_0001']
    assert row['silva_core_species_hit_n_over_total'] == '2/31'
    assert row['silva_core_genus_hit_n_over_total'] == '1/17'
    assert row['silva_core_family_hit_n_over_total'] == '1/4'


def test_a_species_the_paper_leaves_unnamed_is_reported_by_its_genome_id(
        connection, core_panel, tmp_path):
    summary = _summarize_core(connection, core_panel, tmp_path,
                              [('SYN_0001', UNNAMED)]).set_index('gene')
    assert summary.loc['SYN_0001', 'silva_core_species_hit_names'] == UNNAMED_FALLBACK


def test_the_names_of_several_hits_are_listed_in_a_fixed_order(connection, core_panel, tmp_path):
    summary = _summarize_core(connection, core_panel, tmp_path,
                              [('SYN_0001', UNNAMED), ('SYN_0001', DUNCANIAE)]).set_index('gene')
    assert summary.loc['SYN_0001', 'silva_core_species_hit_names'] == (
        f'Faecalibacterium duncaniae;{UNNAMED_FALLBACK}')


def test_the_same_species_hit_twice_is_counted_once(connection, core_panel, tmp_path):
    summary = _summarize_core(connection, core_panel, tmp_path,
                              [('SYN_0001', DUNCANIAE)] * 3).set_index('gene')
    assert summary.loc['SYN_0001', 'silva_core_species_hit_count'] == 1


def test_a_hit_outside_the_core_panel_is_not_counted(connection, core_panel, tmp_path):
    """The search covers the whole catalogue. Only the 31 core species belong here."""
    summary = _summarize_core(connection, core_panel, tmp_path,
                              [('SYN_0001', 'MGYG000000001')]).set_index('gene')
    assert summary.loc['SYN_0001', 'silva_core_species_hit_count'] == 0


# --- the breakdown by taxon -------------------------------------------------

def test_the_breakdown_counts_species_within_each_taxon(connection, core_panel, tmp_path):
    _summarize_core(connection, core_panel, tmp_path,
                    [('SYN_0001', DUNCANIAE), ('SYN_0001', UNNAMED), ('SYN_0002', LONE_FAMILY)])
    by_family = pd.read_csv(tmp_path / 'silva_core' / 'core_species_by_family.tsv',
                            sep='\t', keep_default_na=False).set_index(['gene', 'family'])
    # Ruminococcaceae holds 9 of the 31 core species, and this gene hits 2.
    assert by_family.loc[('SYN_0001', 'Ruminococcaceae'), 'core_species_hit_n_over_total'] == '2/9'
    # Butyricicoccaceae holds exactly one.
    assert by_family.loc[('SYN_0002', 'Butyricicoccaceae'), 'core_species_hit_n_over_total'] == '1/1'


def test_every_gene_appears_against_every_taxon_even_with_no_hit(connection, core_panel, tmp_path):
    """The breakdown is a full grid, so a gene with no hit in a family is a zero
    there rather than an absent pair."""
    _summarize_core(connection, core_panel, tmp_path, [('SYN_0001', DUNCANIAE)])
    by_family = pd.read_csv(tmp_path / 'silva_core' / 'core_species_by_family.tsv',
                            sep='\t', keep_default_na=False)
    assert len(by_family) == len(GENES) * 4
    absent = by_family.set_index(['gene', 'family']).loc[('SYN_0003', 'Lachnospiraceae')]
    assert absent['core_species_hit_count'] == 0
    assert absent['core_species_hit_names'] == ''
    assert absent['core_species_hit_n_over_total'] == '0/20'


def test_the_panel_used_is_written_beside_the_summary(connection, core_panel, tmp_path):
    _summarize_core(connection, core_panel, tmp_path, [('SYN_0001', DUNCANIAE)])
    written = pd.read_csv(tmp_path / 'silva_core' / 'panel_mapping.tsv', sep='\t',
                          keep_default_na=False)
    assert len(written) == 31


# --- the guards in front of the core summary --------------------------------

def test_a_search_against_another_catalogue_version_is_refused(connection, core_panel, tmp_path):
    with pytest.raises(ValueError, match='requires MGnify human-gut'):
        _summarize_core(connection, core_panel, tmp_path, [], url=CATALOGUE_URL.replace('2.0.2', '2.0.1'))


def test_a_search_that_did_not_cover_every_core_species_is_refused(connection, core_panel, tmp_path):
    """A gene would come out with no hit against a species nobody searched, which
    reads exactly like a species it does not hit."""
    partial = core_panel['representative_genome_id'].iloc[:30]
    with pytest.raises(ValueError, match='does not cover all 31'):
        _summarize_core(connection, core_panel, tmp_path, [], covered=partial)


def test_a_taxonomy_that_disagrees_with_the_panel_is_refused(connection, core_panel, tmp_path):
    """The genus and family denominators are counted off the panel, so the panel has
    to be the taxonomy the search actually ran against."""
    taxonomy = core_panel[['representative_genome_id', 'genus', 'family']].copy()
    taxonomy.loc[taxonomy.index[0], 'genus'] = 'Blautia'
    with pytest.raises(ValueError, match='does not match the prepared MGnify taxonomy'):
        _summarize_core(connection, core_panel, tmp_path, [], taxonomy=taxonomy)


def test_a_taxonomy_missing_a_core_species_is_refused(connection, core_panel, tmp_path):
    taxonomy = core_panel[['representative_genome_id', 'genus', 'family']].iloc[1:]
    with pytest.raises(ValueError, match='does not match the prepared MGnify taxonomy'):
        _summarize_core(connection, core_panel, tmp_path, [], taxonomy=taxonomy)


# --- the prevalence summary -------------------------------------------------

# Real-panel representatives, by where they fall against the five cutoffs.
VERY_PREVALENT = 'MGYG000000022'   # 85.2%, inside every cutoff
MODERATE = 'MGYG000000013'         # 31.1%, inside the 30 cutoff only
RARE = 'MGYG000000001'             # 3.1%, inside none
UNMEASURED = 'MGYG000000006'       # blank in Table S5

# The denominators of the five reported cutoffs, checked against the panel's own
# metadata in tests/test_silva_reference_data.py.
DENOMINATORS = {30: 226, 40: 158, 50: 99, 60: 50, 70: 31}


@pytest.fixture
def prevalence_panel():
    return pd.read_csv(offtargets.SILVA_PREVALENCE_PANEL_PATH, sep='\t')


def _summarize_prevalence(connection, prevalence_panel, tmp_path, hits, url=CATALOGUE_URL,
                          taxonomy=None, covered=None):
    connection.register('hits', pd.DataFrame(hits, columns=['gene', 'representative_genome_id']))
    if taxonomy is None:
        taxonomy = prevalence_panel[['representative_genome_id']]
    connection.register('taxonomy', taxonomy)
    if covered is None:
        covered = prevalence_panel.loc[
            prevalence_panel['prevalence_global_mean_percent'].ge(30), 'representative_genome_id']
    manifest = {'catalogue_url': url,
                'rows_by_representative': {name: 1 for name in covered}}
    return offtargets._summarize_silva_prevalence(
        connection, 'hits', 'taxonomy', manifest, GENES, tmp_path / 'silva_prevalence')


def test_the_prevalence_summary_has_one_row_per_gene(connection, prevalence_panel, tmp_path):
    summary = _summarize_prevalence(connection, prevalence_panel, tmp_path,
                                    [('SYN_0001', VERY_PREVALENT)])
    assert list(summary['gene']) == GENES


def test_a_widespread_species_counts_in_every_cutoff(connection, prevalence_panel, tmp_path):
    """The subsets are nested, so a species at 85 percent is inside all five."""
    summary = _summarize_prevalence(connection, prevalence_panel, tmp_path,
                                    [('SYN_0001', VERY_PREVALENT)]).set_index('gene')
    for cutoff in DENOMINATORS:
        assert summary.loc['SYN_0001', f'human_gut_prevalence_ge_{cutoff}_n'] == 1


def test_each_cutoff_is_normalized_by_the_species_it_evaluated(connection, prevalence_panel, tmp_path):
    """Dividing by the panel instead of by the subset would make every one of these
    about twenty times smaller."""
    summary = _summarize_prevalence(connection, prevalence_panel, tmp_path,
                                    [('SYN_0001', VERY_PREVALENT)]).set_index('gene')
    for cutoff, total in DENOMINATORS.items():
        assert summary.loc['SYN_0001', f'human_gut_prevalence_ge_{cutoff}_n_norm'] == 1 / total


def test_a_moderately_prevalent_species_counts_only_where_it_belongs(
        connection, prevalence_panel, tmp_path):
    summary = _summarize_prevalence(connection, prevalence_panel, tmp_path,
                                    [('SYN_0001', MODERATE)]).set_index('gene')
    assert summary.loc['SYN_0001', 'human_gut_prevalence_ge_30_n'] == 1
    for cutoff in (40, 50, 60, 70):
        assert summary.loc['SYN_0001', f'human_gut_prevalence_ge_{cutoff}_n'] == 0


@pytest.mark.parametrize('representative', [RARE, UNMEASURED])
def test_a_species_outside_every_subset_is_not_counted(connection, prevalence_panel, tmp_path,
                                                       representative):
    """A species below the lowest cutoff, and one Table S5 never measured. Neither
    belongs in any numerator."""
    summary = _summarize_prevalence(connection, prevalence_panel, tmp_path,
                                    [('SYN_0001', representative)]).set_index('gene')
    assert summary.loc['SYN_0001', 'human_gut_prevalence_ge_30_n'] == 0


def test_a_gene_with_no_hit_is_zero_at_every_cutoff(connection, prevalence_panel, tmp_path):
    summary = _summarize_prevalence(connection, prevalence_panel, tmp_path,
                                    [('SYN_0001', VERY_PREVALENT)]).set_index('gene')
    for cutoff in DENOMINATORS:
        assert summary.loc['SYN_0003', f'human_gut_prevalence_ge_{cutoff}_n'] == 0
        assert summary.loc['SYN_0003', f'human_gut_prevalence_ge_{cutoff}_n_norm'] == 0


def test_the_run_records_the_denominators_it_divided_by(connection, prevalence_panel, tmp_path):
    """Written next to the table, so a figure can be traced back to the subset sizes
    it was normalized against."""
    _summarize_prevalence(connection, prevalence_panel, tmp_path, [('SYN_0001', VERY_PREVALENT)])
    recorded = json.loads((tmp_path / 'silva_prevalence' / 'run_metadata.json').read_text())
    assert recorded['denominators'] == {str(cutoff): total
                                        for cutoff, total in DENOMINATORS.items()}
    assert recorded['with_prevalence'] == 3027
    assert recorded['without_prevalence'] == 1717
    assert 'never interpreted as zero' in recorded['missing_prevalence_policy']


# --- cutoff arithmetic, on a panel small enough to reason about -------------

def _synthetic_panel(tmp_path, monkeypatch, rows):
    """rows: (representative, prevalence or None). Replaces the shipped panel so the
    boundaries can be placed exactly on a cutoff, which the real one never is."""
    panel = pd.DataFrame([
        {'representative_genome_id': name, 'catalogue_version': offtargets.SILVA_CATALOGUE_VERSION,
         'prevalence_global_mean_percent': value,
         'prevalence_status': 'available' if value is not None else 'absent'}
        for name, value in rows])
    path = tmp_path / 'panel.tsv'
    panel.to_csv(path, sep='\t', index=False)
    monkeypatch.setattr(offtargets, 'SILVA_PREVALENCE_PANEL_PATH', path)
    return panel


def test_a_species_exactly_on_a_cutoff_is_inside_it(connection, tmp_path, monkeypatch):
    """The rule is 'global mean >= cutoff'. A strict comparison would drop this
    species from the subset and shrink the denominator with it."""
    panel = _synthetic_panel(tmp_path, monkeypatch, [('R1', 50.0), ('R2', 49.9), ('R3', 70.0)])
    summary = _summarize_prevalence(connection, panel, tmp_path,
                                    [('SYN_0001', 'R1')]).set_index('gene')
    assert summary.loc['SYN_0001', 'human_gut_prevalence_ge_50_n'] == 1
    # R1 and R3 pass 50, so the subset is two species and this gene hits one.
    assert summary.loc['SYN_0001', 'human_gut_prevalence_ge_50_n_norm'] == 0.5


def test_an_unmeasured_species_never_enters_a_denominator(connection, tmp_path, monkeypatch):
    """Four species in the panel, two of them unmeasured. The 30 percent subset is
    the two that were measured, not four."""
    panel = _synthetic_panel(tmp_path, monkeypatch,
                             [('R1', 80.0), ('R2', 35.0), ('R3', None), ('R4', None)])
    summary = _summarize_prevalence(connection, panel, tmp_path,
                                    [('SYN_0001', 'R1')]).set_index('gene')
    assert summary.loc['SYN_0001', 'human_gut_prevalence_ge_30_n_norm'] == 0.5


def test_a_cutoff_no_species_reaches_gives_no_number_rather_than_a_zero(
        connection, tmp_path, monkeypatch):
    """Nothing was evaluated at that cutoff, so the normalized value is undefined.
    A zero there would read as 'hits nothing widespread'."""
    panel = _synthetic_panel(tmp_path, monkeypatch, [('R1', 35.0)])
    summary = _summarize_prevalence(connection, panel, tmp_path,
                                    [('SYN_0001', 'R1')]).set_index('gene')
    assert summary.loc['SYN_0001', 'human_gut_prevalence_ge_70_n'] == 0
    assert pd.isna(summary.loc['SYN_0001', 'human_gut_prevalence_ge_70_n_norm'])


# --- the guards in front of the prevalence summary --------------------------

def test_a_prevalence_search_against_another_catalogue_version_is_refused(
        connection, prevalence_panel, tmp_path):
    with pytest.raises(ValueError, match='requires MGnify human-gut'):
        _summarize_prevalence(connection, prevalence_panel, tmp_path, [],
                              url=CATALOGUE_URL.replace('2.0.2', '2.0.1'))


def test_a_duplicated_representative_in_the_panel_is_refused(connection, tmp_path, monkeypatch):
    panel = _synthetic_panel(tmp_path, monkeypatch, [('R1', 80.0), ('R1', 35.0)])
    with pytest.raises(ValueError, match='Duplicate representatives'):
        _summarize_prevalence(connection, panel, tmp_path, [])


def test_a_prevalence_marked_available_but_missing_is_refused(connection, tmp_path, monkeypatch):
    panel = _synthetic_panel(tmp_path, monkeypatch, [('R1', 80.0), ('R2', None)])
    panel.loc[1, 'prevalence_status'] = 'available'
    panel.to_csv(tmp_path / 'panel.tsv', sep='\t', index=False)
    with pytest.raises(ValueError, match='Inconsistent missing prevalence'):
        _summarize_prevalence(connection, panel, tmp_path, [])


def test_a_prevalence_outside_zero_to_a_hundred_is_refused(connection, tmp_path, monkeypatch):
    panel = _synthetic_panel(tmp_path, monkeypatch, [('R1', 180.0)])
    with pytest.raises(ValueError, match='between 0 and 100'):
        _summarize_prevalence(connection, panel, tmp_path, [])


def test_a_catalogue_that_is_not_the_panel_is_refused(connection, prevalence_panel, tmp_path):
    taxonomy = prevalence_panel[['representative_genome_id']].iloc[1:]
    with pytest.raises(ValueError, match='does not match the prepared catalogue'):
        _summarize_prevalence(connection, prevalence_panel, tmp_path, [], taxonomy=taxonomy)


def test_a_search_that_did_not_cover_the_subsets_is_refused(connection, prevalence_panel, tmp_path):
    covered = prevalence_panel.loc[
        prevalence_panel['prevalence_global_mean_percent'].ge(60), 'representative_genome_id']
    with pytest.raises(ValueError, match='does not cover the prevalence subsets'):
        _summarize_prevalence(connection, prevalence_panel, tmp_path, [], covered=covered)
