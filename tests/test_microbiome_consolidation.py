"""Microbiome off-targets: from per-genome DIAMOND hits to per-rank counts.

A run searches every representative genome of an MGnify catalogue, one TSV per
genome, then consolidates them into one sorted Parquet with a manifest, deletes
the TSVs, and counts for each gene how many taxa it hits at every rank. Every
step guards the next: the TSVs are only deleted once the Parquet is proven to
hold them, and the counts are only divided by denominators the catalogue's own
manifest agrees with.

The catalogue here has three species, so every count can be checked by hand:

    G1  Bacillota  / Ruminococcaceae / Faecalibacterium / sp1
    G2  Bacillota  / Ruminococcaceae / Faecalibacterium / sp2
    G3  Bacteroidota / Bacteroidaceae / (genus unclassified)

which gives 1 domain, 2 phyla, 2 families, 1 classified genus and 3 species.
"""

import json
import os

import pandas as pd
import pyarrow as pa
import pyarrow.parquet as pq
import pytest

import databases
from ftscripts import microbiome_catalogues, offtargets, programs

CATALOGUE = 'test-gut'
PREFIX = 'test_gut'
IDENTITY, COVERAGE = 30, 70
REPRESENTATIVES = ['G1', 'G2', 'G3']

TAXONOMY = pd.DataFrame([
    ['G1', 'Bacteria', 'Bacillota', 'Clostridia', 'Oscillospirales',
     'Ruminococcaceae', 'Faecalibacterium', 'Faecalibacterium sp1'],
    ['G2', 'Bacteria', 'Bacillota', 'Clostridia', 'Oscillospirales',
     'Ruminococcaceae', 'Faecalibacterium', 'Faecalibacterium sp2'],
    ['G3', 'Bacteria', 'Bacteroidota', 'Bacteroidia', 'Bacteroidales',
     'Bacteroidaceae', 'unclassified', 'unclassified'],
], columns=['representative_genome_id', *offtargets.MICROBIOME_TAXONOMY_RANKS])

# SYN_0001 hits every species; SYN_0002 only the one with no classified genus.
HITS = {
    'G1': [('SYN_0001', 'G1_p1', 80.0, 95.0)],
    'G2': [('SYN_0001', 'G2_p7', 60.0, 90.0)],
    'G3': [('SYN_0001', 'G3_p2', 45.0, 75.0), ('SYN_0002', 'G3_p9', 50.0, 99.0)],
}


def _diamond_row(gene, subject, pident, qcovhsp):
    # qseqid sseqid pident length mismatch gapopen qstart qend sstart send evalue bitscore qcovhsp
    return [gene, subject, pident, 60, 0, 0, 1, 60, 1, 60, 1e-20, 120.0, qcovhsp]


@pytest.fixture
def catalogue(monkeypatch, tmp_path):
    """A three-species catalogue, indexed, with its taxonomy and manifest."""
    monkeypatch.setitem(microbiome_catalogues.MGNIFY_CATALOGUES, CATALOGUE, {
        'number_of_species': len(REPRESENTATIVES),
        'ftp_site': 'https://example.invalid/test-gut/v1.0',
    })
    monkeypatch.setattr(programs, 'diamond_version', lambda *a, **k: 'diamond 2.1.test')

    databases_path = tmp_path / 'db'
    species_path = databases_path / 'microbiomes' / CATALOGUE / 'species_catalogue'
    for genome in REPRESENTATIVES:
        (species_path / genome).mkdir(parents=True)
        (species_path / genome / f'{genome}_DB.dmnd').write_bytes(b'dmnd')
    TAXONOMY.to_parquet(species_path / 'representative_taxonomy.parquet', index=False)
    _write_taxonomy_manifest(species_path, TAXONOMY)
    return str(databases_path), species_path


def _write_taxonomy_manifest(species_path, taxonomy):
    group_ids = databases.microbiome_taxonomy_group_ids(taxonomy)
    manifest = {
        'taxonomy_denominators': {rank: len(ids) for rank, ids in group_ids.items()},
        'taxonomy_group_ids': group_ids,
    }
    (species_path / 'taxonomy_manifest.json').write_text(json.dumps(manifest))


def _results_dir(output_path, organism_name):
    return os.path.join(output_path, organism_name, 'offtarget', 'microbiomes',
                        CATALOGUE, 'species_blast_results')


def _write_searches(output_path, organism_name, hits=HITS, raw=None):
    """One DIAMOND TSV per representative; raw maps a genome to literal file text."""
    results = _results_dir(output_path, organism_name)
    os.makedirs(results, exist_ok=True)
    suffix = offtargets.microbiome_result_suffix(IDENTITY, COVERAGE)
    raw = raw or {}
    for genome in REPRESENTATIVES:
        path = os.path.join(results, f'{genome}{suffix}')
        with open(path, 'w') as handle:
            if genome in raw:
                handle.write(raw[genome])
                continue
            for row in hits.get(genome, []):
                handle.write('\t'.join(str(v) for v in _diamond_row(*row)) + '\n')
    return results


def _consolidate(databases_path, output_path, organism_name, **kwargs):
    return offtargets.consolidate_microbiome_hits(
        databases_path, output_path, organism_name, CATALOGUE, IDENTITY, COVERAGE, **kwargs)


def _manifest(output_path, organism_name):
    path = os.path.join(_results_dir(output_path, organism_name),
                        f'{CATALOGUE}_offtarget_manifest.json')
    with open(path) as handle:
        return json.load(handle)


@pytest.fixture
def consolidated(organism, catalogue):
    output_path, organism_name = organism
    databases_path, _ = catalogue
    _write_searches(output_path, organism_name)
    parquet = _consolidate(databases_path, output_path, organism_name)
    return output_path, organism_name, databases_path, parquet


# ------------------------------------------------------------ consolidation

def test_the_hits_of_every_genome_end_up_sorted_in_one_parquet(consolidated):
    _, _, _, parquet = consolidated

    table = pq.read_table(parquet)

    assert [(f.name, f.type) for f in table.schema] == [(f.name, f.type) for f in offtargets.MICROBIOME_HIT_SCHEMA]
    keys = list(zip(table.column('gene').to_pylist(),
                    table.column('representative_genome_id').to_pylist()))
    assert keys == [('SYN_0001', 'G1'), ('SYN_0001', 'G2'), ('SYN_0001', 'G3'),
                    ('SYN_0002', 'G3')]
    row = table.slice(3, 1).to_pylist()[0]
    assert row['subject_protein_id'] == 'G3_p9'
    assert (row['pident'], row['qcovhsp'], row['bitscore']) == (50.0, 99.0, 120.0)


def test_the_manifest_records_what_was_consolidated(consolidated):
    output_path, organism_name, _, _ = consolidated

    manifest = _manifest(output_path, organism_name)

    assert manifest['catalogue'] == CATALOGUE
    assert manifest['hit_rows'] == 4
    assert manifest['rows_by_representative'] == {'G1': 1, 'G2': 1, 'G3': 2}
    assert manifest['genes_with_hits'] == 2
    assert manifest['representatives_with_hits'] == 3
    assert manifest['empty_result_files'] == 0
    assert manifest['identity_filter'] == IDENTITY
    assert manifest['coverage_filter'] == COVERAGE
    assert manifest['diamond_version'] == 'diamond 2.1.test'
    assert manifest['raw_tsv_cleanup'] == 'completed'


def test_the_source_tsvs_are_deleted_once_the_parquet_holds_them(consolidated):
    output_path, organism_name, _, parquet = consolidated

    left = sorted(os.listdir(_results_dir(output_path, organism_name)))

    assert left == sorted([os.path.basename(parquet), f'{CATALOGUE}_offtarget_manifest.json'])


def test_the_source_tsvs_are_kept_when_deletion_is_disabled(organism, catalogue):
    output_path, organism_name = organism
    databases_path, _ = catalogue
    results = _write_searches(output_path, organism_name)

    _consolidate(databases_path, output_path, organism_name, delete_source_tsvs=False)

    suffix = offtargets.microbiome_result_suffix(IDENTITY, COVERAGE)
    assert all(os.path.isfile(os.path.join(results, f'{g}{suffix}')) for g in REPRESENTATIVES)
    assert _manifest(output_path, organism_name)['raw_tsv_cleanup'] == 'disabled'


def test_a_genome_without_hits_is_an_empty_file_not_a_missing_one(organism, catalogue):
    output_path, organism_name = organism
    databases_path, _ = catalogue
    _write_searches(output_path, organism_name, hits={'G1': HITS['G1']})

    _consolidate(databases_path, output_path, organism_name)

    manifest = _manifest(output_path, organism_name)
    assert manifest['empty_result_files'] == 2
    assert manifest['rows_by_representative'] == {'G1': 1, 'G2': 0, 'G3': 0}


def test_a_compatible_consolidation_is_reused_without_the_tsvs(consolidated):
    output_path, organism_name, databases_path, parquet = consolidated
    created = _manifest(output_path, organism_name)['created_at_utc']

    again = _consolidate(databases_path, output_path, organism_name)

    assert again == parquet
    assert _manifest(output_path, organism_name)['created_at_utc'] == created


def test_a_missing_genome_result_stops_the_consolidation(organism, catalogue):
    output_path, organism_name = organism
    databases_path, _ = catalogue
    results = _write_searches(output_path, organism_name)
    suffix = offtargets.microbiome_result_suffix(IDENTITY, COVERAGE)
    os.remove(os.path.join(results, f'G2{suffix}'))

    with pytest.raises(RuntimeError, match='missing 1 expected result'):
        _consolidate(databases_path, output_path, organism_name)


def test_results_for_other_thresholds_do_not_count(organism, catalogue):
    """A TSV written with other cutoffs holds a different set of hits."""
    output_path, organism_name = organism
    databases_path, _ = catalogue
    _write_searches(output_path, organism_name)

    with pytest.raises(RuntimeError, match='missing 3 expected result'):
        offtargets.consolidate_microbiome_hits(
            databases_path, output_path, organism_name, CATALOGUE, 40, COVERAGE)


def test_a_search_still_running_stops_the_consolidation(organism, catalogue):
    output_path, organism_name = organism
    databases_path, _ = catalogue
    results = _write_searches(output_path, organism_name)
    open(os.path.join(results, 'G3_offtarget.tsv.tmp'), 'w').close()

    with pytest.raises(RuntimeError, match='Temporary files'):
        _consolidate(databases_path, output_path, organism_name)


def test_an_incompletely_indexed_catalogue_stops_the_consolidation(organism, catalogue):
    output_path, organism_name = organism
    databases_path, species_path = catalogue
    _write_searches(output_path, organism_name)
    os.remove(species_path / 'G3' / 'G3_DB.dmnd')

    with pytest.raises(RuntimeError, match='2 indexed representatives; 3 were expected'):
        _consolidate(databases_path, output_path, organism_name)


def test_a_taxonomy_that_disagrees_with_the_index_stops_the_consolidation(organism, catalogue):
    output_path, organism_name = organism
    databases_path, species_path = catalogue
    _write_searches(output_path, organism_name)
    renamed = TAXONOMY.replace({'G3': 'G9'})
    renamed.to_parquet(species_path / 'representative_taxonomy.parquet', index=False)

    with pytest.raises(RuntimeError, match='do not match'):
        _consolidate(databases_path, output_path, organism_name)


ROW = '\t'.join(str(v) for v in _diamond_row('SYN_0001', 'x', 50.0, 90.0))


@pytest.mark.parametrize('text,message', [
    ('\t'.join(ROW.split('\t')[:12]) + '\n', 'expected 13 columns'),
    (ROW + '\n' + ROW + '\n', 'Duplicate qseqid'),
    (ROW.replace('50.0', 'high', 1) + '\n', 'Invalid numeric value'),
    ('\t' + ROW.split('\t', 1)[1] + '\n', 'Empty qseqid'),
])
def test_a_malformed_search_is_refused_and_nothing_is_written(organism, catalogue, text, message):
    output_path, organism_name = organism
    databases_path, _ = catalogue
    results = _write_searches(output_path, organism_name, raw={'G2': text})

    with pytest.raises(ValueError, match=message):
        _consolidate(databases_path, output_path, organism_name)

    left = os.listdir(results)
    assert not any(name.endswith(('.parquet', '.json', '.tmp')) for name in left)
    assert len(left) == 3   # the TSVs are kept for inspection


# ------------------------------------------------------------ compatibility

def _compatible(output_path, organism_name, identity=IDENTITY, coverage=COVERAGE):
    return offtargets.is_microbiome_consolidation_compatible(
        output_path, organism_name, CATALOGUE, identity, coverage)


def test_the_consolidation_is_compatible_only_with_its_own_thresholds(consolidated):
    output_path, organism_name, _, _ = consolidated

    assert _compatible(output_path, organism_name)
    assert _compatible(output_path, organism_name, identity=30.0, coverage=70.0)
    assert not _compatible(output_path, organism_name, identity=40)
    assert not _compatible(output_path, organism_name, coverage=50)


def test_a_parquet_changed_after_the_manifest_is_not_compatible(consolidated):
    output_path, organism_name, _, parquet = consolidated
    table = pq.read_table(parquet)
    pq.write_table(table, parquet, compression='snappy')   # same rows, other bytes

    assert not _compatible(output_path, organism_name)
    assert offtargets.is_microbiome_consolidation_compatible(
        output_path, organism_name, CATALOGUE, IDENTITY, COVERAGE, verify_checksum=False)


def test_a_parquet_with_other_rows_is_not_compatible_even_unchecksummed(consolidated):
    output_path, organism_name, _, parquet = consolidated
    pq.write_table(pq.read_table(parquet).slice(0, 2), parquet)

    assert not offtargets.is_microbiome_consolidation_compatible(
        output_path, organism_name, CATALOGUE, IDENTITY, COVERAGE, verify_checksum=False)


@pytest.mark.parametrize('content', ['{truncated', '[1, 2]'])
def test_an_unreadable_manifest_is_not_compatible(consolidated, content):
    output_path, organism_name, _, _ = consolidated
    path = os.path.join(_results_dir(output_path, organism_name),
                        f'{CATALOGUE}_offtarget_manifest.json')
    with open(path, 'w') as handle:
        handle.write(content)

    assert not _compatible(output_path, organism_name)


def test_a_consolidation_for_a_resized_catalogue_is_not_compatible(consolidated, monkeypatch):
    output_path, organism_name, _, _ = consolidated
    monkeypatch.setitem(microbiome_catalogues.MGNIFY_CATALOGUES[CATALOGUE],
                        'number_of_species', 4)

    assert not _compatible(output_path, organism_name)


# ------------------------------------------------------------ cleanup guard

def _cleanup(databases_path, output_path, organism_name, **kwargs):
    kwargs.setdefault('delete_source_tsvs', True)
    return offtargets.cleanup_consolidated_microbiome_tsvs(
        databases_path, output_path, organism_name, CATALOGUE, IDENTITY, COVERAGE, **kwargs)


@pytest.fixture
def kept(organism, catalogue):
    """A consolidation whose TSVs are still on disk."""
    output_path, organism_name = organism
    databases_path, _ = catalogue
    results = _write_searches(output_path, organism_name)
    _consolidate(databases_path, output_path, organism_name, delete_source_tsvs=False)
    return output_path, organism_name, databases_path, results


def test_cleanup_without_authorization_deletes_nothing(kept):
    output_path, organism_name, databases_path, results = kept

    assert _cleanup(databases_path, output_path, organism_name, delete_source_tsvs=False) == 0
    assert len(os.listdir(results)) == 5


def test_cleanup_deletes_the_tsvs_the_manifest_accounts_for(kept):
    output_path, organism_name, databases_path, results = kept

    assert _cleanup(databases_path, output_path, organism_name) == 3
    assert not any(name.endswith('.tsv') for name in os.listdir(results))
    assert _manifest(output_path, organism_name)['raw_tsv_cleanup'] == 'completed'


def _edit_manifest(output_path, organism_name, change):
    path = os.path.join(_results_dir(output_path, organism_name),
                        f'{CATALOGUE}_offtarget_manifest.json')
    with open(path) as handle:
        manifest = json.load(handle)
    change(manifest)
    with open(path, 'w') as handle:
        json.dump(manifest, handle)


@pytest.mark.parametrize('change,message', [
    (lambda m: m['rows_by_representative'].update(G1=5), 'does not match per-representative'),
    (lambda m: m['rows_by_representative'].update(G1=True), 'invalid per-representative'),
    (lambda m: m.pop('rows_by_representative'), 'per-representative row counts'),
    (lambda m: m.update(rows_by_representative={'G1': 1, 'G2': 1, 'G9': 2}),
     'do not match the indexed catalogue'),
])
def test_cleanup_refuses_a_manifest_that_does_not_add_up(kept, change, message):
    output_path, organism_name, databases_path, results = kept
    _edit_manifest(output_path, organism_name, change)

    with pytest.raises(RuntimeError, match=message):
        _cleanup(databases_path, output_path, organism_name)

    assert sum(name.endswith('.tsv') for name in os.listdir(results)) == 3


def test_cleanup_refuses_while_a_temporary_file_exists(kept):
    output_path, organism_name, databases_path, results = kept
    open(os.path.join(results, 'late.tmp'), 'w').close()

    with pytest.raises(RuntimeError, match='temporary files'):
        _cleanup(databases_path, output_path, organism_name)


def test_cleanup_refuses_without_a_parquet(kept):
    output_path, organism_name, databases_path, results = kept
    os.remove(os.path.join(results, f'{CATALOGUE}_offtarget_hits.parquet'))

    with pytest.raises(RuntimeError, match='without both Parquet and manifest'):
        _cleanup(databases_path, output_path, organism_name)


# ------------------------------------------------------------ parquet validator

def _hits_table(rows):
    columns = list(zip(*rows)) if rows else [[]] * 7
    return pa.Table.from_arrays([pa.array(list(c), type=f.type) for c, f in
                                 zip(columns, offtargets.MICROBIOME_HIT_SCHEMA)],
                                schema=offtargets.MICROBIOME_HIT_SCHEMA)


@pytest.mark.parametrize('rows,expected,message', [
    ([('A', 'G2', 'p', 1., 1., 1., 1.), ('A', 'G1', 'p', 1., 1., 1., 1.)], 2, 'out-of-order'),
    ([('A', 'G1', 'p', 1., 1., 1., 1.), ('A', 'G1', 'q', 1., 1., 1., 1.)], 2, 'duplicate'),
    ([('A', 'G7', 'p', 1., 1., 1., 1.)], 1, 'outside the catalogue'),
    ([(None, 'G1', 'p', 1., 1., 1., 1.)], 1, 'null identifiers'),
    ([('A', 'G1', 'p', 1., 1., 1., 1.)], 2, '1 rows; 2 source rows'),
])
def test_the_consolidated_parquet_is_checked_before_it_replaces_anything(
        tmp_path, rows, expected, message):
    path = tmp_path / 'hits.parquet'
    pq.write_table(_hits_table(rows), path)

    with pytest.raises(ValueError, match=message):
        offtargets._validate_consolidated_microbiome_parquet(
            str(path), expected, set(REPRESENTATIVES))


def test_a_parquet_with_another_schema_is_refused(tmp_path):
    path = tmp_path / 'hits.parquet'
    pq.write_table(pa.table({'gene': ['A'], 'representative_genome_id': ['G1']}), path)

    with pytest.raises(ValueError, match='schema'):
        offtargets._validate_consolidated_microbiome_parquet(str(path), 1, {'G1'})


# ------------------------------------------------------------ per-rank counts

def _parse(output_path, organism_name, databases_path, **kwargs):
    tables = offtargets.microbiome_species_parse(
        databases_path, output_path, organism_name, CATALOGUE, IDENTITY, COVERAGE, **kwargs)
    merged = tables[0]
    for table in tables[1:]:
        merged = merged.merge(table, on='gene')
    return merged.set_index('gene')


def test_each_rank_counts_distinct_taxa_out_of_its_own_total(consolidated):
    output_path, organism_name, databases_path, _ = consolidated

    table = _parse(output_path, organism_name, databases_path)

    syn1, syn2 = table.loc['SYN_0001'], table.loc['SYN_0002']
    assert syn1[f'{PREFIX}_offtarget_counts'] == 3
    assert syn1[f'{PREFIX}_offtarget_norm'] == 1.0
    assert syn2[f'{PREFIX}_offtarget_counts'] == 1
    assert syn2[f'{PREFIX}_offtarget_norm'] == pytest.approx(1 / 3)
    # Two families, two phyla, one domain.
    assert syn1[f'{PREFIX}_family_offtarget_counts'] == 2
    assert syn2[f'{PREFIX}_family_offtarget_norm'] == 0.5
    assert syn2[f'{PREFIX}_phylum_offtarget_norm'] == 0.5
    assert syn2[f'{PREFIX}_domain_offtarget_norm'] == 1.0


def test_an_unclassified_genus_is_not_counted_as_a_genus(consolidated):
    """G3 has no genus: counting 'unclassified' as one would inflate the breadth."""
    output_path, organism_name, databases_path, _ = consolidated

    table = _parse(output_path, organism_name, databases_path)

    assert table.loc['SYN_0001', f'{PREFIX}_genus_offtarget_counts'] == 1
    assert table.loc['SYN_0001', f'{PREFIX}_genus_offtarget_norm'] == 1.0
    assert table.loc['SYN_0002', f'{PREFIX}_genus_offtarget_counts'] == 0


def test_genes_without_hits_are_zero_and_the_denominator_is_reported(consolidated):
    output_path, organism_name, databases_path, _ = consolidated

    table = _parse(output_path, organism_name, databases_path)

    assert len(table) == 5
    assert (table.loc[['SYN_0003', 'SYN_0004', 'SYN_0005'],
                      f'{PREFIX}_offtarget_counts'] == 0).all()
    assert (table[f'{PREFIX}_genomes_analyzed'] == 3).all()


def test_hits_below_the_requested_filters_are_refused(organism, catalogue):
    """DIAMOND applies the cutoffs; a hit under them means the inputs are mixed."""
    output_path, organism_name = organism
    databases_path, _ = catalogue
    weak = dict(HITS, G2=[('SYN_0003', 'G2_p1', 20.0, 90.0)])
    _write_searches(output_path, organism_name, hits=weak)
    _consolidate(databases_path, output_path, organism_name)

    with pytest.raises(RuntimeError, match='1 rows below the requested filters'):
        _parse(output_path, organism_name, databases_path)


def test_counting_without_a_consolidation_is_an_error(organism, catalogue):
    output_path, organism_name = organism
    databases_path, _ = catalogue

    with pytest.raises(RuntimeError, match='No compatible consolidated'):
        _parse(output_path, organism_name, databases_path)


def test_a_taxonomy_manifest_from_another_taxonomy_is_refused(consolidated, catalogue):
    output_path, organism_name, databases_path, _ = consolidated
    _, species_path = catalogue
    stale = TAXONOMY.copy()
    stale.loc[2, 'genus'] = 'Bacteroides'
    _write_taxonomy_manifest(species_path, stale)

    with pytest.raises(RuntimeError, match='genus taxonomy denominator mismatch'):
        _parse(output_path, organism_name, databases_path)


def test_the_taxon_details_list_every_hit_family_and_genus(consolidated):
    output_path, organism_name, databases_path, _ = consolidated

    _parse(output_path, organism_name, databases_path, export_taxonomy_details=True)

    offtarget = _results_dir(output_path, organism_name)
    genus = pd.read_csv(os.path.join(offtarget, 'hit_details_genus.tsv'), sep='\t')
    syn1 = genus[genus['gene'] == 'SYN_0001'].set_index('genus')
    assert syn1.loc['Faecalibacterium', 'hit_representatives'] == 2
    assert syn1.loc['Faecalibacterium', 'percent_taxon_representatives_hit'] == 100.0
    assert syn1.loc['unclassified', 'hit_representatives'] == 1
    assert syn1['percent_of_gene_hits'].sum() == pytest.approx(100.0)

    family = pd.read_csv(os.path.join(offtarget, 'hit_details_family.tsv'), sep='\t')
    assert set(family.loc[family['gene'] == 'SYN_0002', 'family']) == {'Bacteroidaceae'}
    assert not any(name.endswith('.part') for name in os.listdir(offtarget))


# ------------------------------------------------------------ taxonomy manifest

def _group_ids(taxonomy=TAXONOMY):
    return databases.microbiome_taxonomy_group_ids(taxonomy)


def test_the_manifest_denominators_are_returned_when_they_agree():
    ids = _group_ids()
    manifest = {'taxonomy_denominators': {r: len(v) for r, v in ids.items()},
                'taxonomy_group_ids': ids}

    denominators = offtargets._validate_microbiome_taxonomy_manifest(manifest, ids, 'tax.parquet')

    assert denominators == {'domain': 1, 'phylum': 2, 'class': 2, 'order': 2,
                            'family': 2, 'genus': 1, 'species': 3}


@pytest.mark.parametrize('manifest,message', [
    ({}, 'does not define'),
    ({'taxonomy_denominators': {}, 'taxonomy_group_ids': {}}, 'missing domain'),
])
def test_an_incomplete_taxonomy_manifest_is_refused(manifest, message):
    with pytest.raises(RuntimeError, match=message):
        offtargets._validate_microbiome_taxonomy_manifest(manifest, _group_ids(), 'tax.parquet')


def test_same_count_but_different_groups_is_refused():
    ids = _group_ids()
    expected = {rank: list(values) for rank, values in ids.items()}
    expected['family'] = ['Bacteria;X;Y;Z;Other', expected['family'][1]]
    manifest = {'taxonomy_denominators': {r: len(v) for r, v in expected.items()},
                'taxonomy_group_ids': expected}

    with pytest.raises(RuntimeError, match='family taxonomy group IDs differ'):
        offtargets._validate_microbiome_taxonomy_manifest(manifest, ids, 'tax.parquet')


def test_a_rank_with_no_classified_taxa_is_refused():
    unclassified = TAXONOMY.assign(genus='unclassified', species='unclassified')
    ids = _group_ids(unclassified)
    manifest = {'taxonomy_denominators': {r: len(v) for r, v in ids.items()},
                'taxonomy_group_ids': ids}

    with pytest.raises(RuntimeError, match='No classified genus taxa'):
        offtargets._validate_microbiome_taxonomy_manifest(manifest, ids, 'tax.parquet')


# ------------------------------------------------------------ UHGP protein clusters

def test_protein_clusters_keep_hits_above_both_cutoffs_normalised_by_the_maximum(organism):
    from conftest import write_blast_output
    output_path, organism_name = organism
    offtarget = os.path.join(output_path, organism_name, 'offtarget')
    write_blast_output(os.path.join(offtarget, 'microbiome_offtarget_blast.tsv'), [
        ('SYN_0001', 'c1', 90, 90), ('SYN_0001', 'c2', 90, 90),
        ('SYN_0001', 'c3', 90, 90), ('SYN_0001', 'c4', 90, 90),
        ('SYN_0002', 'c1', 90, 90), ('SYN_0002', 'c2', 90, 90),
        ('SYN_0003', 'c1', 30, 90),     # identity at the cutoff: excluded
        ('SYN_0004', 'c1', 90, 70),     # coverage at the cutoff: excluded
    ])

    table = offtargets.microbiome_protein_clusters_parse(
        output_path, organism_name, 30, 70).set_index('gene')['gut_microbiome_offtarget']

    assert table['SYN_0001'] == 1.0
    assert table['SYN_0002'] == 0.5
    assert (table[['SYN_0003', 'SYN_0004', 'SYN_0005']] == 'no_hit').all()


def test_protein_clusters_reuse_the_saved_table(organism):
    output_path, organism_name = organism
    offtarget = os.path.join(output_path, organism_name, 'offtarget')
    os.makedirs(offtarget, exist_ok=True)
    pd.DataFrame({'gene': ['SYN_0001'], 'gut_microbiome_offtarget': [0.25]}).to_csv(
        os.path.join(offtarget, 'gut_microbiome_offtarget.tsv'), sep='\t', index=False)

    table = offtargets.microbiome_protein_clusters_parse(output_path, organism_name, 30, 70)

    assert table['gut_microbiome_offtarget'].tolist() == [0.25]
