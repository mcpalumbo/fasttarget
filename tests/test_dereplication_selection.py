"""Which downloaded genomes become the core cohort.

select() drops genomes identical to the reference, non-human isolates when asked,
and genomes with far fewer proteins than the rest, then, above a size threshold,
lets dRep cluster the remainder and keeps one representative per cluster: the
most central, ties broken by accession. prepare() stages the chosen genomes as
the Roary and CoreCruncher inputs.

dRep, FastANI and Mash are replaced by a stub that writes the two tables dRep
would; tests/test_genome_cache.py covers the per-genome cache underneath.
"""

import json
import subprocess

import pandas as pd
import pytest
from Bio import SeqIO
from Bio.Seq import Seq
from Bio.SeqFeature import FeatureLocation, SeqFeature
from Bio.SeqRecord import SeqRecord

from ftscripts import dereplication, genome

REFERENCE_SEQUENCE = 'ATGAAACCCGGGTTT' * 8


def _write_genbank(path, sequence, host='Homo sapiens', proteins=10):
    path.parent.mkdir(parents=True, exist_ok=True)
    record = SeqRecord(Seq(sequence), id=path.parent.name or 'REF', name='CHR',
                       annotations={'molecule_type': 'DNA'})
    record.features.append(SeqFeature(FeatureLocation(0, len(sequence)), type='source',
                                      qualifiers={'host': [host]}))
    for index in range(proteins):
        record.features.append(SeqFeature(FeatureLocation(0, 9), type='CDS', qualifiers={
            'locus_tag': [f'L{index}'], 'translation': ['MKV']}))
    SeqIO.write([record], path, 'genbank')
    return path


def _sequence(index):
    return 'ATG' + 'ACGT'[index % 4] * 30 + 'C' * index


@pytest.fixture
def dataset(tmp_path):
    """Six downloads and a reference. Only GCF_1, GCF_2 and GCF_3 are eligible."""
    data = tmp_path / 'data'
    for index in (1, 2, 3):
        _write_genbank(data / f'GCF_{index}' / 'genomic.gbff', _sequence(index))
    _write_genbank(data / 'GCF_4' / 'genomic.gbff', _sequence(4), host='Sus scrofa')
    _write_genbank(data / 'GCF_5' / 'genomic.gbff', _sequence(5), proteins=2)
    _write_genbank(data / 'GCA_6' / 'genomic.gbff', REFERENCE_SEQUENCE)
    (data / 'not_an_assembly').mkdir()
    reference = _write_genbank(tmp_path / 'reference' / 'ref.gbk', REFERENCE_SEQUENCE)
    return data, reference


def _select(dataset, tmp_path, name='selection', **kwargs):
    data, reference = dataset
    kwargs.setdefault('min_genomes', 0)
    kwargs.setdefault('human_only', True)
    kwargs.setdefault('cpus', 1)
    return dereplication.select(data, tmp_path / name, reference=reference,
                                cache=tmp_path / 'genome_cache', **kwargs)


ELIGIBLE = ['GCF_1.fna', 'GCF_2.fna', 'GCF_3.fna']


# ------------------------------------------------------------ eligibility

def test_each_excluded_genome_is_listed_with_its_reason(dataset, tmp_path):
    manifest = _select(dataset, tmp_path, enabled=False)

    assert manifest['excluded'] == {
        'GCA_6': 'identical_reference_sequences',
        'GCF_4': 'host_filter',
        'GCF_5': 'protein_count_below_median_cutoff',
    }
    assert sorted(manifest['candidates']) == ELIGIBLE
    assert manifest['downloaded_count'] == 6


def test_without_the_host_filter_other_hosts_stay(dataset, tmp_path):
    manifest = _select(dataset, tmp_path, enabled=False, human_only=False)

    assert 'GCF_4' not in manifest['excluded']
    assert 'GCF_4.fna' in manifest['candidates']


def test_without_dereplication_every_eligible_genome_represents_itself(dataset, tmp_path):
    manifest = _select(dataset, tmp_path, enabled=False)

    assert manifest['applied'] is False
    assert manifest['representatives'] == ELIGIBLE
    assert manifest['command'] is None
    saved = json.loads((tmp_path / 'selection' / 'selection.json').read_text())
    assert saved['representatives'] == ELIGIBLE
    assert (tmp_path / 'selection' / 'protein_qc.tsv').is_file()


def test_dereplication_waits_until_more_genomes_than_the_threshold(dataset, tmp_path):
    manifest = _select(dataset, tmp_path, min_genomes=6)

    assert manifest['applied'] is False      # 6 downloads is not more than 6


def test_the_destination_must_be_new(dataset, tmp_path):
    (tmp_path / 'selection').mkdir()

    with pytest.raises(FileExistsError):
        _select(dataset, tmp_path, enabled=False)


@pytest.mark.parametrize('kwargs,message', [
    ({'min_genomes': -1}, 'min_genomes'), ({'min_genomes': True}, 'min_genomes'),
    ({'cpus': 0}, 'cpus'),
])
def test_invalid_arguments_are_refused(dataset, tmp_path, kwargs, message):
    with pytest.raises(ValueError, match=message):
        _select(dataset, tmp_path, **kwargs)


# ------------------------------------------------------------ dRep

@pytest.fixture
def drep(monkeypatch):
    """dRep 3.6.2 stub: writes the cluster and centrality tables it is told to."""
    state = {'clusters': {}, 'centrality': {}, 'runs': 0, 'version': '3.6.2'}
    monkeypatch.setattr(dereplication, 'version', lambda name: state['version'])
    monkeypatch.setattr(dereplication.shutil, 'which', lambda name: f'/env/bin/{name}')

    def run(command, **kwargs):
        if command[0] != 'dRep':
            return subprocess.CompletedProcess(command, 0, stdout=f'{dereplication.Path(command[0]).name} 1.0\n', stderr='')
        state['runs'] += 1
        tables = dereplication.Path(command[2]) / 'data_tables'
        tables.mkdir(parents=True)
        pd.DataFrame({'genome': list(state['clusters']),
                      'secondary_cluster': list(state['clusters'].values())}).to_csv(tables / 'Cdb.csv', index=False)
        pd.DataFrame({'genome': list(state['centrality']),
                      'centrality': list(state['centrality'].values())}).to_csv(
            tables / 'genomeInformation.csv', index=False)
        return subprocess.CompletedProcess(command, 0)
    monkeypatch.setattr(dereplication.subprocess, 'run', run)
    return state


def test_the_most_central_genome_represents_each_cluster(dataset, tmp_path, drep):
    drep['clusters'] = {'GCF_1.fna': '1_1', 'GCF_2.fna': '1_1', 'GCF_3.fna': '2_1'}
    drep['centrality'] = {'GCF_1.fna': 0.90, 'GCF_2.fna': 0.95, 'GCF_3.fna': 0.50}

    manifest = _select(dataset, tmp_path)

    assert manifest['applied'] is True
    assert manifest['representatives'] == ['GCF_2.fna', 'GCF_3.fna']
    assert manifest['versions'] == {'dRep': '3.6.2', 'fastANI': 'fastANI 1.0', 'mash': 'mash 1.0'}


def test_equally_central_genomes_are_resolved_by_accession(dataset, tmp_path, drep):
    drep['clusters'] = dict.fromkeys(ELIGIBLE, '1_1')
    drep['centrality'] = dict.fromkeys(ELIGIBLE, 0.9)

    manifest = _select(dataset, tmp_path)

    assert manifest['representatives'] == ['GCF_1.fna']


def test_the_same_genomes_and_parameters_reuse_the_dRep_result(dataset, tmp_path, drep):
    drep['clusters'] = {'GCF_1.fna': '1_1', 'GCF_2.fna': '1_1', 'GCF_3.fna': '2_1'}
    drep['centrality'] = {'GCF_1.fna': 0.90, 'GCF_2.fna': 0.95, 'GCF_3.fna': 0.50}
    first = _select(dataset, tmp_path, name='first')

    second = _select(dataset, tmp_path, name='second')

    assert drep['runs'] == 1
    assert second['drep_reused'] is True
    assert second['drep_cache_key'] == first['drep_cache_key']
    assert second['representatives'] == first['representatives']


def test_another_dRep_version_is_refused(dataset, tmp_path, drep):
    drep['version'] = '3.5.0'

    with pytest.raises(RuntimeError, match='requires dRep 3.6.2'):
        _select(dataset, tmp_path)


@pytest.mark.parametrize('clusters,centrality,message', [
    ({'GCF_1.fna': '1', 'GCF_2.fna': '1'}, dict.fromkeys(ELIGIBLE, 0.5), 'cluster membership'),
    (dict.fromkeys(ELIGIBLE, '1'), {'GCF_1.fna': 0.5}, 'Incomplete dRep centrality'),
    (dict.fromkeys(ELIGIBLE, '1'), dict.fromkeys(ELIGIBLE, 1.5), 'Invalid dRep centrality'),
])
def test_dRep_tables_that_do_not_match_the_cohort_are_refused(
        dataset, tmp_path, drep, clusters, centrality, message):
    drep['clusters'], drep['centrality'] = clusters, centrality

    with pytest.raises(ValueError, match=message):
        _select(dataset, tmp_path)

    assert not (tmp_path / 'genome_cache' / 'drep').exists()


# ------------------------------------------------------------ configuration

@pytest.mark.parametrize('core,expected', [
    ({}, (False, 300)),
    ({'dereplication': {'enabled': True, 'min_genomes': 50}}, (True, 50)),
])
def test_dereplication_options_have_defaults(core, expected):
    assert dereplication.options(core) == expected


@pytest.mark.parametrize('core', [
    {'dereplication': 'yes'},
    {'dereplication': {'enabled': 'true'}},
    {'dereplication': {'min_genomes': -5}},
    {'dereplication': {'min_genomes': 2.5}},
    {'protein_qc': {'warn_ratio': 0.4, 'exclude_ratio': 0.6}},
    {'protein_qc': {'warn_ratio': True}},
])
def test_invalid_dereplication_options_are_refused(core):
    with pytest.raises(ValueError):
        dereplication.options(core)


# ------------------------------------------------------------ staging the cohort

@pytest.fixture
def staged(organism, monkeypatch):
    output_path, organism_name = organism
    base = dereplication.Path(output_path) / organism_name
    (base / 'genome' / f'{organism_name}.gff').write_text('##gff-version 3\n')
    data = base / 'conservation' / f'{organism_name}_dataset' / 'ncbi_dataset' / 'data'
    for index in (1, 2):
        _write_genbank(data / f'GCF_{index}' / 'genomic.gbff', _sequence(index))

    def ref_genome_files(gbk, out_dir, accession, container_engine='docker'):
        folder = dereplication.Path(out_dir)
        folder.mkdir(parents=True, exist_ok=True)
        (folder / f'{accession}.gff').write_text(f'##gff-version 3\n# {accession}\n')
        (folder / f'{accession}.faa').write_text(f'>{accession}_1\nMKV\n')
    monkeypatch.setattr(genome, 'ref_genome_files', ref_genome_files)
    return output_path, organism_name, base / 'conservation'


def test_the_cohort_is_the_reference_plus_the_representatives(staged):
    output_path, organism_name, conservation = staged

    dereplication.prepare(output_path, organism_name, {}, 1, False, 'docker')

    cohort = json.loads((conservation / 'cohort.json').read_text())
    assert cohort['cohort'] == [organism_name, 'GCF_1', 'GCF_2']
    assert cohort['N'] == 3
    assert (conservation / 'core_genomes_IDs.txt').read_text() == f'{organism_name}\nGCF_1\nGCF_2\n'
    assert sorted(p.name for p in (conservation / 'roary_output' / 'gff').iterdir()) == [
        'GCF_1.gff', 'GCF_2.gff', f'{organism_name}.gff']
    assert (conservation / 'corecruncher_output' / 'faa' / 'GCF_1.faa').read_text() == '>GCF_1_1\nMKV\n'
    assert (conservation / 'protein_qc.tsv').is_file()


def test_inputs_of_genomes_no_longer_in_the_cohort_are_removed(staged):
    output_path, organism_name, conservation = staged
    gffs = conservation / 'roary_output' / 'gff'
    gffs.mkdir(parents=True)
    (gffs / 'GCF_OLD.gff').write_text('stale')

    dereplication.prepare(output_path, organism_name, {}, 1, False, 'docker')

    assert not (gffs / 'GCF_OLD.gff').exists()


def test_a_failed_selection_keeps_the_previous_one(staged, monkeypatch):
    output_path, organism_name, conservation = staged
    dereplication.prepare(output_path, organism_name, {}, 1, False, 'docker')
    before = (conservation / 'selection' / 'selection.json').read_text()

    def fail(*args, **kwargs):
        raise RuntimeError('dRep crashed')
    monkeypatch.setattr(dereplication, 'select', fail)

    with pytest.raises(RuntimeError, match='dRep crashed'):
        dereplication.prepare(output_path, organism_name, {}, 1, False, 'docker')

    assert (conservation / 'selection' / 'selection.json').read_text() == before
    assert not any(p.name.startswith('.selection-') for p in conservation.iterdir())
