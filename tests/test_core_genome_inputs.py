"""Inputs of the core genome and localization steps, without NCBI or containers.

core_files decides which downloaded genomes join the reference in the core
genome: never one that shares its locus names or strain, and only human isolates
when the host filter is on. Each kept genome gets a .faa and a .gff; when the
GenBank-to-GFF converter fails, the GFF that NCBI shipped is completed with the
sequences instead. The download, the converter and PSORTb are replaced here by
files written on disk.
"""

import json
import os

import pandas as pd
import pytest
from Bio import SeqIO
from Bio.Seq import Seq
from Bio.SeqFeature import FeatureLocation, SeqFeature
from Bio.SeqRecord import SeqRecord

from ftscripts import files, genome
from conftest import GENES, SEQUENCES


def _record(name, strain=None, host=None, genes=GENES[:2], prefix=None):
    features = []
    if strain is not None or host is not None:
        qualifiers = {}
        if strain is not None:
            qualifiers['strain'] = [strain]
        if host is not None:
            qualifiers['host'] = [host]
        features.append(SeqFeature(FeatureLocation(0, 10), type='source', qualifiers=qualifiers))
    position = 0
    for gene in genes:
        length = len(SEQUENCES[gene]) * 3
        features.append(SeqFeature(FeatureLocation(position, position + length, strand=1), type='CDS',
                                   qualifiers={'locus_tag': [f'{prefix or name}_{gene}'],
                                               'translation': [SEQUENCES[gene]]}))
        position += length
    return SeqRecord(Seq('ATGC' * (position // 4 + 1)), id=f'{name}.1', name=name,
                     annotations={'molecule_type': 'DNA'}, features=features)


def _write_gbk(path, *records):
    path.parent.mkdir(parents=True, exist_ok=True)
    with open(path, 'w') as handle:
        SeqIO.write(list(records), handle, 'genbank')
    return path


# ------------------------------------------------------------ GenBank metadata

def test_locus_names_strain_and_host_are_read_from_the_genbank(tmp_path):
    gbk = _write_gbk(tmp_path / 'g.gbk', _record('CHR1', strain='PA14 (ATCC:1/2)', host='Homo sapiens'),
                     _record('PLS1'))

    loci, strain, host = genome.gbk_locus_strain_host(str(gbk))

    assert loci == ['CHR1', 'PLS1']
    assert strain == 'PA14__ATCC_1_2_'     # characters unsafe in paths are replaced
    assert host == 'Homo sapiens'


def test_a_genbank_without_a_source_feature_has_no_strain_or_host(tmp_path):
    gbk = _write_gbk(tmp_path / 'g.gbk', _record('CHR1'))

    assert genome.gbk_locus_strain_host(str(gbk)) == (['CHR1'], None, None)


def test_a_source_without_strain_is_unknown(tmp_path):
    gbk = _write_gbk(tmp_path / 'g.gbk', _record('CHR1', host='Homo sapiens'))

    assert genome.gbk_locus_strain_host(str(gbk))[1] == 'unknown'


# ------------------------------------------------------------ GFF completion

GFF = '##gff-version 3\nCHR1\tRefSeq\tCDS\t1\t180\t.\t+\t0\tID=cds1;locus_tag=CHR1_SYN_0001\n'


def _fasta_ids(path):
    text = open(path).read()
    return [line[1:] for line in text.split('##FASTA\n', 1)[1].splitlines() if line.startswith('>')]


def test_the_gff_gets_the_genome_and_its_proteins(tmp_path):
    gff = tmp_path / 'in.gff'
    gff.write_text(GFF)
    gbk = _write_gbk(tmp_path / 'g.gbk', _record('CHR1'))
    out = tmp_path / 'out.gff'

    genome.add_sequences_to_gff3(str(gff), str(gbk), output_file=str(out))

    assert _fasta_ids(out) == ['CHR1.1', 'CHR1_SYN_0001.p01', 'CHR1_SYN_0002.p01']
    assert open(out).read().startswith(GFF)
    assert gff.read_text() == GFF          # the downloaded file is left untouched


def test_an_existing_fasta_section_is_replaced_not_appended(tmp_path):
    gff = tmp_path / 'in.gff'
    gff.write_text(GFF.rstrip('\n') + '\n##FASTA\n>old\nACGT\n')
    gbk = _write_gbk(tmp_path / 'g.gbk', _record('CHR1'))

    genome.add_sequences_to_gff3(str(gff), str(gbk))

    text = gff.read_text()
    assert text.count('##FASTA') == 1
    assert '>old' not in text


def test_a_gff_without_a_final_newline_stays_well_formed(tmp_path):
    gff = tmp_path / 'in.gff'
    gff.write_text(GFF.rstrip('\n'))
    gbk = _write_gbk(tmp_path / 'g.gbk', _record('CHR1'))

    genome.add_sequences_to_gff3(str(gff), str(gbk))

    assert 'locus_tag=CHR1_SYN_0001\n##FASTA\n' in gff.read_text()


def test_duplicate_protein_ids_are_refused_and_nothing_is_left_behind(tmp_path):
    gff = tmp_path / 'in.gff'
    gff.write_text(GFF)
    gbk = _write_gbk(tmp_path / 'g.gbk', _record('CHR1', genes=['SYN_0001', 'SYN_0001']))

    with pytest.raises(ValueError, match='duplicate GFF FASTA ID'):
        genome.add_sequences_to_gff3(str(gff), str(gbk))

    assert gff.read_text() == GFF
    assert sorted(os.listdir(tmp_path)) == ['g.gbk', 'in.gff']


# ------------------------------------------------------------ genome selection

@pytest.fixture
def reference(organism, tmp_path):
    """The synthetic organism, with a strain and a GFF, and an NCBI download folder."""
    output_path, organism_name = organism
    genome_dir = tmp_path / organism_name / 'genome'
    _write_gbk(genome_dir / f'{organism_name}.gbk',
               _record('SYNTH001', strain='REF1', host='Homo sapiens', genes=GENES, prefix='REF'))
    (genome_dir / f'{organism_name}.gff').write_text('##gff-version 3\n')
    data = tmp_path / organism_name / 'conservation' / f'{organism_name}_dataset' / 'ncbi_dataset' / 'data'
    data.mkdir(parents=True)
    return output_path, organism_name, data


def _download(data, accession, record, gff=False):
    folder = data / accession
    _write_gbk(folder / 'genomic.gbff', record)
    if gff:
        (folder / 'genomic.gff').write_text(GFF.replace('CHR1', record.name))
    return folder


@pytest.fixture
def converter(monkeypatch):
    """genbank2gff3 replaced by a stub that writes an empty GFF, or fails."""
    calls = {'fail': False, 'count': 0}

    def run(gbk, gff_dir, container_engine='docker'):
        calls['count'] += 1
        if calls['fail']:
            raise RuntimeError('container failed')
        name = os.path.splitext(os.path.basename(gbk))[0]
        with open(os.path.join(gff_dir, f'{name}.gff'), 'w') as handle:
            handle.write('##gff-version 3\n')
    monkeypatch.setattr(genome.programs, 'run_genbank2gff3', run)
    return calls


def _conservation(output_path, organism_name):
    return os.path.join(output_path, organism_name, 'conservation')


def test_only_human_isolates_of_other_strains_are_kept(reference, converter):
    output_path, organism_name, data = reference
    _download(data, 'GCF_000001.1', _record('A1', strain='S1', host='Homo sapiens'))
    _download(data, 'GCF_000002.1', _record('A2', strain='S2', host='Sus scrofa'))
    _download(data, 'GCF_000003.1', _record('A3', strain='REF1', host='Homo sapiens'))
    _download(data, 'GCF_000004.1', _record('SYNTH001', strain='S4', host='Homo sapiens'))

    selected = genome.core_files(output_path, organism_name)

    assert selected == [organism_name, 'GCF_000001']
    listed = files.file_to_list(os.path.join(_conservation(output_path, organism_name),
                                             'core_genomes_IDs.txt'))
    assert listed == selected
    # The excluded downloads are deleted, so a rerun does not consider them again.
    assert sorted(os.listdir(data)) == ['GCF_000001.1']


def test_without_the_host_filter_every_other_strain_is_kept(reference, converter):
    output_path, organism_name, data = reference
    _download(data, 'GCF_000001.1', _record('A1', strain='S1', host='Homo sapiens'))
    _download(data, 'GCF_000002.1', _record('A2', strain='S2', host='Sus scrofa'))
    _download(data, 'GCF_000003.1', _record('A3', strain='S3'))

    selected = genome.core_files(output_path, organism_name, filter_by_host=False)

    # The reference comes first; the rest follow the order the folder is listed in.
    assert selected[0] == organism_name
    assert sorted(selected[1:]) == ['GCF_000001', 'GCF_000002', 'GCF_000003']


def test_each_kept_genome_gets_its_protein_and_gff_inputs(reference, converter):
    output_path, organism_name, data = reference
    _download(data, 'GCF_000001.1', _record('A1', strain='S1', host='Homo sapiens'))

    genome.core_files(output_path, organism_name)

    conservation = _conservation(output_path, organism_name)
    faa = os.path.join(conservation, 'corecruncher_output', 'faa', 'GCF_000001.faa')
    proteins = {r.id: str(r.seq) for r in SeqIO.parse(faa, 'fasta')}
    assert proteins == {'A1_SYN_0001': SEQUENCES['SYN_0001'], 'A1_SYN_0002': SEQUENCES['SYN_0002']}
    gff_dir = os.path.join(conservation, 'roary_output', 'gff')
    assert sorted(os.listdir(gff_dir)) == ['GCF_000001.gff', f'{organism_name}.gff']
    assert os.path.isfile(os.path.join(conservation, 'corecruncher_output', 'faa', f'{organism_name}.faa'))


def test_the_ncbi_gff_is_used_when_the_converter_fails(reference, converter):
    output_path, organism_name, data = reference
    converter['fail'] = True
    _download(data, 'GCF_000001.1', _record('A1', strain='S1', host='Homo sapiens'), gff=True)

    genome.core_files(output_path, organism_name)

    gff = os.path.join(_conservation(output_path, organism_name), 'roary_output', 'gff', 'GCF_000001.gff')
    assert _fasta_ids(gff)[0] == 'A1.1'
    assert 'A1_SYN_0002.p01' in _fasta_ids(gff)


def test_a_failed_converter_without_an_ncbi_gff_leaves_the_gff_missing(reference, converter):
    output_path, organism_name, data = reference
    converter['fail'] = True
    _download(data, 'GCF_000001.1', _record('A1', strain='S1', host='Homo sapiens'))

    genome.core_files(output_path, organism_name)

    conservation = _conservation(output_path, organism_name)
    assert not os.path.exists(os.path.join(conservation, 'roary_output', 'gff', 'GCF_000001.gff'))
    pending = genome.core_check_files(output_path, organism_name)
    assert pending == [os.path.join(conservation, 'roary_output', 'gff', 'GCF_000001.gff')]


def test_core_check_finds_nothing_pending_when_all_inputs_exist(reference, converter):
    output_path, organism_name, data = reference
    _download(data, 'GCF_000001.1', _record('A1', strain='S1', host='Homo sapiens'))
    genome.core_files(output_path, organism_name)
    calls = converter['count']

    assert genome.core_check_files(output_path, organism_name) == []
    assert converter['count'] == calls


def test_core_check_builds_the_inputs_when_no_genome_list_exists(reference, converter):
    output_path, organism_name, data = reference
    _download(data, 'GCF_000001.1', _record('A1', strain='S1', host='Homo sapiens'))

    assert genome.core_check_files(output_path, organism_name) == []
    assert converter['count'] == 1


def test_core_check_refuses_to_go_on_without_a_genome_list(reference, monkeypatch):
    output_path, organism_name, _ = reference
    monkeypatch.setattr(genome, 'core_files', lambda *a, **k: None)

    with pytest.raises(FileNotFoundError, match='No core genomes file'):
        genome.core_check_files(output_path, organism_name)


# ------------------------------------------------------------ NCBI download check

def test_accessions_without_their_genbank_or_gff_are_reported(reference):
    output_path, organism_name, data = reference
    report = [{'accession': 'GCF_1.1'}, {'accession': 'GCF_2.1'}, {'accession': 'GCF_3.1'}]
    (data / 'assembly_data_report.jsonl').write_text(''.join(json.dumps(r) + '\n' for r in report))
    for accession, names in (('GCF_1.1', ['genomic.gbff', 'genomic.gff']),
                             ('GCF_2.1', ['genomic.gbff'])):
        (data / accession).mkdir()
        for name in names:
            (data / accession / name).write_text('x')

    missing = genome.core_check_genomes_ncbi(output_path, organism_name)

    # Each accession once: GCF_3.1 lacks both files, but it is one genome to fetch.
    assert missing == ['GCF_2.1', 'GCF_3.1']


def test_a_download_without_its_assembly_report_names_the_file(reference):
    output_path, organism_name, data = reference

    with pytest.raises(FileNotFoundError, match='assembly_data_report.jsonl'):
        genome.core_check_genomes_ncbi(output_path, organism_name)


# ------------------------------------------------------------ cached core table

def test_a_cached_core_table_reports_its_size_and_genome_count(tmp_path, capsys):
    path = tmp_path / 'core.tsv'
    table = pd.DataFrame({'gene': GENES, 'core_roary': ['True', 'true', 'False', True, False]})
    table.to_csv(path, sep='\t', index=False)
    files.write_manifest(str(path), {'threshold': 99}, extra={'genomes_analyzed': 42})

    genome.report_core_table(table, 'core_roary', 'Roary', 99, str(path))

    out = capsys.readouterr().out
    assert '3 of 5 genes' in out
    assert 'over 42 genomes' in out


def test_a_cached_core_table_without_its_column_says_so(tmp_path, capsys):
    genome.report_core_table(pd.DataFrame({'gene': GENES}), 'core_roary', 'Roary', 99,
                             str(tmp_path / 'none.tsv'))

    assert 'column core_roary absent' in capsys.readouterr().out


# ------------------------------------------------------------ PSORTb

PSORTB = ('SeqID\tLocalization\tScore\n'
          'SYN_0001\tCytoplasmic\t9.97\n'
          'SYN_0002\tCytoplasmicMembrane\t10.0\n')


def _psortb(organism):
    output_path, organism_name = organism
    localization = os.path.join(output_path, organism_name, 'localization')
    path = os.path.join(localization, '20261111021226_psortb_gramneg.txt')
    with open(path, 'w') as handle:
        handle.write(PSORTB)
    return path


def test_psortb_output_is_read_into_the_gene_table(organism, monkeypatch):
    output_path, organism_name = organism
    path = _psortb(organism)
    files.write_manifest(path, {'gram_type': 'n'})
    monkeypatch.setattr(genome.programs, 'run_psort',
                        lambda *a, **k: pytest.fail('PSORTb must not run again'))

    table = genome.localization_prediction(output_path, organism_name, 'n').set_index('gene')

    assert table.loc['SYN_0001', 'psortb_localization'] == 'Cytoplasmic'
    assert table.loc['SYN_0002', 'psortb_localization'] == 'CytoplasmicMembrane'
    assert table.loc['SYN_0003', 'psortb_localization'] == 'Unknown'


def test_the_processed_localizations_are_reused(organism, monkeypatch):
    output_path, organism_name = organism
    files.write_manifest(_psortb(organism), {'gram_type': 'n'})
    genome.localization_prediction(output_path, organism_name, 'n')

    again = genome.localization_prediction(output_path, organism_name, 'n')

    assert again.loc['SYN_0002', 'psortb_localization'] == 'CytoplasmicMembrane'


def test_a_prediction_for_another_gram_type_is_refused(organism):
    output_path, organism_name = organism
    files.write_manifest(_psortb(organism), {'gram_type': 'n'})

    with pytest.raises(RuntimeError, match='Gram-negative, but psortb.gram_type is now p'):
        genome.localization_prediction(output_path, organism_name, 'p')


def test_an_unrecorded_gram_type_is_reused_with_a_warning(organism, capsys):
    output_path, organism_name = organism
    _psortb(organism)

    genome.localization_prediction(output_path, organism_name, 'n')

    assert 'does not record the gram type' in capsys.readouterr().out


def test_two_psortb_results_are_refused(organism):
    output_path, organism_name = organism
    first = _psortb(organism)
    with open(first.replace('20261111021226', '20261112000000'), 'w') as handle:
        handle.write(PSORTB)

    with pytest.raises(FileNotFoundError, match='Leave only one'):
        genome.localization_prediction(output_path, organism_name, 'n')


def test_psortb_is_run_and_its_gram_type_recorded(organism, monkeypatch):
    output_path, organism_name = organism

    def run_psort(faa, organism_type, out_dir, output_format='terse', container_engine='docker'):
        with open(os.path.join(out_dir, '20261111021226_psortb_grampos.txt'), 'w') as handle:
            handle.write(PSORTB)
    monkeypatch.setattr(genome.programs, 'run_psort', run_psort)

    genome.localization_prediction(output_path, organism_name, 'p')

    path = os.path.join(output_path, organism_name, 'localization', '20261111021226_psortb_grampos.txt')
    assert files.read_manifest(path)['parameters']['gram_type'] == 'p'


def test_an_unknown_gram_type_is_refused(organism):
    output_path, organism_name = organism

    with pytest.raises(ValueError):
        genome.localization_prediction(output_path, organism_name, 'x')


# ------------------------------------------------------------ annotation report

def test_the_annotation_report_lists_what_ncbi_recorded(tmp_path):
    item = {'accession': 'GCF_1.1', 'sourceDatabase': 'SOURCE_DATABASE_REFSEQ',
            'assemblyInfo': {'assemblyLevel': 'Complete Genome'},
            'annotationInfo': {'name': 'NCBI RefSeq', 'provider': 'NCBI RefSeq', 'pipeline': 'PGAP',
                               'softwareVersion': '6.6', 'releaseDate': '2024-01-01',
                               'stats': {'geneCounts': {'proteinCoding': 5900}}}}
    (tmp_path / 'assembly_data_report.jsonl').write_text(
        json.dumps(item) + '\n\n' + json.dumps({'accession': 'GCA_2.1'}) + '\n')
    destination = tmp_path / 'annotation.tsv'

    table = genome.conservation_annotation_report(str(tmp_path), str(destination))

    assert table['accession'].tolist() == ['GCF_1.1', 'GCA_2.1']
    first = table.iloc[0]
    assert (first['annotation_pipeline'], first['reported_protein_count']) == ('PGAP', 5900)
    assert pd.isna(table.iloc[1]['annotation_pipeline'])      # absent, not invented
    assert files.read_manifest(str(destination))['extra']['status'] == 'reported'


def test_without_a_report_the_annotation_table_is_empty_and_says_why(tmp_path):
    destination = tmp_path / 'annotation.tsv'

    table = genome.conservation_annotation_report(str(tmp_path), str(destination))

    assert table.empty
    assert list(table.columns)[0] == 'accession'
    assert files.read_manifest(str(destination))['extra']['status'] == 'metadata_unavailable'


# ------------------------------------------------------------ small file helpers

def test_a_list_round_trips_through_a_text_file(tmp_path):
    path = tmp_path / 'ids.txt'

    files.list_to_file(str(path), ['A', 2, 'C'])

    assert files.file_to_list(str(path)) == ['A', '2', 'C']


def test_reading_a_missing_list_names_the_file(tmp_path):
    with pytest.raises(FileNotFoundError):
        files.file_to_list(str(tmp_path / 'absent.txt'))


def test_jsonl_is_read_one_object_per_line(tmp_path):
    path = tmp_path / 'r.jsonl'
    path.write_text('{"a": 1}\n{"a": 2}\n')

    assert files.jsonl_to_dict(str(path)) == [{'a': 1}, {'a': 2}]
    assert files.jsonl_to_dict(str(tmp_path / 'absent.jsonl')) is None


def test_blank_lines_in_jsonl_are_not_records(tmp_path):
    path = tmp_path / 'r.jsonl'
    path.write_text('{"a": 1}\n\n{"a": 2}\n\n')

    assert files.jsonl_to_dict(str(path)) == [{'a': 1}, {'a': 2}]


def test_a_parquet_is_written_whole_or_not_at_all(tmp_path, monkeypatch):
    path = tmp_path / 't.parquet'
    files.atomic_write_dataframe_parquet(pd.DataFrame({'a': [1, 2]}), str(path))
    assert pd.read_parquet(path)['a'].tolist() == [1, 2]

    def broken(self, *args, **kwargs):
        raise OSError('disk full')
    monkeypatch.setattr(pd.DataFrame, 'to_parquet', broken)

    with pytest.raises(OSError, match='disk full'):
        files.atomic_write_dataframe_parquet(pd.DataFrame({'a': [3]}), str(path))

    monkeypatch.undo()
    assert pd.read_parquet(path)['a'].tolist() == [1, 2]
    assert os.listdir(tmp_path) == ['t.parquet']
