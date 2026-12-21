"""
Which genome shapes the reference preparation accepts, and how it refuses the rest.

Every organism enters the pipeline through gbk_to_fasta, so whatever it accepts
silently becomes the gene universe of the whole run. The shapes here are the ones
real bacterial pathogens take and the test genomes of this repository do not:
several chromosomes (Vibrio, Burkholderia), a chromosome with plasmids (Borrelia),
and annotations with pseudogenes, which carry no /translation.

The refusals matter as much as the acceptances. A genome whose CDS carry no
locus_tag, or carry one twice, cannot be keyed by locus tag, and every downstream
module keys on it; failing here names the problem, while accepting it would scatter
the damage across modules that each see only part of it.
"""
import logging
import os

import pytest

from Bio.Seq import Seq
from Bio.SeqFeature import FeatureLocation, SeqFeature
from Bio.SeqRecord import SeqRecord
from Bio import SeqIO

from ftscripts import genome


# One codon per residue, so a protein round-trips through its nucleotides exactly.
_CODON = {'M': 'ATG', 'K': 'AAA', 'V': 'GTT', 'A': 'GCT', 'I': 'ATT',
          'L': 'TTA', 'Y': 'TAT', 'D': 'GAT', 'H': 'CAT', 'W': 'TGG'}


def _write_replicons(path, replicons):
    """
    A multi-record GenBank whose CDS translations correspond to their own nucleotides.

    :param replicons: Sequence of (record id, genes), one per replicon. Each gene is
        (locus_tag, protein) with locus_tag None to annotate no locus_tag at all, and
        protein None for a pseudogene, annotated with /pseudo and no /translation.
    """
    records = []
    for record_id, genes in replicons:
        sequence, features = '', []
        for locus, protein in genes:
            # Translating back is what the test asserts, so the nucleotides are built
            # from the protein rather than chosen independently.
            coding = ''.join(_CODON[residue] for residue in (protein or 'MKV'))
            # The stop codon sits inside the CDS coordinates, as NCBI writes them.
            body = coding + 'TAA'
            start = len(sequence)
            sequence += body
            qualifiers = {}
            if locus is not None:
                qualifiers['locus_tag'] = [locus]
            if protein is None:
                qualifiers['pseudo'] = ['']
            else:
                qualifiers['translation'] = [protein]
            features.append(SeqFeature(FeatureLocation(start, start + len(body), strand=1),
                                       type='CDS', qualifiers=qualifiers))
        records.append(SeqRecord(Seq(sequence), id=record_id, name=record_id.split('.')[0],
                                 description=f'{record_id} test replicon',
                                 annotations={'molecule_type': 'DNA'}, features=features))
    with open(path, 'w') as handle:
        SeqIO.write(records, handle, 'genbank')
    return str(path)


def _convert(tmp_path, replicons):
    """Run the conversion and return the parsed (fna ids, faa entries, ffn entries)."""
    gbk = _write_replicons(os.path.join(tmp_path, 'genome.gbk'), replicons)
    paths = {ext: os.path.join(tmp_path, f'genome.{ext}') for ext in ('fna', 'faa', 'ffn')}
    genome.gbk_to_fasta(gbk, output_file_fna=paths['fna'], output_file_faa=paths['faa'],
                        output_file_ffn=paths['ffn'])
    read = {ext: {record.id: str(record.seq)
                  for record in SeqIO.parse(paths[ext], 'fasta')} for ext in paths}
    return read['fna'], read['faa'], read['ffn']


def test_a_genome_of_several_chromosomes_keeps_every_chromosome_and_gene(tmp_path):
    """Vibrio and Burkholderia carry their core genes on more than one chromosome."""
    fna, faa, _ = _convert(tmp_path, [
        ('NC_1.1', [('T_0001', 'MKVAIL')]),
        ('NC_2.1', [('T_0002', 'MKVDHY')]),
    ])
    assert sorted(fna) == ['NC_1.1', 'NC_2.1']
    assert faa == {'T_0001': 'MKVAIL', 'T_0002': 'MKVDHY'}


def test_a_chromosome_with_plasmids_keeps_the_plasmid_genes(tmp_path):
    """Borrelia carries much of its annotation on plasmids, which are separate records."""
    fna, faa, _ = _convert(tmp_path, [
        ('NC_1.1', [('T_0001', 'MKVAIL')]),
        ('NC_p1.1', [('T_p001', 'MKVDHY')]),
        ('NC_p2.1', [('T_p002', 'MKVWWK')]),
    ])
    assert sorted(fna) == ['NC_1.1', 'NC_p1.1', 'NC_p2.1']
    assert sorted(faa) == ['T_0001', 'T_p001', 'T_p002']


def test_a_gene_is_extracted_from_its_own_replicon(tmp_path):
    """
    The nucleotides of a CDS come from the record the CDS is on. Extracting from the
    first record instead would silently give every later replicon the wrong sequence,
    at coordinates that are valid there, so nothing downstream would report an error.
    """
    _, faa, ffn = _convert(tmp_path, [
        ('NC_1.1', [('T_0001', 'MKVAIL')]),
        ('NC_2.1', [('T_0002', 'MKVDHY')]),
    ])
    for locus, protein in faa.items():
        # The CDS coordinates include the stop codon, so the translation ends in '*'.
        assert str(Seq(ffn[locus]).translate()) == protein + '*', locus


def test_pseudogenes_are_excluded_and_reported(tmp_path, caplog):
    """
    A pseudogene carries no /translation and cannot enter a protein search, but a
    genome quietly losing CDS is how a whole module comes back thin, so the count
    of what was dropped is logged.
    """
    with caplog.at_level(logging.WARNING):
        _, faa, _ = _convert(tmp_path, [
            ('NC_1.1', [('T_0001', 'MKVAIL'), ('T_0002', None), ('T_0003', None)]),
        ])
    assert sorted(faa) == ['T_0001']
    assert 'excluded 2 CDS without annotated translation' in caplog.text


def test_a_cds_without_a_locus_tag_is_refused(tmp_path):
    """Every downstream module keys on the locus tag, so there is nothing to key on."""
    with pytest.raises(ValueError) as error:
        _convert(tmp_path, [('NC_1.1', [('T_0001', 'MKVAIL'), (None, 'MKVDHY')])])
    assert 'locus_tag' in str(error.value)


def test_a_locus_tag_repeated_across_replicons_is_refused(tmp_path):
    """
    Two CDS under one locus tag collapse into one gene downstream, and which of the
    two survives depends on the order they were read in.
    """
    with pytest.raises(ValueError) as error:
        _convert(tmp_path, [
            ('NC_1.1', [('T_0001', 'MKVAIL')]),
            ('NC_2.1', [('T_0001', 'MKVDHY')]),
        ])
    assert 'Duplicate translated CDS locus_tag' in str(error.value)


def test_a_repeated_replicon_id_is_refused(tmp_path):
    """Comparator GFFs and Roary both address a replicon by this id."""
    with pytest.raises(ValueError) as error:
        _convert(tmp_path, [
            ('NC_1.1', [('T_0001', 'MKVAIL')]),
            ('NC_1.1', [('T_0002', 'MKVDHY')]),
        ])
    assert 'Duplicate GenBank record ID' in str(error.value)


def test_a_genome_whose_cds_are_all_pseudogenes_is_refused(tmp_path):
    """
    An empty proteome is not a run with no results, it is a run that cannot start,
    and every protein search downstream would report nothing found rather than fail.
    """
    with pytest.raises(ValueError) as error:
        _convert(tmp_path, [('NC_1.1', [('T_0001', None)])])
    assert 'No translated CDS available' in str(error.value)
