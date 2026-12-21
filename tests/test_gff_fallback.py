"""
The Python GFF converter used when the containerised one fails.

ref_genome_files tries bp_genbank2gff3 in a container first and falls back to this
converter on any failure, so for an installation without a working container engine
the fallback is the normal path, not the rare one. Its output then goes to Roary,
which drops a genome whose GFF it cannot read with only a warning.

The refusals carry the weight here. This converter cannot represent a compound
location or a fuzzy position, and both occur in genomes of real isolates: compound
locations in genes with programmed frameshifts and in transposases, fuzzy positions
in any gene running off the edge of a contig, which is most draft assemblies. It has
to say so and name the record, because the remedy is to use the container converter.
"""
import os

import pytest

from Bio.Seq import Seq
from Bio.SeqFeature import (BeforePosition, CompoundLocation, ExactPosition,
                            FeatureLocation, SeqFeature)
from Bio.SeqRecord import SeqRecord
from Bio import SeqIO

from ftscripts import genome


def _cds(start, end, locus, protein='MKKK', **qualifiers):
    qualifiers = {'locus_tag': [locus], 'translation': [protein], **qualifiers}
    return SeqFeature(FeatureLocation(start, end, strand=1), type='CDS',
                      qualifiers=qualifiers)


def _write(tmp_path, replicons, name='ref.gbk'):
    """A GenBank of (record id, features) pairs, long enough to hold its features."""
    records = []
    for record_id, features in replicons:
        length = max((int(f.location.end) for f in features), default=30)
        record = SeqRecord(Seq('ATG' + 'AAA' * (length // 3 + 2)), id=record_id,
                           name=record_id.split('.')[0], description=f'{record_id} test',
                           annotations={'molecule_type': 'DNA'}, features=list(features))
        records.append(record)
    path = os.path.join(tmp_path, name)
    SeqIO.write(records, path, 'genbank')
    return path


def _convert(tmp_path, replicons):
    """Run the fallback converter and return the path of the GFF it wrote."""
    gbk = _write(tmp_path, replicons)
    gff_dir = os.path.join(tmp_path, 'gff')
    os.makedirs(gff_dir, exist_ok=True)
    genome.gbk_to_gff3(gbk, gff_dir)
    return os.path.join(gff_dir, 'ref.gff')


def test_every_feature_seqid_has_a_sequence_in_the_fasta_section(tmp_path):
    """
    The invariant ref_genome_files enforces on the converted GFF, and the one Roary
    depends on: a feature whose seqid names no ##FASTA record yields no proteins,
    and Roary drops the genome for it with only a warning.
    """
    gff = _convert(tmp_path, [('NC_1.1', [_cds(0, 30, 'T_0001')])])
    genome.reconcile_gff_seqids(gff)
    assert genome._gff_orphan_seqids(gff) == []


def test_every_replicon_reaches_the_fasta_section(tmp_path):
    """A plasmid or second chromosome left out here loses all of its genes."""
    gff = _convert(tmp_path, [
        ('NC_1.1', [_cds(0, 30, 'T_0001')]),
        ('NC_2.1', [_cds(0, 30, 'T_0002')]),
    ])
    _, fasta_ids = genome._gff_seqids(gff)
    assert {'NC_1.1', 'NC_2.1'} <= set(fasta_ids)


def test_proteins_are_written_under_the_locus_tag(tmp_path):
    """
    id_to_locustag_gff maps Roary members back to loci through this name, accepting
    the BioPerl '.p01' protein suffix, so the fallback writes the same shape.
    """
    gff = _convert(tmp_path, [('NC_1.1', [_cds(0, 30, 'T_0001')])])
    _, fasta_ids = genome._gff_seqids(gff)
    assert 'T_0001.p01' in fasta_ids


def test_a_pseudogene_is_not_offered_as_a_coding_sequence(tmp_path):
    """A pseudogene has no product to cluster, so it is retyped before conversion."""
    pseudo = _cds(0, 30, 'T_0002', pseudo=[''])
    del pseudo.qualifiers['translation']
    gff = _convert(tmp_path, [('NC_1.1', [_cds(33, 63, 'T_0001'), pseudo])])
    body = open(gff).read().split('##FASTA')[0]
    assert 'pseudogene' in body


def test_a_compound_location_is_refused_and_names_the_record(tmp_path):
    """
    Programmed frameshifts and transposases carry join() locations. The message has
    to name the record and the remedy: these three refusals interpolated a name that
    is only bound later in the enclosing function, so raising them raised NameError
    instead, and the run failed without saying what was wrong with the genome.
    """
    feature = SeqFeature(CompoundLocation([FeatureLocation(0, 30, strand=1),
                                           FeatureLocation(33, 60, strand=1)]),
                         type='CDS', qualifiers={'locus_tag': ['T_0001'],
                                                 'translation': ['MKKK']})
    with pytest.raises(ValueError) as error:
        _convert(tmp_path, [('NC_1.1', [feature])])
    assert 'NC_1.1' in str(error.value)
    assert 'BioPerl' in str(error.value)


def test_a_fuzzy_position_is_refused_and_names_the_record(tmp_path):
    """A gene running off the end of a contig, which is most draft assemblies."""
    feature = SeqFeature(FeatureLocation(BeforePosition(0), ExactPosition(30), strand=1),
                         type='CDS', qualifiers={'locus_tag': ['T_0001'],
                                                 'translation': ['MKKK']})
    with pytest.raises(ValueError) as error:
        _convert(tmp_path, [('NC_1.1', [feature])])
    assert 'NC_1.1' in str(error.value)
    assert 'BioPerl' in str(error.value)


def test_an_invalid_codon_start_is_refused_and_names_the_record(tmp_path):
    """Only frames 1, 2 and 3 convert; anything else would shift the reading frame."""
    with pytest.raises(ValueError) as error:
        _convert(tmp_path, [('NC_1.1', [_cds(0, 30, 'T_0001', codon_start=['7'])])])
    assert 'NC_1.1' in str(error.value)
    assert 'codon_start' in str(error.value)
