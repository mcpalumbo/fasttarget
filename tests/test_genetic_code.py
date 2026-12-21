"""
Which genetic code the core genome is clustered with.

Roary and Panaroo both translate every CDS before clustering and both default to
table 11. Under table 11 a CDS with an in-frame TGA reads as truncated and is
dropped, so a genome that uses table 4 (TGA is tryptophan) loses most of its genes
with nothing in the output to say so. The code is therefore taken from the genome:
declared on its CDS, else deduced from its annotated translations, else assumed.
"""
import os

import pytest

from Bio.Seq import Seq
from Bio.SeqFeature import FeatureLocation, SeqFeature
from Bio.SeqRecord import SeqRecord
from Bio import SeqIO

from ftscripts import genome


def _write_genome(path, genes, table=None, qualifier='transl_table', translations=True,
                  overrides=None):
    """
    A GenBank file whose CDS translations really correspond to its nucleotides.

    :param genes: Nucleotide strings, each a whole number of codons and no stop codon.
    :param table: Code the translations are made with, and declared when `qualifier` is set.
    :param qualifier: Name to declare the code under, or None to declare none.
    :param translations: False writes CDS with no /translation at all.
    :param overrides: {gene index: protein string} to annotate instead of the translation,
        for an annotation that disagrees with its own nucleotides.
    """
    overrides = overrides or {}
    sequence, features = '', []
    for index, coding in enumerate(genes):
        # The stop codon is inside the CDS coordinates, as NCBI writes them.
        body = coding + 'TAA'
        start = len(sequence)
        sequence += body
        qualifiers = {'locus_tag': [f'GENE_{index:04d}']}
        if translations:
            protein = overrides.get(index, str(Seq(coding).translate(table=table or 11)))
            qualifiers['translation'] = [protein]
        if qualifier:
            qualifiers[qualifier] = [str(table)]
        features.append(SeqFeature(FeatureLocation(start, start + len(body), strand=1),
                                   type='CDS', qualifiers=qualifiers))

    record = SeqRecord(Seq(sequence), id='SYN', name='SYN', annotations={'molecule_type': 'DNA'},
                       features=features)
    with open(path, 'w') as handle:
        SeqIO.write([record], handle, 'genbank')
    return str(path)


# Codons chosen so the only stop codon in frame is the one asked for.
PLAIN = 'ATG' + 'AAA GAT TTA GTT CAT' .replace(' ', '') * 4
WITH_TGA = 'ATG' + 'AAA TGA TTA GTT CAT'.replace(' ', '') * 4


def _plain(n):
    return [PLAIN] * n


def _with_tga(n):
    return [WITH_TGA] * n


# --------------------------------------------------------------- declared

def test_a_declared_code_is_used_as_declared(tmp_path):
    path = _write_genome(tmp_path / 'declared.gbk', _with_tga(5), table=4)
    assert genome.genome_translation_table(path) == (4, 'declared')


def test_either_spelling_of_the_qualifier_counts_as_declared(tmp_path):
    path = _write_genome(tmp_path / 'portal.gbk', _with_tga(5), table=4,
                         qualifier='translation_table')
    assert genome.genome_translation_table(path) == (4, 'declared')


def test_what_the_file_declares_wins_over_what_its_translations_show(tmp_path):
    """
    The file's own statement is the answer. Deduction is for files that make none, not
    a second opinion on the ones that do.
    """
    path = _write_genome(tmp_path / 'disagree.gbk', _plain(5), table=11)
    assert genome.infer_translation_table_from_annotations(path) == 11
    assert genome.genome_translation_table(path) == (11, 'declared')


# ---------------------------------------------------------------- deduced

def test_the_code_is_deduced_from_the_translations(tmp_path):
    path = _write_genome(tmp_path / 'mollicute.gbk', _with_tga(20), table=4, qualifier=None)
    assert genome.genome_translation_table(path) == (4, 'inferred')


def test_a_genome_with_no_reassigned_stop_is_eleven(tmp_path):
    path = _write_genome(tmp_path / 'ordinary.gbk', _plain(20), table=11, qualifier=None)
    assert genome.genome_translation_table(path) == (11, 'inferred')


def test_table_twenty_five_is_told_apart_from_table_four(tmp_path):
    """Both read TGA through; 4 calls it tryptophan and 25 glycine."""
    four = _write_genome(tmp_path / 'four.gbk', _with_tga(20), table=4, qualifier=None)
    twenty_five = _write_genome(tmp_path / 'twentyfive.gbk', _with_tga(20), table=25,
                                qualifier=None)
    assert genome.genome_translation_table(four) == (4, 'inferred')
    assert genome.genome_translation_table(twenty_five) == (25, 'inferred')


def test_one_readthrough_does_not_make_a_genome_table_four(tmp_path):
    """
    A selenoprotein reads through TGA in a genome that is otherwise table 11 (E. coli
    has three of about 4300 genes). One CDS is not a genetic code.
    """
    genes = _plain(39) + _with_tga(1)
    path = _write_genome(tmp_path / 'selenoprotein.gbk', genes, table=4, qualifier=None)
    assert genome.genome_translation_table(path) == (11, 'inferred')


def test_a_cds_that_does_not_match_its_protein_is_skipped_not_guessed_at(tmp_path):
    """
    A protein that is not a codon-for-codon translation of its own CDS (a partial gene,
    a frameshift, an annotation written against a different sequence) cannot say which
    residue a codon stands for. Reading it anyway lets half a genome of unverifiable
    annotations outvote the half that can be checked: here twenty genes that do line up
    show no reassigned stop, and twenty whose proteins are truncated would, if believed,
    turn the genome into table 4.
    """
    truncated = str(Seq(WITH_TGA).translate(table=4))[:5]
    genes = _plain(20) + _with_tga(20)
    overrides = {index: truncated for index in range(20, 40)}
    path = _write_genome(tmp_path / 'partial.gbk', genes, table=4, qualifier=None,
                         overrides=overrides)
    assert genome.genome_translation_table(path) == (11, 'inferred')


def test_a_whole_genome_of_truncated_annotations_deduces_nothing(tmp_path):
    """With nothing that lines up there is no evidence either way, so 11 is assumed."""
    truncated = str(Seq(WITH_TGA).translate(table=4))[:5]
    path = _write_genome(tmp_path / 'all_partial.gbk', _with_tga(20), table=4, qualifier=None,
                         overrides={index: truncated for index in range(20)})
    assert genome.infer_translation_table_from_annotations(path) is None
    assert genome.genome_translation_table(path) == (11, 'assumed')


# ---------------------------------------------------------------- assumed

def test_without_translations_there_is_nothing_to_deduce_from(tmp_path):
    path = _write_genome(tmp_path / 'bare.gbk', _with_tga(20), table=4, qualifier=None,
                         translations=False)
    assert genome.genome_translation_table(path) == (11, 'assumed')
    assert genome.infer_translation_table_from_annotations(path) is None


def test_a_genome_with_no_cds_at_all_is_assumed(tmp_path):
    path = _write_genome(tmp_path / 'empty.gbk', [], qualifier=None)
    assert genome.genome_translation_table(path) == (11, 'assumed')


# ------------------------------------------------- against a real genome

TEST_GENOME = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))),
                           'organism', 'test', 'test.gbk')


@pytest.mark.skipif(not os.path.exists(TEST_GENOME), reason='organism/test/test.gbk not checked out')
def test_the_deduction_recovers_the_code_the_real_test_genome_declares(tmp_path):
    """
    The repository's own test genome is Mycoplasmoides pneumoniae, which declares
    transl_table=4 on all twenty of its CDS. Stripping the qualifier leaves a file
    that states no code but carries real translations, which is the case the deduction
    exists for: it has to come back with 4, from the genome rather than from a fixture
    built to say so.
    """
    assert genome.genome_translation_table(TEST_GENOME) == (4, 'declared')

    records = list(SeqIO.parse(TEST_GENOME, 'genbank'))
    stripped = 0
    for record in records:
        for feature in record.features:
            if feature.type != 'CDS':
                continue
            for name in ('transl_table', 'translation_table'):
                if feature.qualifiers.pop(name, None) is not None:
                    stripped += 1
    assert stripped, 'the genome should declare a code to strip'

    undeclared = tmp_path / 'undeclared.gbk'
    with open(undeclared, 'w') as handle:
        SeqIO.write(records, handle, 'genbank')

    assert genome.genome_translation_table(str(undeclared)) == (4, 'inferred')
