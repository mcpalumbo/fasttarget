"""What a UniProt entry becomes: the annotation dictionary behind Protein_name,
EC_number, Refseq_ProtID, AlphaFoldDB, PDB_id and Sequence.

Two functions parse the same XML, one entry at a time and in batches, and the
pipeline uses both. They have to agree, and they have to give the same answer on
every run: the ids used to go through a set, whose iteration order follows the
hash seed, so the chain and Refseq columns came out in a different order each
time the pipeline was run on the same data.
"""

import os
import subprocess
import sys
import xml.etree.ElementTree as ET

import pytest

from ftscripts import structures


REPO_ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
NS = 'http://uniprot.org/uniprot'

# Five ids, so a set's order matches the sorted one by chance alone once in 120.
REFSEQ_IDS = ['WP_003114015.1', 'NP_253457.1', 'NP_249012.1', 'YP_789123.1', 'NP_001001.2']


def _entry_xml(accession='P12345', version='7', dataset='Swiss-Prot', recommended='Shikimate kinase',
               submitted=None, loci=('PA14_00010', 'PA14_00011'), ec='2.7.1.71',
               refseq=(), alphafold=(), pdb=(), sequence='MKSTVLIGGM', reaction=True):
    """One <uniprot> document holding one <entry>, as the UniProt REST API returns it."""
    protein = ''
    if recommended:
        protein = f'<protein><recommendedName><fullName>{recommended}</fullName></recommendedName></protein>'
    elif submitted:
        protein = f'<protein><submittedName><fullName>{submitted}</fullName></submittedName></protein>'
    genes = ''.join(f'<name type="ordered locus">{locus}</name>' for locus in loci)
    if genes:
        genes = f'<gene>{genes}</gene>'
    comment = ''
    if ec is not None or reaction is False:
        inner = ''
        if reaction:
            reference = f'<dbReference type="EC" id="{ec}"/>' if ec is not None else ''
            inner = f'<reaction>{reference}</reaction>'
        comment = f'<comment type="catalytic activity">{inner}</comment>'
    references = ''.join(f'<dbReference type="RefSeq" id="{value}"/>' for value in refseq)
    references += ''.join(f'<dbReference type="AlphaFoldDB" id="{value}"/>' for value in alphafold)
    for identifier, properties in pdb:
        inner = ''.join(f'<property type="{key}" value="{value}"/>' for key, value in properties)
        references += f'<dbReference type="PDB" id="{identifier}">{inner}</dbReference>'
    sequence_element = f'<sequence length="{len(sequence)}">{sequence}</sequence>' if sequence else ''
    accession_element = f'<accession>{accession}</accession>' if accession else ''
    return (f'<uniprot xmlns="{NS}"><entry dataset="{dataset}" version="{version}">'
            f'{accession_element}{protein}{genes}{comment}{references}{sequence_element}'
            f'</entry></uniprot>')


def _parse_entry(xml):
    """The batch parser's input: the <entry> element itself."""
    return structures.parse_uniprot_entry_xml(ET.fromstring(xml).find(f'{{{NS}}}entry'))


def _parse_document(xml, monkeypatch, uniprot_id='P12345'):
    """The single-entry path, with the API call replaced by the same document."""
    monkeypatch.setattr(structures, 'fetch_uniprot_xml', lambda identifier: xml)
    return structures.uniprot_protein_annotations(uniprot_id)


# --- the fields -------------------------------------------------------------

def test_a_full_entry_gives_every_annotation():
    result = _parse_entry(_entry_xml(
        refseq=['NP_253457.1'], alphafold=['P12345'],
        pdb=[('3E59', [('method', 'X-ray'), ('resolution', '1.80 A'), ('chains', 'A/B=1-173')])]))
    assert result == {'P12345': {
        'Version': '7', 'Dataset': 'Swiss-Prot', 'Protein_name': 'Shikimate kinase',
        'Locus_tag': ['PA14_00010', 'PA14_00011'], 'EC_number': '2.7.1.71',
        'Refseq_ProtID': 'NP_253457.1', 'AlphaFoldDB': 'P12345',
        'PDB_id': [{'ID': '3E59', 'method': 'X-ray', 'resolution': '1.80 A', 'chains': 'A/B=1-173'}],
        'Sequence': 'MKSTVLIGGM'}}


def test_an_entry_with_nothing_but_an_accession_gives_nulls_not_errors():
    result = _parse_entry(_entry_xml(recommended=None, loci=(), ec=None, sequence=''))['P12345']
    assert result['Protein_name'] is None
    assert result['Locus_tag'] is None
    assert result['EC_number'] is None
    assert result['Refseq_ProtID'] is None
    assert result['AlphaFoldDB'] is None
    assert result['PDB_id'] is None
    assert result['Sequence'] is None


def test_a_submitted_name_is_used_when_there_is_no_recommended_one():
    """TrEMBL entries carry a submitted name only, and most of a bacterial proteome
    is TrEMBL."""
    result = _parse_entry(_entry_xml(recommended=None, submitted='Uncharacterized protein'))
    assert result['P12345']['Protein_name'] == 'Uncharacterized protein'


def test_an_entry_with_no_accession_is_not_parsed():
    assert _parse_entry(_entry_xml(accession=None)) is None


def test_malformed_xml_is_reported_as_no_annotation(monkeypatch):
    monkeypatch.setattr(structures, 'fetch_uniprot_xml', lambda identifier: '<uniprot>')
    assert structures.uniprot_protein_annotations('P12345') is None


def test_an_entry_for_another_protein_is_refused(monkeypatch):
    """The cache is keyed on the requested id, so taking the wrong entry would file
    one protein's annotations under another's locus."""
    assert _parse_document(_entry_xml(accession='Q99999'), monkeypatch, 'P12345') is None


# --- EC numbers -------------------------------------------------------------

def test_no_catalytic_activity_means_no_ec_number():
    assert _parse_entry(_entry_xml(ec=None))['P12345']['EC_number'] is None


def test_a_catalytic_activity_with_no_reaction_means_no_ec_number():
    assert _parse_entry(_entry_xml(reaction=False))['P12345']['EC_number'] is None


def test_a_reaction_with_no_ec_reference_means_no_ec_number():
    assert _parse_entry(_entry_xml(ec=None, reaction=True))['P12345']['EC_number'] is None


# --- the ids that used to come out in a random order ------------------------

def test_refseq_ids_come_out_sorted():
    """Set iteration follows the hash seed. Five ids in, and the dictionary that
    reaches the results table has to be the same on every run."""
    result = _parse_entry(_entry_xml(refseq=REFSEQ_IDS))
    assert result['P12345']['Refseq_ProtID'] == sorted(REFSEQ_IDS)


def test_a_repeated_refseq_id_is_counted_once():
    result = _parse_entry(_entry_xml(refseq=['NP_253457.1', 'NP_249012.1', 'NP_253457.1']))
    assert result['P12345']['Refseq_ProtID'] == ['NP_249012.1', 'NP_253457.1']


def test_a_single_refseq_id_is_the_id_itself_not_a_list_of_one():
    result = _parse_entry(_entry_xml(refseq=['NP_253457.1', 'NP_253457.1']))
    assert result['P12345']['Refseq_ProtID'] == 'NP_253457.1'


def test_the_same_entry_parses_the_same_way_under_a_different_hash_seed():
    """The regression itself: two runs of the pipeline on the same data wrote a
    different Refseq_ProtID, because the ids went through a set."""
    script = (
        'import xml.etree.ElementTree as ET, sys;'
        'sys.path.insert(0, %r);'
        'from ftscripts import structures;'
        'entry = ET.fromstring(sys.stdin.read()).find("{%s}entry");'
        'print(structures.parse_uniprot_entry_xml(entry)["P12345"]["Refseq_ProtID"])'
    ) % (REPO_ROOT, NS)
    xml = _entry_xml(refseq=REFSEQ_IDS)
    outputs = set()
    for seed in ('0', '1', '12345'):
        environment = dict(os.environ, PYTHONHASHSEED=seed)
        outputs.add(subprocess.run([sys.executable, '-c', script], input=xml, text=True,
                                   capture_output=True, check=True, env=environment).stdout)
    assert len(outputs) == 1, f'the parse depends on the hash seed: {outputs}'


def test_several_alphafold_models_give_one_id_and_never_a_list():
    """structure_id is built from this value and a file name is built from that, so a
    list here produced a model path no download could ever match."""
    result = _parse_entry(_entry_xml(alphafold=['P12345', 'P12345-2']))
    assert result['P12345']['AlphaFoldDB'] == 'P12345'


def test_an_alphafold_reference_with_no_id_is_skipped():
    xml = _entry_xml(alphafold=['P12345']).replace('<dbReference type="AlphaFoldDB" id="P12345"/>',
                                                   '<dbReference type="AlphaFoldDB"/>'
                                                   '<dbReference type="AlphaFoldDB" id="P12345"/>')
    assert _parse_entry(xml)['P12345']['AlphaFoldDB'] == 'P12345'


# --- PDB references ---------------------------------------------------------

def test_every_pdb_reference_keeps_its_properties():
    """The structure selection reads resolution and chains from here."""
    result = _parse_entry(_entry_xml(pdb=[
        ('3E59', [('method', 'X-ray'), ('resolution', '1.80 A'), ('chains', 'A=1-173')]),
        ('2QMW', [('method', 'NMR'), ('chains', 'A/B=1-173')])]))
    assert result['P12345']['PDB_id'] == [
        {'ID': '3E59', 'method': 'X-ray', 'resolution': '1.80 A', 'chains': 'A=1-173'},
        {'ID': '2QMW', 'method': 'NMR', 'chains': 'A/B=1-173'}]


def test_pdb_references_keep_the_order_uniprot_gave_them():
    identifiers = ['9ZZZ', '1ABC', '3E59']
    result = _parse_entry(_entry_xml(pdb=[(identifier, []) for identifier in identifiers]))
    assert [entry['ID'] for entry in result['P12345']['PDB_id']] == identifiers


# --- the two parsers --------------------------------------------------------

def test_both_parsers_read_the_same_entry_the_same_way(monkeypatch):
    """One protein is annotated through the single-entry call and the next through
    the batch call, and both fill the same columns."""
    xml = _entry_xml(refseq=REFSEQ_IDS, alphafold=['P12345', 'P12345-2'],
                     pdb=[('3E59', [('method', 'X-ray'), ('resolution', '1.80 A')])])
    assert _parse_document(xml, monkeypatch) == _parse_entry(xml)
