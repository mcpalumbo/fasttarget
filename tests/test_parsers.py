"""Parsers on minimal inputs, including the boundaries.

The twenty-protein case exercises one point in each parameter space. These tests
pin the edges: a value exactly on the cutoff, no hits at all, a single genome,
and a threshold change over a cached table.
"""

import os

import pandas as pd
import pytest

from conftest import GENES, write_blast_output, write_corecruncher_inputs, write_roary_inputs
from ftscripts import essentiality, files, genome, offtargets


def _deg_blast(output_path, organism_name, rows):
    write_blast_output(
        os.path.join(output_path, organism_name, 'essentiality', 'deg_blast.tsv'), rows
    )


def _true_genes(table, column):
    return sorted(table.loc[table[column].astype(str).str.lower() == 'true', 'gene'])


# --------------------------------------------------------------------------- DEG

def test_deg_keeps_only_hits_above_both_cutoffs(organism):
    output_path, organism_name = organism
    _deg_blast(output_path, organism_name, [
        (GENES[0], 'DEG_1', 80.0, 90),   # passes both
        (GENES[1], 'DEG_2', 80.0, 10),   # coverage too low
        (GENES[2], 'DEG_3', 20.0, 90),   # identity too low
    ])

    table = essentiality.deg_parse(output_path, organism_name, 50, 70)
    assert _true_genes(table, 'hit_in_deg') == [GENES[0]]


def test_deg_cutoffs_are_strict_so_a_value_on_the_boundary_is_excluded(organism):
    """The filter is '>' and not '>=', which only a boundary case reveals."""
    output_path, organism_name = organism
    _deg_blast(output_path, organism_name, [
        (GENES[0], 'DEG_1', 50.0, 71),   # identity exactly at the cutoff
        (GENES[1], 'DEG_2', 51.0, 70),   # coverage exactly at the cutoff
        (GENES[2], 'DEG_3', 51.0, 71),   # above both
    ])

    table = essentiality.deg_parse(output_path, organism_name, 50, 70)
    assert _true_genes(table, 'hit_in_deg') == [GENES[2]]


def test_deg_with_no_passing_hit_reports_every_gene_false(organism):
    output_path, organism_name = organism
    _deg_blast(output_path, organism_name, [(GENES[0], 'DEG_1', 10.0, 10)])

    table = essentiality.deg_parse(output_path, organism_name, 50, 70)
    assert _true_genes(table, 'hit_in_deg') == []
    assert len(table) == len(GENES), 'every gene must still have a row'


def test_deg_table_is_rebuilt_when_a_filter_changes(organism):
    output_path, organism_name = organism
    _deg_blast(output_path, organism_name, [
        (GENES[0], 'DEG_1', 95.0, 90),
        (GENES[1], 'DEG_2', 60.0, 90),
    ])

    strict = essentiality.deg_parse(output_path, organism_name, 90, 70)
    assert _true_genes(strict, 'hit_in_deg') == [GENES[0]]

    # Same output file, looser identity: the cached table would be wrong.
    relaxed = essentiality.deg_parse(output_path, organism_name, 50, 70)
    assert _true_genes(relaxed, 'hit_in_deg') == [GENES[0], GENES[1]]

    back = essentiality.deg_parse(output_path, organism_name, 90, 70)
    assert _true_genes(back, 'hit_in_deg') == [GENES[0]]


def test_deg_missing_blast_input_raises_naming_the_file(organism):
    output_path, organism_name = organism
    with pytest.raises(FileNotFoundError) as error:
        essentiality.deg_parse(output_path, organism_name, 50, 70)
    assert 'deg_blast.tsv' in str(error.value)


# ------------------------------------------------------------------------- Roary

def test_roary_core_is_the_genes_above_the_frequency_threshold(organism):
    output_path, organism_name = organism
    write_roary_inputs(output_path, organism_name, {
        GENES[0]: 10, GENES[1]: 10, GENES[2]: 9, GENES[3]: 5, GENES[4]: 1,
    }, genomes=10)

    table = genome.roary_output(output_path, organism_name, core_threshold=0.99)
    assert _true_genes(table, 'core_roary') == [GENES[0], GENES[1]]


def test_roary_threshold_boundary_is_inclusive(organism):
    """The comparison is '>=', so a gene exactly at the threshold is core."""
    output_path, organism_name = organism
    write_roary_inputs(output_path, organism_name, {
        GENES[0]: 10, GENES[1]: 9, GENES[2]: 8,
    }, genomes=10)

    table = genome.roary_output(output_path, organism_name, core_threshold=0.9)
    assert _true_genes(table, 'core_roary') == [GENES[0], GENES[1]]


def test_roary_table_is_rebuilt_when_the_threshold_changes(organism):
    output_path, organism_name = organism
    write_roary_inputs(output_path, organism_name, {
        GENES[0]: 10, GENES[1]: 6, GENES[2]: 2,
    }, genomes=10)

    strict = genome.roary_output(output_path, organism_name, core_threshold=0.99)
    assert _true_genes(strict, 'core_roary') == [GENES[0]]

    relaxed = genome.roary_output(output_path, organism_name, core_threshold=0.5)
    assert _true_genes(relaxed, 'core_roary') == [GENES[0], GENES[1]]


def test_roary_single_genome_makes_every_gene_core(organism):
    """With one genome every reference gene is in 100% of the cohort."""
    output_path, organism_name = organism
    write_roary_inputs(output_path, organism_name, {}, genomes=1)

    table = genome.roary_output(output_path, organism_name, core_threshold=0.99)
    assert _true_genes(table, 'core_roary') == sorted(GENES)


def test_roary_missing_results_raises_instead_of_returning_an_unbound_name(organism):
    output_path, organism_name = organism
    with pytest.raises(FileNotFoundError):
        genome.roary_output(output_path, organism_name, core_threshold=0.99)


def test_a_cohort_that_does_not_match_the_prepared_genomes_is_refused(organism):
    """
    The denominator comes from the sample columns, so they have to be the genomes
    that were actually prepared: a GFF missing from the cohort would otherwise
    change the core genome without changing the reported threshold.
    """
    output_path, organism_name = organism
    write_roary_inputs(output_path, organism_name, {GENES[0]: 10}, genomes=10)
    gff_dir = os.path.join(output_path, organism_name, 'conservation', 'roary_output', 'gff')

    os.remove(os.path.join(gff_dir, 'genome_05.gff'))

    with pytest.raises(ValueError, match='prepared GFF cohort'):
        genome.roary_output(output_path, organism_name, core_threshold=0.99)


def test_a_cohort_without_the_reference_is_refused(organism):
    output_path, organism_name = organism
    write_roary_inputs(output_path, organism_name, {GENES[0]: 10}, genomes=10)
    gff_dir = os.path.join(output_path, organism_name, 'conservation', 'roary_output', 'gff')

    os.remove(os.path.join(gff_dir, f'{organism_name}.gff'))

    with pytest.raises(ValueError, match='prepared GFF cohort'):
        genome.roary_output(output_path, organism_name, core_threshold=0.99)


def test_an_unrecognised_presence_absence_schema_is_refused(organism):
    """A changed Roary output format must stop the parse, not be guessed at."""
    output_path, organism_name = organism
    write_roary_inputs(output_path, organism_name, {GENES[0]: 10}, genomes=10)
    csv_path = os.path.join(output_path, organism_name, 'conservation',
                            'roary_output', 'results', 'gene_presence_absence.csv')
    with open(csv_path, 'w') as handle:
        handle.write(f'"No. isolates","{organism_name}"\n10,"{GENES[0]}"\n')

    with pytest.raises(ValueError, match='schema'):
        genome.roary_output(output_path, organism_name, core_threshold=0.99)


def test_isolate_counts_must_agree_with_the_presence_cells(organism):
    """
    'No. isolates' is the number the threshold is applied to, so a value that
    disagrees with the row's own cells cannot be trusted.
    """
    output_path, organism_name = organism
    write_roary_inputs(output_path, organism_name, {GENES[0]: 3}, genomes=10)
    csv_path = os.path.join(output_path, organism_name, 'conservation',
                            'roary_output', 'results', 'gene_presence_absence.csv')

    import csv as csv_module
    with open(csv_path, newline='') as handle:
        rows = list(csv_module.reader(handle))
    rows[1][3] = '10'          # claim ten isolates while only three cells are filled
    with open(csv_path, 'w', newline='') as handle:
        csv_module.writer(handle).writerows(rows)

    with pytest.raises(ValueError, match='disagree'):
        genome.roary_output(output_path, organism_name, core_threshold=0.99)


# ------------------------------------------------------------------ CoreCruncher

def test_corecruncher_core_comes_from_the_reference_entries(organism):
    output_path, organism_name = organism
    write_corecruncher_inputs(output_path, organism_name, [GENES[0], GENES[2]])

    table = genome.corecruncher_output(output_path, organism_name, core_threshold=99)
    assert _true_genes(table, 'core_corecruncher') == [GENES[0], GENES[2]]


def test_corecruncher_missing_input_raises_instead_of_declaring_no_core(organism):
    """
    A missing families_core.txt used to produce a table saying nothing is core,
    which is wrong data rather than a failure.
    """
    output_path, organism_name = organism
    os.makedirs(os.path.join(
        output_path, organism_name, 'conservation', 'corecruncher_output'
    ), exist_ok=True)

    with pytest.raises(FileNotFoundError) as error:
        genome.corecruncher_output(output_path, organism_name, core_threshold=99)
    assert 'families_core.txt' in str(error.value)


def test_corecruncher_empty_core_is_a_valid_result(organism):
    output_path, organism_name = organism
    write_corecruncher_inputs(output_path, organism_name, [])
    families = os.path.join(
        output_path, organism_name, 'conservation', 'corecruncher_output', 'families_core.txt'
    )
    with open(families, 'w') as handle:
        handle.write('genome_01.faa&genome_01_x\tgenome_02.faa&genome_02_x\n')

    table = genome.corecruncher_output(output_path, organism_name, core_threshold=99)
    assert _true_genes(table, 'core_corecruncher') == []
    assert len(table) == len(GENES)


# ------------------------------------------------------------- genetic code


def _set_genetic_code(output_path, organism_name, table, qualifier='transl_table'):
    """Declare a genetic code on every CDS of the organism's own GenBank file."""
    from Bio import SeqIO

    path = os.path.join(output_path, organism_name, 'genome', f'{organism_name}.gbk')
    records = list(SeqIO.parse(path, 'genbank'))
    for record in records:
        for feature in record.features:
            if feature.type == 'CDS':
                feature.qualifiers[qualifier] = [str(table)]
    with open(path, 'w') as handle:
        SeqIO.write(records, handle, 'genbank')
    return path


def test_the_genetic_code_is_read_from_the_organism_genbank(organism):
    output_path, organism_name = organism
    path = os.path.join(output_path, organism_name, 'genome', f'{organism_name}.gbk')

    # No qualifier: the NCBI default for bacteria.
    assert genome.gbk_translation_table(path) == 11

    _set_genetic_code(output_path, organism_name, 4)
    assert genome.gbk_translation_table(path) == 4


def test_the_other_spelling_of_the_qualifier_is_read_too(organism):
    """
    transl_table is the INSDC name, but some genome portals write translation_table
    and Biopython reports whichever the file used. The PA14 GenBank from
    pseudomonas.com declares translation_table=11 on all 5894 of its CDS, so reading
    only the INSDC name treats a file that states its code as one that states nothing.
    """
    output_path, organism_name = organism
    path = _set_genetic_code(output_path, organism_name, 4, qualifier='translation_table')
    assert genome.gbk_translation_table(path, default=None) == 4


def _run_roary_recording_kwargs(output_path, organism_name, monkeypatch):
    """Run the core step with Roary stubbed, and return what it was called with."""
    from ftscripts import programs

    genes_csv = os.path.join(output_path, organism_name, 'conservation', 'roary_output',
                             'results', 'gene_presence_absence.csv')
    if os.path.exists(genes_csv):
        os.remove(genes_csv)
    for stale in (f'{genes_csv}.manifest.json',):
        if os.path.exists(stale):
            os.remove(stale)
    recorded = {}

    def fake_run_roary(*args, **kwargs):
        recorded.update(kwargs)
        os.makedirs(os.path.dirname(genes_csv), exist_ok=True)
        with open(genes_csv, 'w') as handle:
            handle.write('Gene\n')

    monkeypatch.setattr(programs, 'run_roary', fake_run_roary)
    genome.core_genome_programs(output_path, organism_name, core_threshold=99, identity=95,
                                cpus=1, program_list=['roary'])
    return recorded


def test_a_deduced_genetic_code_says_it_was_deduced(organism, capsys, monkeypatch):
    """
    transl_table is optional and some sources write none (the PA14 GenBank from
    pseudomonas.com declares its code under another name, and others declare nothing).
    The code then comes from the annotated translations, and the log says so: which of
    the three routes was taken is what tells the reader how much to trust the number.
    """
    output_path, organism_name = organism
    write_roary_inputs(output_path, organism_name, {GENES[0]: 10}, genomes=10)
    path = os.path.join(output_path, organism_name, 'genome', f'{organism_name}.gbk')
    assert genome.gbk_translation_table(path, default=None) is None, 'fixture declares none'

    recorded = _run_roary_recording_kwargs(output_path, organism_name, monkeypatch)

    assert recorded['translation_table'] == 11
    printed = capsys.readouterr().out
    assert 'declares no genetic code' in printed
    assert 'annotated translations give 11' in printed


def test_a_genome_that_can_neither_declare_nor_show_its_code_says_it_assumed(
        organism, capsys, monkeypatch):
    """
    No qualifier and no translations: 11 is right for a bacterium, but when it is wrong
    the only symptom is genes quietly missing from the core genome, so it is stated.
    """
    from Bio import SeqIO

    output_path, organism_name = organism
    write_roary_inputs(output_path, organism_name, {GENES[0]: 10}, genomes=10)
    path = os.path.join(output_path, organism_name, 'genome', f'{organism_name}.gbk')
    records = list(SeqIO.parse(path, 'genbank'))
    for record in records:
        for feature in record.features:
            feature.qualifiers.pop('translation', None)
    with open(path, 'w') as handle:
        SeqIO.write(records, handle, 'genbank')

    recorded = _run_roary_recording_kwargs(output_path, organism_name, monkeypatch)

    assert recorded['translation_table'] == 11
    assert 'neither declares a genetic code nor carries translations' in capsys.readouterr().out


def test_a_stray_qualifier_does_not_decide_the_genetic_code(organism):
    """One CDS annotated differently (readthrough, a misannotation) is not the genome."""
    from Bio import SeqIO

    output_path, organism_name = organism
    path = _set_genetic_code(output_path, organism_name, 4)
    records = list(SeqIO.parse(path, 'genbank'))
    cds = [f for f in records[0].features if f.type == 'CDS']
    cds[0].qualifiers['transl_table'] = ['11']
    with open(path, 'w') as handle:
        SeqIO.write(records, handle, 'genbank')

    assert genome.gbk_translation_table(path) == 4


def test_roary_is_run_with_the_organism_genetic_code(organism, monkeypatch):
    """
    Roary and Panaroo translate every CDS with table 11 unless told otherwise, and
    drop the ones that then read as truncated. For a genome that uses table 4 that is
    most of them, so the core genome comes out of whichever genes have no TGA.
    """
    from ftscripts import programs

    output_path, organism_name = organism
    write_roary_inputs(output_path, organism_name, {GENES[0]: 10}, genomes=10)
    _set_genetic_code(output_path, organism_name, 4)

    genes_csv = os.path.join(output_path, organism_name, 'conservation', 'roary_output',
                             'results', 'gene_presence_absence.csv')
    os.remove(genes_csv)

    recorded = {}

    def fake_run_roary(*args, **kwargs):
        recorded.update(kwargs)
        os.makedirs(os.path.dirname(genes_csv), exist_ok=True)
        with open(genes_csv, 'w') as handle:
            handle.write('Gene\n')

    monkeypatch.setattr(programs, 'run_roary', fake_run_roary)
    genome.core_genome_programs(output_path, organism_name, core_threshold=99, identity=95,
                                cpus=1, program_list=['roary'])

    assert recorded['translation_table'] == 4


def test_a_core_run_made_under_another_genetic_code_is_not_reused(organism):
    """
    The clustering depends on the code, so a run made before the code was passed is
    not the run the current parameters describe.
    """
    output_path, organism_name = organism
    write_roary_inputs(output_path, organism_name, {GENES[0]: 10}, genomes=10)
    _set_genetic_code(output_path, organism_name, 4)

    genes_csv = os.path.join(output_path, organism_name, 'conservation', 'roary_output',
                             'results', 'gene_presence_absence.csv')
    gff_dir = os.path.join(output_path, organism_name, 'conservation', 'roary_output', 'gff')
    names = sorted(os.listdir(gff_dir))
    files.write_manifest(genes_csv, {
        'min_core_freq': 99, 'min_identity': 95, 'translation_table': 11,
        'genome_count': len(names),
        'genome_set': files.fileset_fingerprint([os.path.join(gff_dir, n) for n in names]),
    })

    with pytest.raises(RuntimeError) as error:
        genome.core_genome_programs(output_path, organism_name, core_threshold=99, identity=95,
                                    cpus=1, program_list=['roary'])
    assert 'translation_table 11 -> 4' in str(error.value)
    assert os.path.exists(genes_csv), 'an expensive output must never be deleted'


# ------------------------------------------------------- expensive-run refusals

def test_changed_core_parameters_refuse_to_reuse_an_expensive_run(organism):
    output_path, organism_name = organism
    write_roary_inputs(output_path, organism_name, {GENES[0]: 10}, genomes=10)
    write_corecruncher_inputs(output_path, organism_name, [GENES[0]])

    genes_csv = os.path.join(
        output_path, organism_name, 'conservation', 'roary_output', 'results',
        'gene_presence_absence.csv'
    )
    gff_dir = os.path.join(output_path, organism_name, 'conservation', 'roary_output', 'gff')
    recorded = {
        'min_core_freq': 99, 'min_identity': 95,
        'genome_count': len(os.listdir(gff_dir)),
        'genome_set': files.fileset_fingerprint(
            [os.path.join(gff_dir, name) for name in os.listdir(gff_dir)]
        ),
    }
    files.write_manifest(genes_csv, recorded)

    with pytest.raises(RuntimeError) as error:
        genome.core_genome_programs(output_path, organism_name, core_threshold=99, identity=90,
                                    cpus=1, program_list=['roary'])
    assert 'min_identity 95 -> 90' in str(error.value)
    assert os.path.exists(genes_csv), 'an expensive output must never be deleted'


def test_a_changed_genome_set_refuses_and_names_the_accession_file(organism):
    output_path, organism_name = organism
    write_roary_inputs(output_path, organism_name, {GENES[0]: 10}, genomes=10)

    genes_csv = os.path.join(
        output_path, organism_name, 'conservation', 'roary_output', 'results',
        'gene_presence_absence.csv'
    )
    files.write_manifest(genes_csv, {
        'min_core_freq': 99, 'min_identity': 95,
        'genome_count': 7, 'genome_set': 'deadbeefcafe',
    })

    with pytest.raises(RuntimeError) as error:
        genome.core_genome_programs(output_path, organism_name, core_threshold=99, identity=95,
                                    cpus=1, program_list=['roary'])
    message = str(error.value)
    assert 'genome_set' in message
    assert 'accession_file' in message


def test_an_unrecorded_parameter_warns_and_reuses(organism, capsys):
    """An output from an older version has unknown parameters, not wrong ones."""
    output_path, organism_name = organism
    write_roary_inputs(output_path, organism_name, {GENES[0]: 10}, genomes=10)

    genes_csv = os.path.join(
        output_path, organism_name, 'conservation', 'roary_output', 'results',
        'gene_presence_absence.csv'
    )
    files.write_manifest(genes_csv, {'min_core_freq': 99, 'min_identity': 95})

    genome.core_genome_programs(output_path, organism_name, core_threshold=99, identity=95,
                                cpus=1, program_list=['roary'])
    captured = capsys.readouterr().out
    assert 'genome_count' in captured and 'unknown' in captured
    assert os.path.exists(genes_csv)


# ------------------------------------------------------------- human offtarget

def _human_blast(output_path, organism_name, rows):
    """rows: (qseqid, sseqid, pident, evalue, bitscore, qcov)."""
    path = os.path.join(output_path, organism_name, 'offtarget', 'human_offtarget_blast.tsv')
    os.makedirs(os.path.dirname(path), exist_ok=True)
    with open(path, 'w') as handle:
        for qseqid, sseqid, pident, evalue, bitscore, qcov in rows:
            handle.write('\t'.join(str(value) for value in [
                qseqid, sseqid, pident, 100, 0, 0, 1, 100, 1, 100,
                evalue, bitscore, qcov, qcov]) + '\n')


def test_human_offtarget_reports_the_most_significant_hit_not_the_most_identical(organism):
    """A short high-identity HSP against a fragment must not hide the real homologue."""
    output_path, organism_name = organism
    _human_blast(output_path, organism_name, [
        (GENES[0], 'FRAGMENT', 81.8, '1.19e-10', 58.9, 8),
        (GENES[0], 'TUFM', 55.9, '1.38e-169', 483.0, 99),
    ])

    table = offtargets.human_offtarget_parse(output_path, organism_name).set_index('gene')

    row = table.loc[GENES[0]]
    assert row['human_offtarget_subject'] == 'TUFM'
    assert float(row['human_offtarget']) == 55.9
    assert row['human_offtarget_qcovhsp'] == 99
    assert row['human_offtarget_evalue'] == 1.38e-169
    assert row['human_offtarget_bitscore'] == 483.0


def test_human_offtarget_ties_in_evalue_are_broken_by_bitscore(organism):
    output_path, organism_name = organism
    _human_blast(output_path, organism_name, [
        (GENES[0], 'LOW_BITS', 90.0, '0.0', 300.0, 50),
        (GENES[0], 'HIGH_BITS', 40.0, '0.0', 900.0, 95),
    ])

    table = offtargets.human_offtarget_parse(output_path, organism_name).set_index('gene')
    assert table.loc[GENES[0], 'human_offtarget_subject'] == 'HIGH_BITS'


def test_human_offtarget_ignores_hits_above_the_evalue_cutoff(organism):
    output_path, organism_name = organism
    _human_blast(output_path, organism_name, [
        (GENES[0], 'WEAK', 60.0, '1e-4', 40.0, 90),
        (GENES[1], 'BORDER', 60.0, '1e-5', 45.0, 90),
    ])

    table = offtargets.human_offtarget_parse(output_path, organism_name).set_index('gene')
    assert table.loc[GENES[0], 'human_offtarget'] == 'no_hit'
    assert table.loc[GENES[1], 'human_offtarget_subject'] == 'BORDER'
    assert table.loc[GENES[2], 'human_offtarget'] == 'no_hit'
