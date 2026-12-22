"""The steps the Nextflow pipeline runs as separate jobs (fasttarget.py --step).

The Nextflow pipeline calls the same functions as fasttarget.py main(), split so
the slow parts run in parallel. These tests check the pieces that exist only for
that split: the FASTA chunks a BLAST search is cut into and put back from, the
shards of a microbiome catalogue, which genes get a GPU ColabFold job, the order
the structure stage runs its per-gene steps in, and the files a step leaves for
the jobs after it and for the final merge.
"""

import json
import os

import pandas as pd
import pytest

import configuration
import fasttarget
from conftest import GENES, SEQUENCES
from ftscripts import files, offtargets, programs, structures


@pytest.fixture(autouse=True)
def _clean_failures():
    fasttarget.reset_failed_steps()
    yield
    fasttarget.reset_failed_steps()


def _config(organism_name, **sections):
    config = {'organism': {'name': organism_name, 'tax_id': 287, 'strain_taxid': 208964,
                           'gbk_file': 'genome.gbk'}, 'cpus': 2}
    config.update(sections)
    return configuration.Config(config)


def _ctx(organism, **sections):
    output_path, organism_name = organism
    return fasttarget.StepContext(_config(organism_name, **sections), '/db', output_path, 2,
                                  sequences_per_chunk=2)


# ------------------------------------------------------------ BLAST chunks

def test_the_chunks_hold_every_record_once_in_order(organism, tmp_path):
    output_path, organism_name = organism
    proteome = os.path.join(output_path, organism_name, 'genome', f'{organism_name}.faa')

    chunks = programs.split_fasta(proteome, str(tmp_path / 'chunks'), 2)

    assert [os.path.basename(chunk) for chunk in chunks] == ['chunk_0000.faa', 'chunk_0001.faa', 'chunk_0002.faa']
    assert ''.join(open(chunk).read() for chunk in chunks) == open(proteome).read()


def test_a_new_split_removes_the_chunks_of_an_older_one(organism, tmp_path):
    output_path, organism_name = organism
    proteome = os.path.join(output_path, organism_name, 'genome', f'{organism_name}.faa')
    programs.split_fasta(proteome, str(tmp_path / 'chunks'), 1)

    chunks = programs.split_fasta(proteome, str(tmp_path / 'chunks'), 5)

    assert sorted(os.listdir(tmp_path / 'chunks')) == ['chunk_0000.faa']
    assert len(chunks) == 1


def test_joined_chunks_are_their_outputs_in_chunk_order(tmp_path):
    outputs = []
    for number, text in enumerate(['a\t1\n', '', 'b\t2\nc\t3\n']):
        path = tmp_path / f'chunk_{number}.tsv'
        path.write_text(text)
        files.mark_complete(str(path))
        outputs.append(str(path))

    programs.join_blast_chunks(outputs, str(tmp_path / 'joined.tsv'))

    assert (tmp_path / 'joined.tsv').read_text() == 'a\t1\nb\t2\nc\t3\n'
    assert files.step_completed(str(tmp_path / 'joined.tsv'))


def test_a_chunk_that_did_not_finish_stops_the_join(tmp_path):
    finished = tmp_path / 'chunk_0.tsv'
    finished.write_text('a\t1\n')
    files.mark_complete(str(finished))
    unfinished = tmp_path / 'chunk_1.tsv'
    unfinished.write_text('')

    with pytest.raises(RuntimeError, match='did not finish'):
        programs.join_blast_chunks([str(finished), str(unfinished)], str(tmp_path / 'joined.tsv'))
    assert not (tmp_path / 'joined.tsv').exists()


def test_split_search_and_join_give_the_single_search_output(organism, monkeypatch):
    """The steps cut, search and join; the parse step finds the usual file."""
    def search(databases_path, output_path, organism_name, cpus, query=None, output=None):
        with open(query) as source, open(output, 'w') as handle:
            for line in source:
                if line.startswith('>'):
                    handle.write(f'{line[1:].strip()}\tHUMAN\n')
        files.mark_complete(output)
    monkeypatch.setitem(fasttarget.BLAST_TARGETS, 'human',
                        ('human offtarget analysis', offtargets.human_offtarget_blast_output, search))
    ctx = _ctx(organism, offtarget={'enabled': True, 'human': True, 'microbiome': False, 'foldseek_human': False})

    planned = fasttarget._blast_split(ctx, 'human').items['items']
    for chunk in planned:
        fasttarget._blast_chunk(ctx, chunk)
    fasttarget._blast_join(ctx, 'human')

    output = offtargets.human_offtarget_blast_output(*organism)
    assert len(planned) == 3
    assert open(output).read() == ''.join(f'{gene}\tHUMAN\n' for gene in GENES)
    assert files.step_completed(output)
    assert not os.path.exists(os.path.join(os.path.dirname(output), 'human_blast_chunks'))
    assert fasttarget.failed_steps() == []


def test_a_finished_search_is_not_split_again(organism):
    output = offtargets.human_offtarget_blast_output(*organism)
    with open(output, 'w') as handle:
        handle.write('SYN_0001\tHUMAN\n')
    ctx = _ctx(organism, offtarget={'enabled': True, 'human': True, 'microbiome': False, 'foldseek_human': False})

    assert fasttarget._blast_split(ctx, 'human').items == {'items': []}
    fasttarget._blast_join(ctx, 'human')

    assert open(output).read() == 'SYN_0001\tHUMAN\n'
    assert fasttarget.failed_steps() == []


def test_a_disabled_search_plans_nothing_and_joins_nothing(organism):
    ctx = _ctx(organism)

    assert fasttarget._blast_split(ctx, 'deg').items == {'items': []}
    assert fasttarget._blast_join(ctx, 'deg').blocking_failure is None
    assert fasttarget.failed_steps() == []


def test_a_failed_chunk_stops_the_steps_that_need_the_search(organism, monkeypatch):
    def search(*args, **kwargs):
        raise RuntimeError('BLAST database missing')
    monkeypatch.setitem(fasttarget.BLAST_TARGETS, 'deg',
                        ('essentiality analysis', fasttarget.essentiality.deg_blast_output, search))
    ctx = _ctx(organism, deg={'enabled': True, 'deg_identity_filter': 50, 'deg_coverage_filter': 70})
    chunk = fasttarget._blast_split(ctx, 'deg').items['items'][0]

    result = fasttarget._blast_chunk(ctx, chunk)

    assert result.blocking_failure == 'essentiality analysis'
    assert fasttarget.failed_steps() == ['essentiality analysis']


# ------------------------------------------------------------ microbiome shards

def test_the_shards_of_a_catalogue_search_every_genome_once(monkeypatch):
    searches = [(f'G{number}', f'db{number}', f'out{number}') for number in range(10)]
    monkeypatch.setattr(offtargets, 'microbiome_search_plan', lambda *args: ('query.faa', searches))
    searched = []
    monkeypatch.setattr(offtargets, 'run_microbiome_searches',
                        lambda chosen, *args: searched.append([genome for genome, _, _ in chosen]) or chosen)

    shards = offtargets.microbiome_search_shard_count('/db', '/out', 'synth', 'human-gut', 30, 70, 4)
    for shard in range(shards):
        offtargets.microbiome_search_shard('/db', '/out', 'synth', 'human-gut', 30, 70, shard, shards)

    assert shards == 3
    assert sorted(genome for shard in searched for genome in shard) == sorted(genome for genome, _, _ in searches)
    assert max(len(shard) for shard in searched) <= 4


def test_a_consolidated_catalogue_has_no_shards(monkeypatch):
    monkeypatch.setattr(offtargets, 'microbiome_search_plan', lambda *args: None)

    assert offtargets.microbiome_search_shard_count('/db', '/out', 'synth', 'human-gut', 30, 70, 4) == 0
    assert offtargets.microbiome_search_shard('/db', '/out', 'synth', 'human-gut', 30, 70, 0, 1) == []


def test_a_shard_outside_the_range_is_refused():
    with pytest.raises(ValueError, match='outside'):
        offtargets.microbiome_search_shard('/db', '/out', 'synth', 'human-gut', 30, 70, 3, 3)


def test_the_plan_lists_every_catalogue_and_its_shards(organism, monkeypatch):
    counts = {'human-gut': 2, 'human-oral': 0}
    monkeypatch.setattr(offtargets, 'microbiome_search_shard_count',
                        lambda databases, output, organism_name, name, *args: counts[name])
    catalogues = [{'name': 'human-gut', 'identity_filter': 30, 'coverage_filter': 70},
                  {'name': 'human-oral', 'identity_filter': 30, 'coverage_filter': 70}]
    ctx = _ctx(organism, offtarget={'enabled': True, 'human': False, 'microbiome': True,
                                    'foldseek_human': False, 'microbiome_catalogues': catalogues})

    items = fasttarget._microbiome_plan(ctx, None).items

    assert items == {'items': ['0:0:2', '0:1:2'], 'catalogues': ['0', '1']}


def test_a_catalogue_that_cannot_be_planned_does_not_stop_the_others(organism, monkeypatch):
    def count(databases, output, organism_name, name, *args):
        if name == 'human-gut':
            raise RuntimeError('catalogue not indexed')
        return 1
    monkeypatch.setattr(offtargets, 'microbiome_search_shard_count', count)
    catalogues = [{'name': 'human-gut', 'identity_filter': 30, 'coverage_filter': 70},
                  {'name': 'human-oral', 'identity_filter': 30, 'coverage_filter': 70}]
    ctx = _ctx(organism, offtarget={'enabled': True, 'human': False, 'microbiome': True,
                                    'foldseek_human': False, 'microbiome_catalogues': catalogues})

    result = fasttarget._microbiome_plan(ctx, None)

    assert result.items == {'items': ['1:0:1'], 'catalogues': ['1']}
    assert result.blocking_failure is None
    assert fasttarget.failed_steps() == ['human-gut microbiome offtarget analysis']


# ------------------------------------------------------------ structures

def test_the_structure_stage_runs_its_steps_in_order_for_each_gene(monkeypatch):
    calls = []
    monkeypatch.setattr(structures, 'structures_prepare', lambda *args: calls.append('prepare') or ['A', 'B'])
    monkeypatch.setattr(structures, 'structures_strain_mapping', lambda *args: {})
    monkeypatch.setattr(structures, 'structures_uniprot_mapping', lambda *args: {})
    for name in ('locus', 'colabfold_locus', 'pockets_locus'):
        monkeypatch.setattr(structures, f'structures_{name}',
                            lambda output, organism, locus, settings, *rest, name=name: calls.append(f'{name} {locus}'))
    monkeypatch.setattr(structures, 'structures_finish', lambda *args: calls.append('finish') or 'table')

    result = structures.pipeline_structures('/out', 'synth', 287, 208964, cpus=1, colabfold={'enabled': True})

    assert result == 'table'
    assert calls == ['prepare', 'locus A', 'locus B', 'colabfold_locus A', 'colabfold_locus B',
                     'pockets_locus A', 'pockets_locus B', 'finish']


def test_with_the_final_table_in_place_only_finish_runs(monkeypatch):
    calls = []
    monkeypatch.setattr(structures, 'structures_prepare', lambda *args: [])
    monkeypatch.setattr(structures, 'structures_locus', lambda *args: calls.append('locus'))
    monkeypatch.setattr(structures, 'structures_finish', lambda *args: calls.append('finish') or 'table')

    assert structures.pipeline_structures('/out', 'synth', 287, 208964, cpus=1) == 'table'
    assert calls == ['finish']


def _locus(tmp_path, *names):
    locus_dir = tmp_path / 'synth' / 'structures' / 'SYN_0001'
    locus_dir.mkdir(parents=True)
    for name in names:
        path = locus_dir / name
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_text('ATOM\n')
    return str(tmp_path)


def _settings(**options):
    return structures.structure_settings(287, None, cpus=1, colabfold=True, **options)


@pytest.mark.parametrize('names, options, pending', [
    ((), {}, True),                                              # nothing to start from
    (('PDB_1abc.pdb',), {}, False),                              # an experimental structure
    (('AF_P12345.pdb',), {}, False),                             # an AlphaFold model
    (('AF_P12345.pdb',), {'colabfold_all_models': True}, True),  # every gene gets a model
    (('CB_SYN_0001_unrelaxed1.pdb',), {}, False),                # the model is there
    (('CB_SYN_0001_unrelaxed1.pdb',), {'amber_option': True}, True),  # but not the relaxed one
    (('colabfold_models/SYN_0001.done.txt',), {}, False),         # ColabFold already ran
])
def test_only_the_genes_colabfold_would_model_get_a_gpu_job(tmp_path, names, options, pending):
    output_path = _locus(tmp_path, *names)

    assert structures.colabfold_pending(output_path, 'synth', 'SYN_0001', _settings(**options)) is pending


def test_the_gpu_decision_matches_the_colabfold_step(tmp_path, monkeypatch):
    """colabfold_pending says GPU exactly when the ColabFold step would call ColabFold."""
    for names in [(), ('PDB_1abc.pdb',), ('AF_P12345.pdb',)]:
        case = tmp_path / str(len(names)) / ('_'.join(names) or 'none')
        output_path = _locus(case, *names)
        ran = []
        monkeypatch.setattr(structures.programs, 'run_colabfold_batch', lambda *args, **kwargs: ran.append(1))
        monkeypatch.setattr(structures, 'locus_tag_to_fasta', lambda *args: None)
        pending = structures.colabfold_pending(output_path, 'synth', 'SYN_0001', _settings())

        structures.structures_colabfold_locus(output_path, 'synth', 'SYN_0001', _settings(), {})

        assert bool(ran) is pending, names


def test_without_colabfold_no_gene_is_pending(tmp_path):
    output_path = _locus(tmp_path)

    assert not structures.colabfold_pending(output_path, 'synth', 'SYN_0001',
                                            structures.structure_settings(287, None, cpus=1))


def test_a_gene_batch_says_which_genes_need_a_gpu(organism, monkeypatch):
    done = []
    monkeypatch.setattr(structures, 'structures_strain_mapping', lambda *args: {})
    monkeypatch.setattr(structures, 'structures_locus', lambda output, name, locus, *rest: done.append(locus) or False)
    monkeypatch.setattr(structures, 'colabfold_pending', lambda output, organism_name, locus, settings: locus == 'SYN_0002')
    ctx = _ctx(organism, structures={'enabled': True}, colabfold={'enabled': True})

    items = fasttarget._structures_locus(ctx, 'SYN_0001,SYN_0002,SYN_0003').items

    assert sorted(done) == ['SYN_0001', 'SYN_0002', 'SYN_0003']
    assert items == {'gpu': ['SYN_0002'], 'cpu': ['SYN_0001', 'SYN_0003']}


def test_the_genes_of_a_job_run_at_the_same_time_and_keep_their_order():
    import threading
    import time
    running, most = [0], [0]
    lock = threading.Lock()

    def work(locus):
        with lock:
            running[0] += 1
            most[0] = max(most[0], running[0])
        time.sleep(0.05)
        with lock:
            running[0] -= 1
        return locus.lower()

    assert fasttarget._in_parallel(work, ['A', 'B', 'C', 'D'], 3) == ['a', 'b', 'c', 'd']
    assert most[0] == 3


def test_each_gpu_of_the_job_models_one_gene_at_a_time(organism, monkeypatch):
    import threading
    import time
    seen = []
    monkeypatch.setattr(structures, 'structures_uniprot_mapping', lambda *args: {})

    def colabfold(output, name, locus, settings, mapping):
        seen.append((locus, programs._gpu.device))
        time.sleep(0.02)
    monkeypatch.setattr(structures, 'structures_colabfold_locus', colabfold)
    ctx = _ctx(organism, structures={'enabled': True}, colabfold={'enabled': True})
    ctx.gpus = 2

    fasttarget._colabfold_loci(ctx, ['SYN_0001', 'SYN_0002', 'SYN_0003', 'SYN_0004'],
                               fasttarget.structure_settings(ctx.config, 2))

    assert sorted(locus for locus, _ in seen) == ['SYN_0001', 'SYN_0002', 'SYN_0003', 'SYN_0004']
    assert {device for _, device in seen} == {0, 1}


def test_colabfold_sees_only_its_gpu(tmp_path, monkeypatch):
    fasta = tmp_path / 'gene.fasta'
    fasta.write_text('>SYN_0001\nMKV\n')
    environments = []
    monkeypatch.setattr(programs, 'run_bash_command', lambda command, env=None: environments.append(env))

    with programs.use_gpu(1):
        programs.run_colabfold_batch(str(fasta), str(tmp_path / 'out'))
    programs.run_colabfold_batch(str(fasta), str(tmp_path / 'out'))

    assert environments[0]['CUDA_VISIBLE_DEVICES'] == '1'
    assert environments[1] is None


def test_genes_without_a_gpu_job_get_summary_and_pockets_in_one_step(organism, monkeypatch):
    calls = []
    monkeypatch.setattr(structures, 'structures_uniprot_mapping', lambda *args: {})
    monkeypatch.setattr(structures, 'structures_colabfold_locus',
                        lambda output, name, locus, *rest: calls.append(('colabfold', locus)))
    monkeypatch.setattr(structures, 'structures_pockets_locus',
                        lambda output, name, locus, settings, cpus: calls.append(('pockets', locus)))
    ctx = _ctx(organism, structures={'enabled': True}, colabfold={'enabled': True})

    fasttarget._structures_colabfold_pockets(ctx, 'SYN_0001,SYN_0003')

    assert [step for step, _ in calls] == ['colabfold', 'colabfold', 'pockets', 'pockets']
    assert fasttarget.failed_steps() == []


def test_the_structure_steps_use_the_options_of_the_standalone_stage(organism, monkeypatch):
    seen = {}
    monkeypatch.setattr(structures, 'pipeline_structures',
                        lambda *args, **kwargs: seen.setdefault('standalone', kwargs) and pd.DataFrame())
    monkeypatch.setattr(structures, 'structures_prepare',
                        lambda output, organism_name, settings: seen.setdefault('step', settings) and [])
    ctx = _ctx(organism, structures={'enabled': True, 'pocket_full_mode': True, 'uniparc_fallback': True},
               colabfold={'enabled': True, 'amber': True, 'colabfold_run_all': True})

    fasttarget.structure_module(ctx.config, '/db', ctx.output_path, 2)
    fasttarget._structures_prepare(ctx, None)

    standalone = structures.structure_settings(287, 208964, **seen['standalone'])
    del standalone['cpus']
    step = dict(seen['step'])
    del step['cpus']
    assert step == standalone
    assert step['full_mode'] and step['uniparc_fallback'] and step['amber_option'] and step['colabfold_all_models']


# ------------------------------------------------------------ step files and merge

def _table(name):
    return pd.DataFrame({'gene': GENES, name: range(len(GENES))})


def test_a_step_writes_its_tables_status_and_items(organism, tmp_path, monkeypatch):
    monkeypatch.setitem(fasttarget.STEPS, 'psortb',
                        lambda ctx, item: fasttarget.StepResult([_table('a'), None, _table('b')], {'items': ['x', 'y']}))

    fasttarget.run_step(_ctx(organism), 'psortb', None, (), str(tmp_path))

    order = fasttarget.STEP_ORDER.index('psortb')
    assert sorted(path.name for path in tmp_path.glob('*.pkl')) == [f'{order:03d}_000_000.pkl', f'{order:03d}_000_002.pkl']
    assert (tmp_path / 'items.txt').read_text() == 'x\ny\n'
    status = json.loads(next(tmp_path.glob('status_psortb_*.json')).read_text())
    assert status == {'step': 'psortb', 'item': None, 'order': order, 'failed': [], 'blocking': None}


def test_a_step_after_a_blocking_failure_does_nothing_and_passes_it_on(organism, tmp_path, monkeypatch):
    ran = []
    monkeypatch.setitem(fasttarget.STEPS, 'structures_pockets', lambda ctx, item: ran.append(item))
    upstream = tmp_path / 'upstream.json'
    upstream.write_text(json.dumps({'failed': ['structures analysis'], 'blocking': 'structures analysis'}))

    fasttarget.run_step(_ctx(organism), 'structures_pockets', 'SYN_0001', [str(upstream)], str(tmp_path / 'job'))

    status = json.loads(next((tmp_path / 'job').glob('status_*.json')).read_text())
    assert ran == []
    # Recorded once, by the step that failed: the merge must not count it twice.
    assert status['failed'] == [] and status['blocking'] == 'structures analysis'


def test_a_failure_that_does_not_block_lets_the_next_step_run(organism, tmp_path, monkeypatch):
    ran = []
    monkeypatch.setitem(fasttarget.STEPS, 'foldseek', lambda ctx, item: ran.append(1) or fasttarget.StepResult())
    upstream = tmp_path / 'upstream.json'
    upstream.write_text(json.dumps({'failed': ['AlphaFill pocket overlap'], 'blocking': None}))

    fasttarget.run_step(_ctx(organism), 'foldseek', None, [str(upstream)], str(tmp_path / 'job'))

    assert ran == [1]


def test_the_status_files_of_different_items_do_not_collide(organism, tmp_path, monkeypatch):
    monkeypatch.setitem(fasttarget.STEPS, 'structures_pockets', lambda ctx, item: fasttarget.StepResult())
    for item in ('SYN_0001', 'SYN_0002'):
        fasttarget.run_step(_ctx(organism), 'structures_pockets', item, (), str(tmp_path))

    assert len(list(tmp_path.glob('status_structures_pockets_*.json'))) == 2


def test_the_merge_uses_the_standalone_order_and_counts_each_failure_once(organism, tmp_path, monkeypatch):
    def failing(name, table):
        def step(ctx, item):
            fasttarget.record_failure(name, RuntimeError('boom'))
            return fasttarget.StepResult([table])
        return step
    monkeypatch.setitem(fasttarget.STEPS, 'psortb', failing('localization analysis', _table('psortb')))
    monkeypatch.setitem(fasttarget.STEPS, 'metabolism_ptools', lambda ctx, item: fasttarget.StepResult([_table('ptools')]))
    monkeypatch.setitem(fasttarget.STEPS, 'microbiome',
                        lambda ctx, item: fasttarget.StepResult([_table(f'catalogue_{item}')]))
    merged = {}
    monkeypatch.setattr(fasttarget, 'finish_run',
                        lambda config, output, tables, failures: merged.update(tables=tables, failures=failures))
    ctx = _ctx(organism)
    # Run in an order unlike the standalone one, as parallel jobs finish.
    for step, item in [('psortb', None), ('microbiome', '1'), ('microbiome', '0'), ('metabolism_ptools', None)]:
        fasttarget.run_step(ctx, step, item, (), str(tmp_path))
    blocked = tmp_path / 'status_x.json'
    blocked.write_text(json.dumps({'step': 'x', 'order': -1, 'failed': ['localization analysis'], 'blocking': None}))

    fasttarget.merge_step(ctx.config, ctx.output_path, str(tmp_path))

    assert [table.columns[1] for table in merged['tables']] == ['ptools', 'catalogue_0', 'catalogue_1', 'psortb']
    assert merged['failures'] == ['localization analysis']


def test_every_step_of_the_merge_order_exists():
    assert set(fasttarget.STEP_ORDER) <= set(fasttarget.STEPS)


def test_the_command_line_runs_a_step_from_the_run_directory(organism, tmp_path, monkeypatch):
    """Paths in the YAML are relative to where the run was launched, as for main()."""
    output_path, organism_name = organism
    run_dir = tmp_path / 'launch'
    run_dir.mkdir()
    (run_dir / 'config.yml').write_text(
        f'organism:\n  name: {organism_name}\n  tax_id: 287\n  strain_taxid: 208964\n'
        f'  gbk_file: {os.path.join(output_path, organism_name, "genome", organism_name + ".gbk")}\n'
        'cpus: 3\ncontainer_engine: docker\n'
        + ''.join(f'{section}:\n  enabled: False\n' for section in (
            'metabolism-PathwayTools', 'metabolism-SBML', 'structures', 'core', 'offtarget', 'deg', 'psortb'))
        + 'metadata:\n  enabled: True\n  meta_tables:\n    - meta.tsv\n')
    (run_dir / 'meta.tsv').write_text('gene\tnote\nSYN_0001\tx\n')
    job = tmp_path / 'job'
    job.mkdir()
    monkeypatch.chdir(job)
    monkeypatch.setattr(fasttarget, 'setup_logging', lambda **kwargs: None)

    status = fasttarget.cli(['--config_file', str(run_dir / 'config.yml'), '--output_path', output_path,
                             '--run_dir', str(run_dir), '--step', 'metadata'])

    tables = list(job.glob('*.pkl'))
    assert status == 0
    assert len(tables) == 1
    assert pd.read_pickle(tables[0]).to_dict('records') == [{'gene': 'SYN_0001', 'note': 'x'}]


def test_the_structure_ids_are_written_in_the_same_order_every_run():
    """A set's own order changes between processes, so two runs gave different tables."""
    assert structures._structure_ids_text({'P75589', '1PA4', '7PAR'}) == "{'1PA4', '7PAR', 'P75589'}"
    assert structures._structure_ids_text(None) is None
    assert structures._structure_ids_text(float('nan')) is None
    assert structures._structure_ids_text(set()) is None


def test_the_fpocket_pool_does_not_fork_from_the_threads_of_a_job(tmp_path, monkeypatch):
    """A job runs several genes in threads; fork there can deadlock the children."""
    contexts = []

    class Pool:
        def __init__(self, max_workers=None, mp_context=None):
            contexts.append(mp_context.get_start_method() if mp_context else 'fork')

        def __enter__(self):
            return self

        def __exit__(self, *args):
            return False

        def submit(self, function, *args):
            from concurrent.futures import Future
            future = Future()
            future.set_result(None)
            return future
    monkeypatch.setattr(structures, 'ProcessPoolExecutor', Pool)
    monkeypatch.setattr(structures, 'select_structures_for_pockets',
                        lambda *args, **kwargs: ([str(tmp_path / 'PDB_1abc.pdb')],))
    (tmp_path / 'locus').mkdir()

    structures.pockets_finder_for_locus(str(tmp_path / 'locus'), full_mode=True)

    assert contexts and 'fork' not in contexts
