"""What a run promises when a module fails.

FastTarget runs eight modules around external tools, any of which can fail on a
real machine. The promise is that one failure does not take the run down with it:
the other modules still run, the results table is still written without that
module's columns, and the run says which step failed instead of looking clean.
Nothing checked that promise, and a swallowed failure is invisible in the output.
"""

import multiprocessing
import os

import pandas as pd
import pytest

import configuration
import fasttarget
from conftest import GENES


MODULES = ('metabolic_module', 'structure_module', 'ligands_module', 'conservation_module',
           'offtarget_module', 'essentiality_module', 'localization_module', 'metadata_loading')

# The step name main records for each module, as the run summary prints it.
STEP_NAMES = {'metabolic_module': 'metabolic module', 'structure_module': 'structure module',
              'ligands_module': 'ligands module', 'conservation_module': 'conservation module',
              'offtarget_module': 'offtarget module', 'essentiality_module': 'essentiality module',
              'localization_module': 'localization module', 'metadata_loading': 'metadata loading'}


def _config(tmp_path, organism_name, **overrides):
    """A configuration with every section disabled: the modules are stubbed."""
    gbk = os.path.join(str(tmp_path), organism_name, 'genome', f'{organism_name}.gbk')
    config = {
        'organism': {'name': organism_name, 'tax_id': 2104, 'strain_taxid': 272634,
                     'gbk_file': gbk},
        'cpus': 4,
        'container_engine': 'docker',
        'structures': {'enabled': False},
        'colabfold': {'enabled': False},
        'metabolism-PathwayTools': {'enabled': False},
        'metabolism-SBML': {'enabled': False},
        'core': {'enabled': False},
        'metadata': {'enabled': False},
        'offtarget': {'enabled': False},
        'deg': {'enabled': False},
        'psortb': {'enabled': False},
    }
    config.update(overrides)
    return configuration.Config(config)


def _table(name):
    """One module's table: a column of its own for every reference gene."""
    return pd.DataFrame({'gene': GENES, name: range(len(GENES))})


@pytest.fixture
def run(organism, monkeypatch):
    """Run main with every module stubbed.

    :return: Callable taking {module name: a table, [] or an exception} and
        returning (results, failures, calls).
    """
    output_path, organism_name = organism
    monkeypatch.setattr(fasttarget, 'prepare_genome_files', lambda config, path: None)

    def _run(behaviour=None, config=None):
        behaviour = behaviour or {}
        calls = {}

        def stub(name):
            def module(*args, **kwargs):
                calls[name] = (args, kwargs)
                result = behaviour.get(name, [_table(name)])
                if isinstance(result, Exception):
                    raise result
                return result
            return module

        for name in MODULES:
            monkeypatch.setattr(fasttarget, name, stub(name))

        results = fasttarget.main(config or _config(output_path, organism_name),
                                  str(organism[0]), output_path)
        return results, fasttarget.failed_steps(), calls

    return _run


def _results_table(output_path, organism_name):
    """The results table written by the run."""
    runs = [entry for entry in os.listdir(os.path.join(output_path, organism_name))
            if entry.startswith(f'{organism_name}_results_')]
    assert len(runs) == 1, runs
    path = os.path.join(output_path, organism_name, runs[0], f'{organism_name}_results_table.tsv')
    return pd.read_csv(path, sep='\t')


def test_a_clean_run_calls_every_module_and_merges_every_table(run, organism):
    results, failures, calls = run()

    assert sorted(calls) == sorted(MODULES)
    assert failures == []
    written = _results_table(*organism)
    assert list(written['gene']) == GENES
    for name in MODULES:
        assert name in written.columns, name


def test_a_module_that_fails_does_not_stop_the_ones_after_it(run, organism):
    """Every module is independent, so a container or an API failing in one of them
    is not a reason to lose the rest of the run."""
    results, failures, calls = run({'structure_module': RuntimeError('docker is not running')})

    assert sorted(calls) == sorted(MODULES)
    assert failures == ['structure module']
    written = _results_table(*organism)
    # The run still produced its table, without the columns of the module that failed.
    assert list(written['gene']) == GENES
    assert 'structure_module' not in written.columns
    assert 'offtarget_module' in written.columns


def test_a_failed_run_names_every_step_that_failed(run, capsys):
    """The log holds the tracebacks, but the person watching the run sees stdout."""
    results, failures, calls = run({'metabolic_module': RuntimeError('pathway tools'),
                                    'metadata_loading': ValueError('bad separator')})

    assert failures == ['metabolic module', 'metadata loading']
    printed = capsys.readouterr().out
    assert 'FINISHED WITH ERRORS' in printed
    assert 'FAILED: metabolic module' in printed
    assert 'FAILED: metadata loading' in printed
    assert 'FINISHED ---' not in printed


def test_a_clean_run_does_not_say_it_finished_with_errors(run, capsys):
    run()

    printed = capsys.readouterr().out
    assert 'FINISHED WITH ERRORS' not in printed
    assert 'FINISHED' in printed


@pytest.mark.parametrize('name', MODULES)
def test_any_single_module_can_fail_without_taking_the_run_down(run, organism, name):
    """Each module is wrapped separately, and a missing try block would only show
    on the module that has none."""
    results, failures, calls = run({name: RuntimeError('boom')})

    assert sorted(calls) == sorted(MODULES)
    assert failures == [STEP_NAMES[name]]
    assert name not in _results_table(*organism).columns


def test_a_module_that_produces_no_table_is_not_a_failure(run, organism):
    """A module can be enabled and still have nothing to add, which is not an error."""
    results, failures, calls = run({'localization_module': [], 'metadata_loading': []})

    assert failures == []
    written = _results_table(*organism)
    assert 'localization_module' not in written.columns
    assert 'metabolic_module' in written.columns


def test_a_run_where_no_module_produced_a_table_says_so(run, organism, capsys):
    """A run with nothing to merge must not look like a successful one: a gene list
    on its own is not a result."""
    results, failures, calls = run({name: [] for name in MODULES})

    assert results is None
    assert failures == []
    assert 'no module produced a results table' in capsys.readouterr().out
    assert not [entry for entry in os.listdir(os.path.join(*organism))
                if entry.endswith('_results_table.tsv')]


def test_failures_recorded_before_the_run_are_not_reported_as_its_own(run):
    """main resets the record, so a second run in the same process does not inherit
    the first one's failures."""
    fasttarget.record_failure('a previous step', RuntimeError('old'))
    assert fasttarget.failed_steps() == ['a previous step']

    results, failures, calls = run()

    assert failures == []


def test_a_ligand_source_asked_to_be_strict_stops_the_run(run, organism):
    """strict_errors is the one setting that turns a module failure into a stopped
    run, and it has to reach main: the tables of the modules that already ran are
    on disk, but the run must not be reported as finished."""
    config = _config(*organism, ligands={
        'enabled': True,
        'chembl': {'enabled': True, 'strict_errors': True, 'database': 'chembl_35.db'},
    })
    assert config.chembl['strict_errors'] is True

    with pytest.raises(RuntimeError):
        run({'ligands_module': RuntimeError('chembl database missing')}, config=config)


def test_a_ligand_failure_is_recorded_when_no_source_is_strict(run, organism):
    config = _config(*organism, ligands={
        'enabled': True,
        'chembl': {'enabled': True, 'strict_errors': False, 'database': 'chembl_35.db'},
    })

    results, failures, calls = run({'ligands_module': RuntimeError('chembl database missing')},
                                   config=config)

    assert failures == ['ligands module']
    assert 'conservation_module' in _results_table(*organism).columns


def test_the_cpu_count_of_the_machine_is_used_when_the_config_gives_none(run, organism):
    """cpus: null in the config means 'use what this machine has'."""
    config = _config(*organism, cpus=None)

    results, failures, calls = run(config=config)

    # structure_module(config, databases_path, output_path, cpus)
    assert calls['structure_module'][0][3] == multiprocessing.cpu_count()


def test_the_configured_cpu_count_reaches_the_modules(run, organism):
    results, failures, calls = run(config=_config(*organism, cpus=3))

    assert calls['structure_module'][0][3] == 3


# ------------------------------------------------ the genomes the core comes from


def _core_config(organism, accession_file):
    return _config(*organism, core={'enabled': True, 'roary': True, 'corecruncher': False,
                                    'min_identity': 95, 'min_core_freq': 99,
                                    'accession_file': accession_file})


@pytest.fixture
def no_downloads(monkeypatch):
    """Record any attempt to download genomes instead of making one."""
    attempts = []
    for name in ('core_download_genomes_ncbi', 'core_download_missing_accessions'):
        monkeypatch.setattr(fasttarget.genome, name,
                            lambda *args, **kwargs: attempts.append(name))
    return attempts


def test_an_accession_file_that_is_not_there_stops_the_core_analysis(organism, no_downloads):
    """Downloading by tax_id instead would compute the core genome from a different
    set of genomes, and say so only in the log."""
    fasttarget.reset_failed_steps()

    tables = fasttarget.conservation_module(
        _core_config(organism, '/does/not/exist.txt'), str(organism[0]), organism[0], 1)

    assert tables == []
    assert fasttarget.failed_steps() == ['core analysis']
    assert no_downloads == []


def test_an_accession_file_with_no_accessions_stops_the_core_analysis(organism, no_downloads, tmp_path):
    """A file of comments only leaves an empty list, which used to fall through to
    the tax_id download as if no file had been named."""
    path = tmp_path / 'accessions.txt'
    path.write_text('# nothing here yet\n\n')
    fasttarget.reset_failed_steps()

    tables = fasttarget.conservation_module(
        _core_config(organism, str(path)), str(organism[0]), organism[0], 1)

    assert tables == []
    assert fasttarget.failed_steps() == ['core analysis']
    assert no_downloads == []
