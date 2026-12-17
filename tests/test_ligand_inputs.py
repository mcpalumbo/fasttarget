"""The gate in front of the ligand sources: which options are legal, and which
local database a run uses when the configuration does not name one.

Both answers are silent when they are wrong. An option that slips through the
validator reaches the runner as a filter, and a database picked by mistake is a
different ChEMBL or BindingDB release, which changes every count in the summary
without failing anything.
"""

import inspect
import json

import pytest

from ftscripts import ligand_inputs


# The options every source shares, and the ones only ChEMBL takes. ligands_module
# removes these three before handing the rest to the runner.
COMMON = {'database', 'include_human', 'min_identity', 'min_coverage', 'strict_errors'}
CHEMBL_ONLY = {'direct_only', 'min_confidence_score', 'require_pchembl',
               'exclude_problematic', 'include_species_context'}
NOT_PASSED_TO_RUNNER = {'database', 'enabled', 'strict_errors'}


def _manifest(root, version, database='db.sqlite', status='ready', write_database=True):
    """One ChEMBL download directory, as databases.py leaves it."""
    folder = root / 'chembl' / f'chembl_{version}'
    folder.mkdir(parents=True)
    (folder / 'metadata.json').write_text(json.dumps({'status': status, 'database': database}))
    if write_database:
        (folder / database).write_text('')
    return folder / database


# --- validate_options -------------------------------------------------------

def test_each_source_declares_the_options_it_takes():
    assert set(ligand_inputs.validate_options('bindingdb', {})) == COMMON
    assert set(ligand_inputs.validate_options('chembl', {})) == COMMON | CHEMBL_ONLY


def test_the_defaults_are_the_documented_ones():
    settings = ligand_inputs.validate_options('chembl', {})
    assert settings == {'database': None, 'include_human': False, 'min_identity': 90,
                        'min_coverage': 70, 'strict_errors': False, 'direct_only': False,
                        'min_confidence_score': None, 'require_pchembl': False,
                        'exclude_problematic': True, 'include_species_context': True}


def test_a_given_option_overrides_its_default_and_the_rest_are_kept():
    settings = ligand_inputs.validate_options('bindingdb', {'min_identity': 40})
    assert settings['min_identity'] == 40
    assert settings['min_coverage'] == 70


def test_an_unknown_option_is_rejected_and_named():
    with pytest.raises(ValueError, match=r"Unknown chembl options: \['min_identty'\]"):
        ligand_inputs.validate_options('chembl', {'min_identty': 90})


def test_enabled_is_tolerated_and_comes_back_untouched():
    """The whole config section is handed to the validator, enabled included, and it
    comes back in the settings. ligands_module is what drops it before calling the
    runner, which is why it pops it with a default."""
    settings = ligand_inputs.validate_options('bindingdb', {'enabled': True})
    assert settings['enabled'] is True
    assert set(settings) == COMMON | {'enabled'}


@pytest.mark.parametrize('option', sorted(CHEMBL_ONLY))
def test_a_chembl_only_option_is_rejected_for_bindingdb(option):
    """BindingDB's runner has no such parameter, so accepting it here would put a
    filter in the config that silently does nothing."""
    with pytest.raises(ValueError, match=f'Unknown bindingdb options:.*{option}'):
        ligand_inputs.validate_options('bindingdb', {option: True})


@pytest.mark.parametrize('option', ['include_human', 'strict_errors', 'direct_only',
                                    'require_pchembl', 'exclude_problematic',
                                    'include_species_context'])
@pytest.mark.parametrize('value', [1, 0, 'true', 'false', None])
def test_a_flag_must_be_a_boolean(option, value):
    """1 and 'true' are the usual way a YAML flag arrives wrong, and both would be
    truthy if they were let through."""
    with pytest.raises(ValueError, match=f'{option} must be boolean'):
        ligand_inputs.validate_options('chembl', {option: value})


@pytest.mark.parametrize('option', ['min_identity', 'min_coverage'])
@pytest.mark.parametrize('value', [-1, 101, 'ninety', None, float('nan'), float('inf'), True])
def test_a_percentage_outside_zero_to_a_hundred_is_rejected(option, value):
    with pytest.raises(ValueError, match=f'{option} must be between 0 and 100'):
        ligand_inputs.validate_options('chembl', {option: value})


@pytest.mark.parametrize('value', [0, 100, 95.5])
def test_a_percentage_inside_the_range_is_accepted(value):
    assert ligand_inputs.validate_options('chembl', {'min_identity': value})['min_identity'] == value


@pytest.mark.parametrize('value', [-1, 10, 5.0, True, '5'])
def test_a_confidence_score_outside_zero_to_nine_is_rejected(value):
    """ChEMBL's assay confidence is an integer code, not a measurement: 5.0 is not 5."""
    with pytest.raises(ValueError, match='min_confidence_score must be an integer'):
        ligand_inputs.validate_options('chembl', {'min_confidence_score': value})


@pytest.mark.parametrize('value', [None, 0, 9])
def test_the_confidence_score_bounds_and_null_are_accepted(value):
    settings = ligand_inputs.validate_options('chembl', {'min_confidence_score': value})
    assert settings['min_confidence_score'] == value


@pytest.mark.parametrize('value', ['', '   ', 42, [], True])
def test_a_database_that_is_not_a_path_is_rejected(value):
    with pytest.raises(ValueError, match='database must be a non-empty path or null'):
        ligand_inputs.validate_options('chembl', {'database': value})


def test_no_database_is_valid_and_means_find_the_local_one():
    assert ligand_inputs.validate_options('chembl', {'database': None})['database'] is None


@pytest.mark.parametrize('source,runner', [('chembl', 'run_chembl'), ('bindingdb', 'run_bindingdb')])
def test_every_validated_option_is_a_parameter_of_its_runner(source, runner):
    """ligands_module passes the validated settings to the runner as keyword
    arguments, so an option added here without a parameter there kills the run
    with a TypeError, after the database has already been resolved."""
    module = __import__(f'ftscripts.{source}', fromlist=[runner])
    parameters = inspect.signature(getattr(module, runner)).parameters
    passed = set(ligand_inputs.validate_options(source, {})) - NOT_PASSED_TO_RUNNER
    assert passed <= set(parameters), f'{runner} does not take {sorted(passed - set(parameters))}'


# --- local_path -------------------------------------------------------------

def test_a_relative_database_is_read_under_the_databases_directory(tmp_path):
    assert ligand_inputs.local_path('chembl/db.sqlite', tmp_path) == tmp_path / 'chembl' / 'db.sqlite'


def test_an_absolute_database_is_used_as_given(tmp_path):
    absolute = tmp_path / 'elsewhere' / 'db.sqlite'
    assert ligand_inputs.local_path(str(absolute), tmp_path / 'databases') == absolute


def test_a_home_relative_database_is_expanded(tmp_path, monkeypatch):
    monkeypatch.setenv('HOME', str(tmp_path))
    assert ligand_inputs.local_path('~/db.sqlite', tmp_path / 'databases') == tmp_path / 'db.sqlite'


# --- resolve_database -------------------------------------------------------

def test_a_named_database_is_used_and_not_searched_for(tmp_path):
    (tmp_path / 'chembl').mkdir()
    (tmp_path / 'chembl' / 'chembl_35.db').write_text('')
    _manifest(tmp_path, '99')  # a newer download that must not win over the named one
    assert ligand_inputs.resolve_database(
        'chembl', 'chembl/chembl_35.db', tmp_path) == tmp_path / 'chembl' / 'chembl_35.db'


def test_a_named_database_that_is_not_there_stops_the_source(tmp_path):
    with pytest.raises(FileNotFoundError):
        ligand_inputs.resolve_database('chembl', 'chembl/absent.db', tmp_path)


def test_a_directory_is_not_a_database(tmp_path):
    (tmp_path / 'chembl' / 'chembl_35.db').mkdir(parents=True)
    with pytest.raises(FileNotFoundError):
        ligand_inputs.resolve_database('chembl', 'chembl/chembl_35.db', tmp_path)


def test_with_no_database_named_the_newest_chembl_download_is_used(tmp_path):
    _manifest(tmp_path, '9', database='chembl_9.db')
    newest = _manifest(tmp_path, '35', database='chembl_35.db')
    # Sorted as text, chembl_9 comes after chembl_35, which would run the older release.
    assert ligand_inputs.resolve_database('chembl', None, tmp_path) == newest


def test_an_unfinished_chembl_download_is_not_used(tmp_path):
    ready = _manifest(tmp_path, '34', database='chembl_34.db')
    _manifest(tmp_path, '35', database='chembl_35.db', status='running')
    assert ligand_inputs.resolve_database('chembl', None, tmp_path) == ready


def test_a_chembl_manifest_whose_database_is_gone_is_not_used(tmp_path):
    ready = _manifest(tmp_path, '34', database='chembl_34.db')
    _manifest(tmp_path, '35', database='chembl_35.db', write_database=False)
    assert ligand_inputs.resolve_database('chembl', None, tmp_path) == ready


def test_a_chembl_manifest_with_no_database_key_is_not_used(tmp_path):
    ready = _manifest(tmp_path, '34', database='chembl_34.db')
    folder = tmp_path / 'chembl' / 'chembl_35'
    folder.mkdir(parents=True)
    (folder / 'metadata.json').write_text(json.dumps({'status': 'ready'}))
    assert ligand_inputs.resolve_database('chembl', None, tmp_path) == ready


def test_with_no_database_named_the_newest_bindingdb_download_is_used(tmp_path):
    for version in ('2023_12', '2024_1'):
        folder = tmp_path / 'bindingdb' / version
        folder.mkdir(parents=True)
        (folder / 'bindingdb.sqlite').write_text('')
    assert ligand_inputs.resolve_database('bindingdb', None, tmp_path) == (
        tmp_path / 'bindingdb' / '2024_1' / 'bindingdb.sqlite')


def test_a_prepared_bindingdb_database_is_preferred_over_a_raw_dump(tmp_path):
    """The dump has to be converted before it can be read, so an older prepared
    database is the better answer."""
    prepared = tmp_path / 'bindingdb' / '2023_12' / 'bindingdb.sqlite'
    prepared.parent.mkdir(parents=True)
    prepared.write_text('')
    dump = tmp_path / 'bindingdb' / '2024_1' / 'bindingdb.dmp'
    dump.parent.mkdir(parents=True)
    dump.write_text('')
    assert ligand_inputs.resolve_database('bindingdb', None, tmp_path) == prepared


def test_a_raw_dump_is_used_when_nothing_is_prepared(tmp_path):
    dump = tmp_path / 'bindingdb' / '2024_1' / 'bindingdb.dmp'
    dump.parent.mkdir(parents=True)
    dump.write_text('')
    assert ligand_inputs.resolve_database('bindingdb', None, tmp_path) == dump


@pytest.mark.parametrize('source', ['chembl', 'bindingdb'])
def test_no_local_database_says_how_to_download_one(tmp_path, source):
    with pytest.raises(FileNotFoundError, match=f'databases.py --download {source}'):
        ligand_inputs.resolve_database(source, None, tmp_path)
