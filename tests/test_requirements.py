"""The CI install uses the versions requirements.yml pins.

The workflow cannot install requirements.yml itself (it would pull BLAST and the
other programs), so it lists the Python libraries again. This keeps that copy
honest: a library pinned in one place and not the other, or at another version,
means CI tests an environment nobody installs.
"""

import re
from pathlib import Path

import yaml

ROOT = Path(__file__).resolve().parents[1]


def _required():
    dependencies = yaml.safe_load((ROOT / 'requirements.yml').read_text())['dependencies']
    pins = {}
    for entry in dependencies:
        if isinstance(entry, dict):
            pins.update(_split(item, '==') for item in entry.get('pip', []))
        elif '=' in entry:
            pins.update([_split(entry, '=')])
    return pins


def _split(entry, separator):
    name, version = entry.split(separator, 1)
    return name.strip().lower(), version.strip()


def _ci():
    workflow = (ROOT / '.github' / 'workflows' / 'tests.yml').read_text()
    return {name.lower(): version
            for name, version in re.findall(r'^\s+([A-Za-z0-9_.-]+)==([^\s\\]+)', workflow, re.M)}


def test_every_library_ci_installs_is_at_the_version_requirements_pins():
    required, ci = _required(), _ci()

    assert ci, 'no pinned library found in the workflow'
    assert {name: version for name, version in ci.items() if required.get(name) != version} == {}
