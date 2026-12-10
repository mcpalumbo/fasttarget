from ftscripts import files

BASE = '''import logging
from tqdm import tqdm


def f(values):
    """Docstring."""
    total = 0
    for value in {loop}:
        {report}
        total += value * {factor}
    return total
'''


def fingerprint(tmp_path, name, **kwargs):
    values = {"loop": "values", "report": "pass", "factor": 2} | kwargs
    path = tmp_path / f"{name}.py"
    path.write_text(BASE.format(**values))
    return files.code_fingerprint(str(path))


def test_messages_and_progress_bars_do_not_change_the_fingerprint(tmp_path):
    plain = fingerprint(tmp_path, "plain")
    assert fingerprint(tmp_path, "printed", report='print(f"value {value}")') == plain
    assert fingerprint(tmp_path, "logged", report='logging.info("value %s", value)') == plain
    assert fingerprint(tmp_path, "bar", loop='tqdm(values, desc="bar", leave=False)') == plain


def test_logic_changes_change_the_fingerprint(tmp_path):
    assert fingerprint(tmp_path, "plain") != fingerprint(tmp_path, "tripled", factor=3)
