"""
Fixtures used by all of the tests.
"""
import pytest


@pytest.fixture(autouse=True)
def run_in_tmp_path(tmp_path, monkeypatch):
    """
    Run each test in its own temporary directory, so that files written to the
    current directory are not shared by tests that run at the same time.
    """
    monkeypatch.chdir(tmp_path)
