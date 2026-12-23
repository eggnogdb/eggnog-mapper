"""The scripts do not need the default data directory when another one is given."""

import sys

import pytest

import create_dbs
import download_eggnog_data
from eggnogmapper import common


@pytest.fixture(autouse=True)
def no_default_dir(monkeypatch, tmp_path):
    """Make the default directory a missing one, as after ``pip install``."""
    monkeypatch.setattr(common, "DATA_PATH", None)
    monkeypatch.delenv("EGGNOG_DATA_DIR", raising=False)
    for mod in (create_dbs, download_eggnog_data):
        monkeypatch.setattr(mod, "resolve_backend", lambda _: str(tmp_path / "missing"))


@pytest.mark.parametrize("from_env", [False, True])
def test_download_uses_the_given_dir(monkeypatch, tmp_path, from_env):
    argv = ["download_eggnog_data.py", "-y", "-s", "--no-verify"]
    if from_env:
        monkeypatch.setenv("EGGNOG_DATA_DIR", str(tmp_path))
    else:
        argv += ["--data_dir", str(tmp_path)]
    monkeypatch.setattr(sys, "argv", argv)
    download_eggnog_data.main()
    assert common.get_data_path() == str(tmp_path)


def test_download_reports_a_missing_default_dir(monkeypatch):
    monkeypatch.setattr(sys, "argv", ["download_eggnog_data.py", "-y", "-s", "--no-verify"])
    with pytest.raises(TypeError, match="not a valid directory"):
        download_eggnog_data.main()
