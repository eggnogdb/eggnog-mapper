"""Unit tests for download_eggnog_data._parse_version and check_compat.

Exercises the PEP-440-tolerant version parser introduced in v3.0.1 to
replace the plain ``.split(".")`` that crashed on pre-release version
strings such as ``"3.0.0-beta7"``.

The tests are parametrised so every interesting edge-case has its own
row in the pytest output.
"""

import sys
import types
from unittest.mock import patch

import pytest


# ---------------------------------------------------------------------------
# Import the helper without importing the whole download_eggnog_data module
# (which triggers eggnogmapper imports that need a configured data dir).
# ---------------------------------------------------------------------------

def _import_parse_version():
    """Return ``_parse_version`` from download_eggnog_data without side-effects."""
    import importlib.util
    import pathlib

    script = (
        pathlib.Path(__file__).parent.parent.parent / "download_eggnog_data.py"
    )
    spec = importlib.util.spec_from_file_location("download_eggnog_data", script)
    # Provide a minimal stub for eggnogmapper so the top-level imports don't fail.
    # We only need _parse_version which has no eggnogmapper dependency at call time.
    _stub = types.ModuleType("eggnogmapper")
    _stub.common = types.ModuleType("eggnogmapper.common")
    for _attr in (
        "DATA_PATH", "existing_dir", "get_data_path", "get_data_release",
        "get_eggnog_mmseqs_dbpath", "get_eggnogdb_file", "get_ncbitaxadb_file",
        "get_pfam_dbpath", "pexists", "set_data_path",
    ):
        setattr(_stub.common, _attr, None)
    _stub.backends = types.ModuleType("eggnogmapper.backends")
    _stub.backends.DEFAULT_BACKEND = "diamond"
    _stub.backends.resolve_backend = lambda b: b
    _stub.search = types.ModuleType("eggnogmapper.search")
    _stub.search.search_modes = types.ModuleType("eggnogmapper.search.search_modes")
    _stub.search.search_modes.SEARCH_MODE_DIAMOND = "diamond"
    _stub.search.search_modes.get_eggnog_dmnd_db = lambda *a, **k: ""
    _stub.utils = types.ModuleType("eggnogmapper.utils")
    _stub.utils.ask = lambda q: "n"
    _stub.utils.colorify = lambda s, _c="": s
    _stub.version = types.ModuleType("eggnogmapper.version")
    _stub.version.__VERSION__ = "3.0.1"

    stubs = {
        "eggnogmapper": _stub,
        "eggnogmapper.common": _stub.common,
        "eggnogmapper.backends": _stub.backends,
        "eggnogmapper.search": _stub.search,
        "eggnogmapper.search.search_modes": _stub.search.search_modes,
        "eggnogmapper.utils": _stub.utils,
        "eggnogmapper.version": _stub.version,
    }

    module = importlib.util.module_from_spec(spec)
    # Stubs are visible only while the script is imported; other tests need
    # the real package.
    with patch.dict(sys.modules, stubs):
        spec.loader.exec_module(module)
    return module._parse_version


_parse_version = _import_parse_version()


# ---------------------------------------------------------------------------
# Tests for _parse_version
# ---------------------------------------------------------------------------

class TestParseVersion:
    """Parametrised tests for _parse_version."""

    @pytest.mark.parametrize(
        "v_str, expected_gt, expected_lt",
        [
            # Stable release: 3.0.1 > 3.0.0 and < 4.0.0
            ("3.0.1", "3.0.0", "4.0.0"),
            # Pre-release: 3.0.0-beta7 must NOT crash; it is older than 3.0.0
            # (PEP-440 semantics: pre < release; legacy fallback strips suffix).
            ("3.0.0-beta7", None, "3.0.0"),
            # Newer major: 4.0.0 > 3.0.1
            ("4.0.0", "3.0.1", None),
            # Short version: "3.0" == Version("3.0") or tuple (3, 0)
            ("3.0", "2.9", "3.1"),
        ],
    )
    def test_parse_does_not_raise(self, v_str, expected_gt, expected_lt):
        """_parse_version must return a comparable object without raising."""
        result = _parse_version(v_str)
        assert result is not None

    @pytest.mark.parametrize("v_str", ["3.0.1", "3.0.0-beta7", "4.0.0", "3.0"])
    def test_parse_returns_comparable(self, v_str):
        """The returned object must support < comparison with another parsed version."""
        a = _parse_version(v_str)
        b = _parse_version("3.0.0")
        # Just assert the comparison doesn't raise — ordering is tested below.
        try:
            _ = a < b
        except TypeError:
            pytest.fail(
                f"_parse_version({v_str!r}) returned an incomparable object: {type(a)}"
            )

    def test_stable_gt_prerelease(self):
        """3.0.0 (stable) must compare as greater than 3.0.0-beta7 (pre-release)
        when the packaging library is used (PEP-440 semantics).
        When packaging is unavailable the fallback strips the suffix, so
        both become (3, 0, 0) and compare as equal — that is acceptable."""
        try:
            from packaging.version import Version
            assert _parse_version("3.0.0") > _parse_version("3.0.0-beta7"), (
                "packaging: stable 3.0.0 must be > pre-release 3.0.0-beta7"
            )
        except ImportError:
            # Fallback: both parse to (3, 0, 0) — equality is fine.
            assert _parse_version("3.0.0") == _parse_version("3.0.0-beta7")

    def test_301_gt_300(self):
        """3.0.1 must be greater than 3.0.0."""
        assert _parse_version("3.0.1") > _parse_version("3.0.0")

    def test_400_gt_301(self):
        """4.0.0 must be greater than 3.0.1."""
        assert _parse_version("4.0.0") > _parse_version("3.0.1")

    def test_nonsense_raises(self):
        """A completely non-numeric string should raise an exception
        (ValueError in fallback mode; InvalidVersion with packaging)."""
        with pytest.raises(Exception):
            _parse_version("nonsense")
