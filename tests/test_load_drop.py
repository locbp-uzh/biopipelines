"""`Load(drop=...)` leaves out a stream whose files were deliberately not brought along.

A folder copied between machines without one of its streams still declares it, and the completion check of the Load step looks for every declared file.
`validate_files=False` does not help, because it only skips the configuration-time reconciliation, so the step was marked FAILED while every stream the consumers read was intact.
"""

import csv
import os
import sys

import pytest

from tests.test_load_partial_recovery import IDS, _build, loadable_env  # noqa: F401

REPO_ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))


@pytest.fixture
def checker():
    sys.path.insert(0, os.path.join(REPO_ROOT, "pipe_scripts"))
    import pipe_check_completion
    yield pipe_check_completion
    sys.path.remove(os.path.join(REPO_ROOT, "pipe_scripts"))


def _with_absent_msas(tool_folder):
    """A complete Mock folder that also declares an msas stream whose files stayed behind."""
    import json

    _build(tool_folder)
    msa_folder = os.path.join(tool_folder, "msas")
    os.makedirs(msa_folder)
    map_table = os.path.join(msa_folder, "msas_map.csv")
    with open(map_table, "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["id", "file", "value"])
        for sid in IDS:
            w.writerow([sid, os.path.join(msa_folder, f"{sid}.a3m"), ""])
    manifest = os.path.join(tool_folder, ".expected_outputs.json")
    with open(manifest) as f:
        result = json.load(f)
    result["output_structure"]["msas"] = {
        "name": "msas", "ids": list(IDS),
        "files": [os.path.join(msa_folder, "<id>.a3m")],
        "map_table": map_table, "format": "a3m", "metadata": {},
    }
    with open(manifest, "w") as f:
        json.dump(result, f)
    return tool_folder


def _check(checker, folder, **kw):
    from biopipelines.load import Load

    out = Load(folder, **kw).get_output_files()
    declared = {k: (v.to_dict() if hasattr(v, "to_dict") else v) for k, v in out.items()
                if k != "tables"}
    declared["tables"] = {n: t.to_dict() for n, t in out["tables"].items()}
    return out, checker.check_expected_outputs(declared, "Load", folder)


@pytest.mark.parametrize("validate_files", [True, False])
def test_an_absent_stream_fails_the_check_whatever_validate_files_says(
        loadable_env, checker, tmp_path, validate_files):
    folder = _with_absent_msas(str(tmp_path / "001_Mock"))
    _out, (ok, missing) = _check(checker, folder, validate_files=validate_files)
    assert not ok
    assert list(missing) == ["msas"]


@pytest.mark.parametrize("drop", ["msas", ["msas"]])
def test_a_dropped_stream_is_neither_declared_nor_checked(loadable_env, checker, tmp_path, drop):
    folder = _with_absent_msas(str(tmp_path / "001_Mock"))
    out, (ok, missing) = _check(checker, folder, drop=drop)
    assert "msas" not in out
    assert list(out["structures"].ids) == IDS
    assert ok and missing == {}


def test_drop_refuses_a_name_that_is_not_a_stream(loadable_env, tmp_path):
    from biopipelines.load import Load

    folder = _with_absent_msas(str(tmp_path / "001_Mock"))
    with pytest.raises(ValueError, match=r"msa.*Its streams are: \['msas', 'structures'\]"):
        Load(folder, drop="msa")
    with pytest.raises(ValueError, match="does not declare as a stream"):
        Load(folder, drop="tables")
