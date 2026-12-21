import json
from pathlib import Path
from types import SimpleNamespace
from unittest.mock import patch
import runpy

import pytest

from biopipelines import assistance, remote, review
from biopipelines.load import Load
from tests.test_assistance import job


def test_runtime_launchers(tmp_path, monkeypatch):
    root = Path(__file__).resolve().parents[1]
    monkeypatch.chdir(root)
    with patch("setuptools.setup"), patch("setuptools.command.build_py.build_py.run"):
        builder = runpy.run_path("setup.py")["RuntimeBuild"]
        from setuptools import Distribution
        command = builder(Distribution())
        command.build_lib = str(tmp_path)
        command.run()
    for launcher in ("run", "submit"):
        assert launcher in (root / "MANIFEST.in").read_text().split()
        script = tmp_path / "biopipelines" / "_runtime" / launcher
        assert script.read_bytes() == (root / launcher).read_bytes().replace(b"\r\n", b"\n")


@pytest.mark.parametrize("files", ["xy", "shared.csv", "map.csv"])
def test_shared_paths(files):
    step = object.__new__(Load)
    step.filtered_ids = {"b"}
    step.recovery = {}
    step.stream_map_path = lambda name: "filtered.csv"
    original = {"s": dict(ids=["a", "b"], files=files, map_table="map.csv")}
    result = step._apply_filter_to_output_structure(original)["s"]
    assert result["ids"] == ["b"]
    assert result["files"] == ("filtered.csv" if files == "map.csv" else files)
    step._filter_missing_ids(original, {"a"})
    assert original["s"]["files"] == files
    assert original["s"]["ids"] == ["b"]


def test_source_tracks_actual_order_and_external_inputs(tmp_path):
    folder = tmp_path / "002_Mock"
    folder.mkdir()
    (tmp_path / "manifest.json").write_text(json.dumps(dict(tools=[
        dict(order=2, tool="Internal"), dict(order=3, tool="Mock", tool_version="v3")])))
    table, mapping = tmp_path / "external.csv", tmp_path / "mapping.csv"
    output = SimpleNamespace(tables=SimpleNamespace(_tables={"scores": SimpleNamespace(path=table)}),
                             streams={"s": SimpleNamespace(map_table=mapping)})
    info = dict(execution_order=3, tool_name="Mock")
    def source():
        return review.source(folder, tmp_path, output, info)
    for file in (table, mapping):
        file.write_text("id,value\na,1\n")
    assert source()["release"] == "v3"
    for file in (table, mapping):
        before = source()["version"]
        file.write_text("id,value\na,2\n")
        assert source()["version"] != before
    info["execution_order"] = 2
    assert source()["tool"] is None


def test_symlinked_csv(tmp_path):
    folder = tmp_path / "001_Mock"
    folder.mkdir()
    target = tmp_path / "table.csv"
    target.write_text("id\na\n")
    try:
        (folder / "data.csv").symlink_to(target)
    except OSError:
        pytest.skip("Symlink creation unavailable")
    output = SimpleNamespace(tables=None, streams={})
    before = review.source(folder, tmp_path, output, {})
    target.write_text("id\nb\n")
    assert before["version"] != review.source(folder, tmp_path, output, {})["version"]


def test_plan_counts(tmp_path):
    root = Path(job(tmp_path, "run_001"))
    graph = root / "RunTime/pipeline_graph.json"
    data = json.loads(graph.read_text())
    data["steps"][0]["resources"] = dict(gpu=" None ", gpus=1)
    graph.write_text(json.dumps(data))
    manifest = root / "manifest.json"
    data = json.loads(manifest.read_text())
    ids = ["x_<0..49>"]
    data["tools"][0]["parameters"]["passed"]["ids"] = ids
    manifest.write_text(json.dumps(data))
    (root / "001_Mock/.expected_outputs.json").write_text(json.dumps(dict(
        output_structure=dict(s=dict(ids=ids, files=[]), lazy=dict(ids=["x_[n]"], files=[])))))
    plan = assistance.plan(str(root), remote.LocalFS())
    assert plan["gpu_steps"] == 0
    assert plan["input_ids_per_step"] == {"1": 50}
    assert plan["declared_per_stream"]["001_Mock"] == {"s": 50, "lazy": None}


@pytest.mark.anyio
async def test_review_scope(renderers_config, isolated_cwd, new_pipeline):
    pytest.importorskip("mcp")
    from biopipelines import mcp_server, visualize
    from tests.test_visualize import _fixture_step
    server = mcp_server.build_server()
    folder, _ = _fixture_step(new_pipeline("verify_scope"))
    output, info, root = visualize.load_step(folder)
    origin = review.source(folder, root, output, info)
    assert origin["tool"] == "Mock"

    async def verify(*items):
        data = dict(schema=review.SCHEMA, author="test", items=list(items))
        result = await server.call_tool("bp_review", {"data": data, "folder": str(folder)})
        return json.loads(result.content[0].text)

    bad = await verify(dict(origin, id="absent"))
    assert not bad["verified"] and "next" not in bad and "absent" in bad["error"]
    item = dict(origin, id="s1")
    assert (await verify(item))["verified"]
    partial = await verify(item, dict(item, step="002_Mock"))
    assert not partial["verified"] and partial["unchecked_items"] == 1
    assert partial["next"]["ids"] == ["s1"]
