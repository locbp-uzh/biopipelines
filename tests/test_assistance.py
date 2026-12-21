import json
from pathlib import Path

import pytest

from biopipelines import assistance, diagnosis, remote, ReviewSet

fs = remote.LocalFS()


def job(root, name, seconds=8, marker="COMPLETED"):
    path = root / name
    (path / "RunTime").mkdir(parents=True)
    step = path / "001_Mock"
    (step / "tables").mkdir(parents=True)
    (step / "tables/scores.csv").write_text("id,quality\n001,3\n002,6\n")
    (path / "Logs").mkdir()
    if marker:
        (path / ("001_Mock_" + marker)).touch()
    (path / "manifest.json").write_text(json.dumps(dict(hash="same", created=name,
        tools=[dict(tool="Mock", order=1, parameters={"passed": {"ids": ["001", "002"]}})])))
    (path / "RunTime/usage.json").write_text(json.dumps(dict(elapsed_seconds=seconds)))
    (path / "RunTime/pipeline_graph.json").write_text(json.dumps(
        dict(pipeline=dict(output_folder=str(path)), steps=[dict(output_folder=str(step), resources={"gpu":"A"})])))
    return str(path)


def test_plan_needs_two_matching_completed_runs(tmp_path):
    a = job(tmp_path, "run_001", 15)
    b = job(tmp_path, "run_002", 21)
    c = job(tmp_path, "run_003", marker=None)
    assert assistance.plan(c, fs, [a, a])["estimate"] is None
    plan = assistance.plan(c, fs)
    assert plan["estimate"]["elapsed_seconds"] == dict(n=2, median=18, low=15, high=21)
    assert plan["gpu_steps"] == 1 and plan["input_ids_per_step"]["1"] == 2
    assert not plan["completed_candidates"]
    assert assistance.handoff(c, fs)["latest_completed_by_creation"] == "run_002"


def test_delta_and_error_evidence(tmp_path):
    a = job(tmp_path, "run_001", marker=None)
    start = assistance.context(a, fs)
    cursor = start["cursor"]
    assert not assistance.context(a, fs, "delta", cursor)["changed"]
    (Path(a) / "001_Mock_FAILED").touch()
    (Path(a) / "Logs/001_Mock.log").write_text("Traceback\nModuleNotFoundError: demo")
    delta = assistance.context(a, fs, "delta", cursor)
    assert delta["changed"]["001_Mock"]["status"] == "failed"
    assert delta["next"]["tool"] == "bp_diagnose"
    report = diagnosis.diagnose(a)
    assert report["steps"][0]["diagnostic"]["hypothesis"] == "environment"
    assert report["recovery"]["inspect_before_retry"] == ["001_Mock"]
    with pytest.raises(ValueError):
        assistance.context(job(tmp_path, "run_002"), fs, "delta", cursor)


def test_compare_joins_exact_ids_not_positions(tmp_path):
    a, b = job(tmp_path, "run_001"), job(tmp_path, "run_002", 11)
    scores = Path(b) / "001_Mock/tables/scores.csv"
    scores.write_text("id,quality\n002,9\n1,1\n")
    compare = assistance.compare(a, b, fs, "001_Mock", "scores", "quality")
    assert compare["usage_delta"] == {"elapsed_seconds": 3}
    assert compare["removed"]["sample"] == ["001"]
    assert compare["added"]["sample"] == ["1"]
    assert compare["metrics"]["quality"]["change"]["median"] == 3
    scores.write_text("id,quality\n002,9\n002,1\n")
    with pytest.raises(ValueError, match="duplicate"):
        assistance.compare(a, b, fs, "001_Mock", "scores")


def test_review_portable_json(tmp_path):
    data = dict(schema="biopipelines.review/1", author="human",
                items=[dict(id="002", version="a"*64, job="a", step="001_Mock", note="review")])
    path = tmp_path / "review.json"
    ReviewSet(data).save(path)
    assert ReviewSet.load(path).ids_for("a", "001_Mock") == ["002"]
    with pytest.raises(ValueError, match="stale"):
        ReviewSet.load(path).ids_for("a", "001_Mock", "b"*64)
    with pytest.raises(ValueError):
        ReviewSet(dict(data, items=data["items"]*2))


@pytest.mark.anyio
async def test_mcp_suggests_next_reads_without_explicit_prompt(tmp_path):
    pytest.importorskip("mcp")
    from biopipelines.mcp_server import build_server
    server = build_server()
    a = job(tmp_path, "run_001")
    b = job(tmp_path, "run_002", marker="FAILED")
    async def call(name, **args):
        result = await server.call_tool(name, {"host": "", **args})
        return result.content[0].text
    assert "bp_visualize" in await call("bp_status", job=a)
    assert "bp_diagnose" in await call("bp_status", job=b)
    for name in ("bp_plan", "bp_handoff", "bp_context"):
        assert "error" not in json.loads(await call(name, job=a))
    result = json.loads(await call("bp_compare", job=a, against=b, step="001_Mock", table="scores"))
    assert result["shared"] == 2
