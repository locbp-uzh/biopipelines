import json
import os
from pathlib import Path
import sys
import time

import pandas as pd
import pytest

from biopipelines import diagnosis, msa_integrity
from pipe_scripts import pipe_msa, pipe_mmseqs2_sequences as mm


def test_diagnose_table_only(tmp_path):
    step = tmp_path / "001_Mock_a"
    step.mkdir()
    (tmp_path / "001_Mock_COMPLETED").touch()
    (step / ".expected_outputs.json").write_text(json.dumps({"output_structure": {"tables": {}}}))
    result = diagnosis.diagnose(str(tmp_path))
    report = result["steps"][0]
    assert report["finding"] == "unknown" and "table rows" in report["reason"]
    assert report["next_action"] == "inspect_outputs_directly"
    assert result["next"] == {"tool": "bp_visualize", "step": step.name}
    assert not result["recovery"]["verify_before_reuse"]


def test_diagnose_misleading_success(tmp_path):
    step = tmp_path / "001_Mock_a"
    (tmp_path / "001_Mock_COMPLETED").touch()
    (step / "records").mkdir(parents=True)
    (step / "tables").mkdir()
    data = {"records": {"files": [], "ids": ["001", "002", "003", "004"],
                        "map_table": "/old/records/records_map.csv"}}
    (step / ".expected_outputs.json").write_text(json.dumps({"output_structure": data}))
    path = step / "records/records_map.csv"
    path.write_text("id\n001\n001\n004\n005\n")
    (step / "tables/missing.csv").write_text("id,kind,cause\n002,failure,lost\n004,failure,old\n")
    report = diagnosis.diagnose(str(tmp_path))["steps"][0]
    assert report["marker"] == "completed"
    assert report["finding"] == "inconsistent"
    stream = report["streams"]["records"]
    assert stream["failures"]["sample"] == ["002"]
    assert stream["conflicting"]["sample"] == ["004"]
    assert stream["unresolved"]["sample"] == ["003"]
    assert stream["unexpected"]["sample"] == ["005"]
    assert stream["duplicate"]["sample"] == ["001"]
    path.unlink()
    assert diagnosis.diagnose(str(tmp_path))["steps"][0]["finding"] == "unknown"


def test_lost_pulse_and_partial(tmp_path, monkeypatch):
    path = tmp_path / "results"
    path.mkdir()
    pulse = path / "job.heartbeat"
    pulse.write_text("local")
    os.utime(pulse, (time.time() - 240,) * 2)
    assert mm.wait_for_status(tmp_path, "job", 1000).startswith("FAILED")
    (path / "job.status").write_text("SUCCESS\npartial=1/2\n")
    assert mm.wait_for_status(tmp_path, "job", 5) == "PARTIAL"
    assert mm.wait_for_status(tmp_path, "lost", 0) is None


@pytest.mark.parametrize("bad", [">a\nABC\n>b\n", ">a\nABC\n>b\nA\n", ">a\nAAA\n", ">a\nABC\x00\n"])
def test_reject_incomplete(tmp_path, bad):
    path = tmp_path / "a.a3m"
    path.write_text(bad)
    with pytest.raises(ValueError):
        msa_integrity.validate(path, "ABC")


def test_failed_publication_preserves_previous(tmp_path, monkeypatch):
    path = tmp_path / "out.csv"
    path.write_text("old")

    def full(*args):
        raise OSError("disk full")

    monkeypatch.setattr(os, "replace", full)
    with pytest.raises(OSError, match="disk full"), msa_integrity.staged(path) as tmp:
        Path(tmp).write_text("new")
    assert path.read_text() == "old"


def test_resume_only_invalid(tmp_path, monkeypatch):
    inputs = tmp_path / "in.csv"
    inputs.write_text("id,sequence\n001,ABC\n002,ABC\n003,ABC\n004,ABC\n")
    out = tmp_path / "msas"
    out.mkdir()
    (out / "001.csv").write_text("key,sequence\n-1,ABC\n")
    (out / "002.a3m").write_text(">q\nABC\n>ref\nABC\n")
    (out / "003.csv").write_text("key,sequence\n-1,AXX\n")
    missing = tmp_path / "missing.csv"
    monkeypatch.setattr(sys, "argv", ["mm", str(inputs), str(out / "map.csv"), "unused",
                                      "--server_dir", str(tmp_path), "--missing_csv", str(missing)])
    batches = []
    monkeypatch.setattr(mm, "check_and_resubmit_server", lambda _: None)

    def submit(server, batch, fmt, staging):
        batches.append([i for i, _ in batch])
        (Path(staging) / "0.a3m").write_text(">a\nABC\n")
        return "job"

    monkeypatch.setattr(mm, "submit_batch_job", submit)
    monkeypatch.setattr(mm, "wait_for_status", lambda *_: "PARTIAL" if len(batches) == 1 else "SUCCESS")
    with pytest.raises(SystemExit) as exc:
        mm.main()
    assert exc.value.code == 1
    assert pd.read_csv(missing, dtype=str).id.tolist() == ["004"]
    mm.main()
    monkeypatch.setattr(mm, "check_and_resubmit_server", lambda _: pytest.fail("no work"))
    mm.main()
    assert batches == [["003", "004"], ["004"]]
    assert pd.read_csv(out / "map.csv", dtype=str).id.tolist() == ["001", "002", "003", "004"]
    assert (out / "002.a3m_meta").is_file()


def test_conversion_cache(tmp_path, monkeypatch):
    src = tmp_path / "in.csv"
    src.write_text("key,sequence\n-1,ABC\n")
    table = tmp_path / "map.csv"
    pd.DataFrame([dict(id="a", file=str(src), sequence="ABC")]).to_csv(table, index=False)
    folder = tmp_path / "out"
    config = tmp_path / "config.json"
    config.write_text(json.dumps(dict(input_msa_table=str(table), selected_ids=["a"], convert="a3m",
                                    output_folder=str(folder), output_msas_csv=str(folder / "map.csv"),
                                    local_missing_csv=str(folder / "missing.csv"))))
    monkeypatch.setattr(sys, "argv", ["msa", "--config", str(config)])
    pipe_msa.main()
    with monkeypatch.context() as m:
        m.setattr(pipe_msa, "convert_csv_to_a3m", lambda *_: pytest.fail("cache miss"))
        pipe_msa.main()
    src.with_suffix(".a3m_meta").write_text("#3\t1\noriginal\n")
    pipe_msa.main()
    assert ">original" in (folder / "a.a3m").read_text()
    (folder / "a.a3m").write_text("corrupt")
    pipe_msa.main()
    assert ">original" in (folder / "a.a3m").read_text()
    src.write_text("key,sequence\n-1,AXX\n")
    pipe_msa.main()
    assert pd.read_csv(folder / "map.csv").empty
    assert "Query differs" in (folder / "missing.csv").read_text()


def test_restart_during_conversion(tmp_path, monkeypatch):
    inputs = tmp_path / "in.csv"
    inputs.write_text("id,sequence\na,ABC\nb,ABC\n")
    out = tmp_path / "msas"
    monkeypatch.setattr(sys, "argv", ["mm", str(inputs), str(out / "map.csv"), "unused",
                                      "--server_dir", str(tmp_path)])
    monkeypatch.setattr(mm, "check_and_resubmit_server", lambda _: None)

    def submit(_, batch, fmt, staging):
        for i in range(len(batch)):
            (Path(staging) / f"{i}.a3m").write_text(">a\nABC\n")
        return "job"

    with monkeypatch.context() as m:
        m.setattr(mm, "submit_batch_job", submit)
        m.setattr(mm, "wait_for_status", lambda *_: "SUCCESS")
        m.setattr(mm, "materialize", lambda *_: sys.exit(137))
        with pytest.raises(SystemExit):
            mm.main()
    monkeypatch.setattr(mm, "check_and_resubmit_server", lambda _: pytest.fail("duplicate search"))
    mm.main()
    assert pd.read_csv(out / "map.csv").id.tolist() == ["a", "b"]


def test_recovery_partition_without_search(tmp_path, monkeypatch):
    ids = [f"id{i}" for i in range(5265)]
    inputs = tmp_path / "in.csv"
    pd.DataFrame(dict(id=ids, sequence="ABC")).to_csv(inputs, index=False)
    out = tmp_path / "msas"
    monkeypatch.setattr(sys, "argv", ["mm", str(inputs), str(out / "map.csv"), "unused",
                                      "--server_dir", str(tmp_path)])
    monkeypatch.setenv("BP_MSA_BATCH_SIZE", "1024")
    valid = set(ids[:3927])
    raw = set(ids[3927:4399])
    converted = []
    monkeypatch.setattr(mm, "check_and_resubmit_server", lambda _: None)
    original_isfile = os.path.isfile
    original_is_file = Path.is_file
    monkeypatch.setattr(os.path, "isfile", lambda path: (Path(path).stem in valid and str(path).endswith(".csv"))
                        or original_isfile(path))
    monkeypatch.setattr(Path, "is_file", lambda p: (p.stem in raw and p.parent.name == ".raw") or original_is_file(p))
    monkeypatch.setattr(msa_integrity, "validate", lambda *_: "ABC")
    monkeypatch.setattr(msa_integrity, "read_record", lambda *_: {})

    def convert(source, target, sid, seq, mask):
        converted.append(sid)
        return dict(id=sid, sequence=seq, file=target)

    def submit(_, batch, fmt, staging):
        assert len(converted) == 472 and set(converted) == raw
        assert [sid for sid, seq in batch] == ids[4399:]
        assert len(batch) == 866
        raise InterruptedError("mock queue reached")

    monkeypatch.setattr(mm, "materialize", convert)
    monkeypatch.setattr(mm, "submit_batch_job", submit)
    with pytest.raises(InterruptedError, match="mock queue"):
        mm.main()


def test_nested_folder_conflicting_markers(tmp_path):
    folder = tmp_path / "group"
    (folder / "001_Mock").mkdir(parents=True)
    for suffix in ("FAILED", "COMPLETED"):
        (folder / f"001_Mock_{suffix}").touch()
    (tmp_path / "RunTime").mkdir()
    graph = {"pipeline": {"output_folder": "/old"}, "steps": [{"output_folder": "/old/group/001_Mock"}]}
    (tmp_path / "RunTime/pipeline_graph.json").write_text(json.dumps(graph))
    step = diagnosis.diagnose(str(tmp_path))["steps"][0]
    assert step["marker"] == "failed"
    assert step["finding"] == "inconsistent"
    assert step["step"] == "group/001_Mock"
