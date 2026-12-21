import csv
import json
from pathlib import Path

import pytest

from biopipelines.load import Load
from pipe_scripts.pipe_load_output_filter import filter_tables
from tests.test_load_partial_recovery import IDS, _build, loadable_env  # noqa: F401


@pytest.mark.parametrize("selection", [[], [IDS[1], IDS[8]]])
def test_filtered_copies(loadable_env, tmp_path, selection):
    source = tmp_path / "001_Mock"
    _build(str(source), tables={"scores": [[i, "001"] for i in IDS], "missing": []})
    originals = {p: p.read_bytes() for p in source.rglob("*.csv")}
    step = Load(str(source), filter=f"id in {selection!r}")
    step.output_folder = str(tmp_path / "002_Load")
    config = Path(step.configuration_path("filter_config.json"))
    config.parent.mkdir(parents=True, exist_ok=True)
    out = step.get_output_files()
    step.generate_script("load.sh")
    plan = json.loads(config.read_text())
    paths = [Path(out["tables"]["scores"].info.path), Path(out["structures"].map_table)]
    missing = Path(out["tables"]["missing"].info.path)
    assert out["structures"].ids == selection
    for attempt in range(2):
        if attempt:
            for path in paths + [missing]:
                path.write_text("id,score\nstale,1\n")
        assert filter_tables(plan) == 0
        for path in paths:
            with path.open() as f:
                assert [r["id"] for r in csv.DictReader(f)] == selection
        assert missing.read_text().splitlines() == ["id,removed_by,kind,cause"]
        assert originals == {p: p.read_bytes() for p in originals}
    (source / "tables" / "missing.csv").unlink()
    with pytest.raises(FileNotFoundError):
        filter_tables(plan)

@pytest.mark.parametrize("filtered", [True, False])
def test_load_to_msa(local_config, isolated_cwd, new_pipeline, tmp_path, monkeypatch, filtered):
    import sys
    from biopipelines.msa import MSA
    from pipe_scripts import pipe_msa

    source = tmp_path / "001_Mock"
    ids = [f"q{i}" for i in range(12)]
    keep = [ids[2], ids[9]]
    _build(str(source), tables={"msas": [], "missing": []})
    table = source / "tables" / "msas.csv"
    with table.open("w", newline="") as f:
        writer = csv.writer(f)
        writer.writerow(["id", "file", "sequence"])
        for key in ids:
            path = source / f"{key}.csv"
            if key in keep:
                path.write_text("key,sequence\n-1,AAA\n")
            writer.writerow([key, str(path), "AAA"])
    manifest = source / ".expected_outputs.json"
    data = json.loads(manifest.read_text())
    out = data["output_structure"]
    del out["structures"]
    out["msas"] = {"name": "msas", "ids": ids, "files": [str(source / "<id>.csv")],
                   "map_table": str(table), "format": "csv", "metadata": {}}
    manifest.write_text(json.dumps(data))
    with new_pipeline("selected") as pipeline:
        loaded = Load(str(source), filter=f"id in {keep!r}" if filtered else None)
        stream = loaded.streams.msas if filtered else loaded.streams.msas.filter_by_ids(keep)
        result = MSA(stream, convert="a3m")
        pipeline.save()
    if filtered:
        config = Path(loaded.producer.configuration_path("filter_config.json"))
        filter_tables(json.loads(config.read_text()))
    reads = []
    convert = pipe_msa.convert_csv_to_a3m

    def record(src, dst):
        reads.append(Path(src).stem)
        return convert(src, dst)

    monkeypatch.setattr(pipe_msa, "convert_csv_to_a3m", record)
    monkeypatch.setattr(sys, "argv", ["pipe_msa", "--config", result.producer.config_json])
    pipe_msa.main()
    assert reads == result.streams.msas.ids_expanded == keep
    with open(result.streams.msas.map_table) as f:
        assert [r["id"] for r in csv.DictReader(f)] == keep
    assert sorted(p.stem for p in Path(result.streams.msas.map_table).parent.glob("*.a3m")) == keep
