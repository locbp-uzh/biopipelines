import json
from pathlib import Path
from unittest.mock import patch

import pytest
import yaml

from biopipelines import cli, doctor
from biopipelines.config_manager import ConfigManager, config_root, runtime_root


@pytest.fixture
def site(tmp_path, monkeypatch):
    path = tmp_path / "my site"
    cli._cmd_init([str(path), "--variant", "cluster"])
    monkeypatch.setenv("BIOPIPELINES_CONFIG_DIR", str(path))
    monkeypatch.setenv("BIOPIPELINES_CONFIG_VARIANT", "cluster")
    return path


def test_config_dir(site, monkeypatch):
    assert config_root() == str(site)
    assert runtime_root() != config_root()
    assert cli._discover_variants() == ["cluster"]
    assert Path(ConfigManager._get_config_path("cluster")) == site / "config.cluster.yaml"
    assert Path(ConfigManager._get_overlay_path("cluster")) == site / ".config.cluster.yaml"
    before = (site / "config.cluster.yaml").read_bytes()
    with pytest.raises(SystemExit, match="already exists"):
        cli._cmd_init([str(site), "--variant", "cluster"])
    assert (site / "config.cluster.yaml").read_bytes() == before
    monkeypatch.setenv("BIOPIPELINES_CONFIG_DIR", "relative")
    with pytest.raises(RuntimeError, match="absolute"):
        config_root()


def test_read_only_site(site, monkeypatch):
    original = ConfigManager._variant
    monkeypatch.setattr(doctor.shutil, "which", lambda cmd, **kwargs: None if cmd == "sbatch" else cmd)
    with patch("subprocess.run", side_effect=AssertionError):
        report = doctor.inspect_host()
    assert ConfigManager._variant == original
    assert report["status"] == "error"
    assert any(c["name"] == "sbatch" and c["status"] == "error" for c in report["checks"])
    assert [p.name for p in site.iterdir()] == ["config.cluster.yaml"]
    assert doctor.inspect_host("../invalid")["status"] == "error"


def test_profile_and_job(site, monkeypatch):
    monkeypatch.setattr(doctor.shutil, "which", lambda cmd, **kwargs: cmd)
    spec = dict(name="mine", revision="v1", bin_dir=site.parent.as_posix(), files=[(site.parent / "empty").as_posix()])
    (site.parent / "empty").touch()
    (site / ".config.cluster.yaml").write_text(yaml.safe_dump(
        {"installations": {"Mock": {"mine": {k:v for k,v in spec.items() if k != "name"}}}}))
    report = doctor.inspect_host(tool="Mock", installation="mine")
    assert report["status"] == "error"
    assert str(site) not in json.dumps(report)
    (site.parent / "empty").write_text("ok")
    assert doctor.inspect_host(tool="Mock", installation="mine")["status"] == "ok"
    (site / "manifest.json").write_text(json.dumps(dict(
        variant="cluster", tools=[dict(tool="Mock", installation=dict(spec, revision="old"))])))
    result = doctor.inspect_host(job=site)
    assert any(c["name"] == "Mock revision" and c["status"] == "error" for c in result["checks"])


def test_saved_site_is_not_the_active_site(site, monkeypatch):
    monkeypatch.setattr(doctor.shutil, "which", lambda cmd, **kwargs: cmd)
    (site / "manifest.json").write_text(json.dumps({"variant": "local", "tools": []}))
    result = doctor.inspect_host(job=site)
    assert result["variant"] == "cluster"
    assert any(c["name"] == "saved variant" and c["status"] == "error" for c in result["checks"])


def test_invalid_site(site):
    (site / ".config.cluster.yaml").write_text("machine:\n  env_manager:\n    name: invalid\n")
    assert doctor.inspect_host()["status"] == "error"


def test_compact_mock_parents():
    from pipe_scripts.pipe_mock import _resolve_parent_ids
    from biopipelines.assistance import _declared_count
    ids = ["x_<0..4>", "y"]
    actual, _ = _resolve_parent_ids(dict(parent_ids=ids))
    assert actual == ["x_0", "x_1", "x_2", "x_3", "x_4", "y"]
    assert _declared_count(ids) == len(actual)
    assert _declared_count("x_<0..4>") == 5


@pytest.mark.anyio
async def test_mcp_doctor(site):
    pytest.importorskip("mcp")
    from biopipelines.mcp_server import build_server
    response = await build_server().call_tool("bp_doctor", {"variant": "missing"})
    result = json.loads(response.content[0].text)
    assert result["status"] == "error"
    assert "Current host" in result["scope"]
