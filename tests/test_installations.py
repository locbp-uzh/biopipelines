from pathlib import Path

import pytest

from biopipelines import installations, manifest
from biopipelines.config_manager import ConfigManager
from biopipelines.mock import Mock


def test_two_implementations_and_default(local_config, isolated_cwd, new_pipeline, monkeypatch):
    with new_pipeline("implementations") as p:
        profiles = {"fast": {"revision": "v2", "folders": {"data": "/opt/fast"},
                             "bin_dir": "<data>/bin", "commands": ["example"], "files": ["<data>/model"]},
                    "reference": {"revision": "v1", "folders": {"data": "/opt/reference"}}}
        monkeypatch.setitem(ConfigManager()._config, "installations", {"Mock": profiles})
        original = p.folders["data"]
        a = Mock(ids=["a"], installation="fast")
        b = Mock(ids=["b"], installation="reference")
        c = Mock(ids=["c"])
        p.save()
        assert p.folders["data"] == c.producer.folders["data"] == original
        assert a.producer.folders["data"] == "/opt/fast"
        assert b.producer.folders["data"] == "/opt/reference"
        script = (Path(p.folders["runtime"]) / "001_Mock.sh").read_text(encoding="utf8")
        assert 'export PATH=/opt/fast/bin:' in script
        assert "test -x /opt/fast/bin/example" in script
        assert "test -s /opt/fast/model" in script
        tools = manifest.build(p)["tools"]
        assert tools[0]["installation"]["revision"] == "v2"
        assert "installation" not in tools[2]
        assert "installation" not in a.producer.extra_args
        other = dict(tools[0], installation=tools[1]["installation"])
        assert any("installation" in line for line in manifest.compare({"tools": [tools[0]]}, {"tools": [other]}))


def test_invalid_profile(local_config, isolated_cwd, new_pipeline, monkeypatch):
    with new_pipeline("invalid_profile"):
        Mock(ids=["control"])
        monkeypatch.setitem(ConfigManager()._config, "installations", {"Mock": {
            "misspelled": {"revision": "v2", "bin_path": "/opt"},
            "ignored": {"revision": "v1", "environments": "other"},
        }})
        for name in ["missing", "misspelled", "ignored"]:
            with pytest.raises(ValueError):
                Mock(ids=["a"], installation=name)


@pytest.mark.parametrize("bad", [{"output": "/tmp"}, {"nonexistent": "/tmp"}, {"data": "<missing>"},
                                 {"data": "$(echo bad)"}, {"data": "<data>"}])
def test_invalid_binding(bad):
    with pytest.raises(ValueError):
        installations.resolve(dict(folders=bad, environments=[]), {"data": "/data", "output": "/out"})


def test_link_in_user_overlay(local_config, isolated_cwd, new_pipeline, monkeypatch, tmp_path):
    from biopipelines.cli import _cmd_link
    path = tmp_path / ".config.local.yaml"
    path.write_text("# keep this comment\n")
    monkeypatch.setattr(ConfigManager, "_get_overlay_path", classmethod(lambda cls, variant=None: str(path)))
    args = ["Mock", "fast", "--variant", "local", "--revision", "v1", "--bin-dir", "/opt/fast/bin",
            "--command", "example", "--folder", "data=/opt/fast"]
    _cmd_link(args)
    assert "# keep this comment" in path.read_text()
    assert installations.catalog("local", "Mock") == [dict(tool="Mock", installation="fast", revision="v1")]
    with new_pipeline("linked"):
        tool = Mock(ids=["id"], installation="fast")
        assert tool.producer.folders["data"] == "/opt/fast"
    original = path.read_bytes()
    with pytest.raises(SystemExit):
        _cmd_link(args)
    assert path.read_bytes() == original


def test_model_variant_writes_its_own_command(local_config, isolated_cwd, new_pipeline, monkeypatch):
    from biopipelines.boltz2 import Boltz2
    from biopipelines.sequence import Sequence

    with new_pipeline("variant") as pipeline:
        spec = dict(revision="fork.3", bin_dir="/opt/alt/bin", commands=["boltz"],
                    folders={"BoltzCache": "/opt/alt/cache"})
        monkeypatch.setitem(ConfigManager()._config, "installations", {"Boltz2": {"fast": spec}})
        seq = Sequence(seq="AAAA", type="protein", ids="q")
        Boltz2(proteins=seq, installation="fast")
        Boltz2(proteins=seq)
        pipeline.save()
        scripts = sorted(Path(pipeline.folders["runtime"]).glob("*_Boltz2.sh"))
        a, b = [p.read_text(encoding="utf8") for p in scripts]
        assert a.index("export PATH=/opt/alt/bin:") < a.index("boltz predict")
        assert "/opt/alt/cache" in a and "/opt/alt/" not in b
        assert "--installation" not in a


def test_target_profile_revision_is_compared():
    from biopipelines import reproduce
    record = {"tools": [{"tool": "Mock", "installation": dict(name="alt", revision="v1")}]}
    target = {"installations": [dict(tool="Mock", installation="alt", revision="v1")]}
    assert not reproduce.differences(record, target)
    target["installations"][0]["revision"] = "v2"
    assert "v2" in reproduce.differences(record, target)[0]
    assert "absent" in reproduce.differences(record, {"installations": []})[0]


def test_profile_identity(local_config, monkeypatch, tmp_path):
    from biopipelines import reproduce
    from biopipelines.cli import _cmd_link
    path = tmp_path / ".config.local.yaml"
    monkeypatch.setattr(ConfigManager, "_get_overlay_path", classmethod(lambda cls, variant=None: str(path)))
    _cmd_link(["Mock", "fast", "--variant", "local", "--revision", "v1", "--bin-dir", "/opt/bin",
               "--precision", "fp32", "--backend", "cpu", "--implementation", "demo",
               "--checkpoint", "v1", "--mode", "reference", "--image-digest", "sha256:" + "a"*64])
    profile, = installations.catalog("local", "Mock")
    assert profile["backend"] == "cpu" and "bin_dir" not in profile
    target = {"installations": [profile]}
    record = {"tools": [{"tool": "Mock", "installation": dict(profile, name="fast", precision="bf16")}]}
    diff, = reproduce.differences(record, target)
    assert "precision" in diff


def test_native_backend_flag(local_config, isolated_cwd, new_pipeline, monkeypatch):
    from biopipelines.alphafold import AlphaFold
    from biopipelines.sequence import Sequence
    with new_pipeline("native_flag") as pipeline:
        spec = dict(revision="1.6.3", flags=["use-fast-kernels"])
        monkeypatch.setitem(ConfigManager()._config, "installations", {"AlphaFold": {"fast": spec}})
        s = Sequence(seq="AAAA", type="protein", ids="q")
        AlphaFold(proteins=s, installation="fast")
        AlphaFold(proteins=s)
        pipeline.save()
        scripts = sorted(Path(pipeline.folders["runtime"]).glob("*_AlphaFold.sh"))
        a, b = [p.read_text(encoding="utf8") for p in scripts]
        assert '"--use-fast-kernels"' in a and "--use-fast-kernels" not in b
