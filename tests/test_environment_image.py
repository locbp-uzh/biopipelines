import shutil
import hashlib
import subprocess
import sys
import zipfile
from unittest.mock import patch

import pytest

from biopipelines.environment_image import main, pins, tool_specs
from biopipelines.base_config import BaseConfig


def test_uv_installs_phases_and_activates(config_variant, tmp_path):
    cm = config_variant("venv_local")
    cm._config["machine"]["env_manager"]["installer"] = "uv"
    env = tmp_path / "environments"
    env.mkdir()
    (env / "demo.pip.1.txt").write_text("# bp:no-deps\nexample==1\n")
    (env / "demo.pip.2.txt").write_text("other==2\n")
    script = BaseConfig._env_install_block("demo", "venv", tmp_path.as_posix())
    assert "uv venv --seed" in script
    assert cm.get_activate_command("demo") in script
    assert script.count("uv pip install") == 2
    assert "uv pip install --no-deps" in script
    assert script.index(".1.txt") < script.index(".2.txt")
    assert cm.get_venv_path("demo") + "/bin/python" in script


@pytest.mark.parametrize("bad", ["-e ./local", "pkg @ https://private", "--index-url abc",
                                 "abc==1\nABC==2", "# empty", "one>=2", "a==1; echo bad"])
def test_refuse_unsafe_or_incomplete_pins(bad):
    with pytest.raises(ValueError):
        pins(bad)


def test_build_separate_context(tmp_path):
    source = tmp_path / "pins"
    source.write_text("demo==1 # private\n# hidden\n")
    dest = tmp_path / "out"
    args = [str(dest), "--requirements", str(source), "--base", "python:3.12",
            "--build", "podman", "--tag", "localhost/demo:1"]
    with patch("biopipelines.environment_image.subprocess.run") as run:
        main(args)
        run.assert_called_once_with(["podman", "build", "--tag", "localhost/demo:1", "."],
                                    cwd=dest, check=True)
        assert (dest / "requirements.txt").read_bytes() == b"demo==1\n"
        assert {p.name for p in dest.iterdir()} == {"requirements.txt", "Dockerfile", ".dockerignore"}
        with pytest.raises(SystemExit):
            main(args)
        assert run.call_count == 1


def test_export_on_same_host(tmp_path):
    source = tmp_path / "pins"
    source.write_text("demo==1\n")
    dest = tmp_path / "out"
    image = dest / "environment.sqsh"

    def fake(cmd, **kwargs):
        if cmd[0] == "enroot":
            assert cmd[-1] == "podman://localhost/demo:1"
            image.write_bytes(b"hsqsdata")

    with patch("biopipelines.environment_image.subprocess.run", side_effect=fake):
        main([str(dest), "--requirements", str(source), "--base", "python:3.12",
              "--build", "podman", "--tag", "localhost/demo:1", "--sqsh"])
    assert (dest / "environment.sqsh.sha256").read_text().split()[0] == hashlib.sha256(b"hsqsdata").hexdigest()
    assert "environment.sqsh" in (dest / "environment.toml").read_text()


def test_sif_bundle_has_relative_checksum_paths(tmp_path, monkeypatch):
    from biopipelines.bundle import verify
    monkeypatch.chdir(tmp_path)
    source = tmp_path / "pins"
    source.write_text("demo==1\n")
    dest = tmp_path / "bundle"
    script = tmp_path / "script.py"
    script.write_text("raise Exception('do not execute')")
    wheel = tmp_path / "biopipelines-1.0-py3-none-any.whl"
    wheel.write_bytes(b"demo")

    def fake(cmd, **kwargs):
        if cmd[1] == "build":
            assert kwargs["env"]["APPTAINER_BINDPATH"] == ""
            (dest / "base.sif").write_bytes(b"test")
        elif cmd[1] == "exec":
            if "--no-index" in cmd:
                runtime = dest / "framework/biopipelines/_runtime"
                runtime.mkdir(parents=True)
                (runtime / "config.local.yaml").touch()
            if "venv" in cmd or "check" in cmd:
                return
            assert "--target" in cmd
            (dest / "packages/demo.py").write_text("pass")

    with patch("biopipelines.environment_image.subprocess.run", side_effect=fake):
        main(["bundle", "--requirements", str(source), "--base", "python:3.12", "--build", "apptainer",
              "--archive", "--pipeline", str(script), "--wheel", str(wheel)])
    assert (tmp_path / "bundle.tar.sha256").read_text().split()[0] == hashlib.sha256(
        (tmp_path / "bundle.tar").read_bytes()).hexdigest()
    sums = (dest / "SHA256SUMS").read_text()
    assert "  packages/demo.py" in sums and "  base.sif" in sums
    assert str(tmp_path) not in (dest / "run").read_text() + sums
    result = verify(tmp_path / "bundle.tar", (tmp_path / "bundle.tar.sha256").read_text().split()[0],
                    tmp_path / "copy")
    assert result["pipeline_sha256"] == hashlib.sha256(script.read_bytes()).hexdigest()
    assert result["wheel_sha256"] == hashlib.sha256(wheel.read_bytes()).hexdigest()
    assert (tmp_path / "copy/pipeline.py").read_bytes() == script.read_bytes()


def test_separate_profiles_and_gpu(tmp_path):
    import json
    from biopipelines.bundle import verify
    pins_file = tmp_path / "pins"
    pins_file.write_text("demo==2\n")
    wheel = tmp_path / "biopipelines-1.0-py3-none-any.whl"
    wheel.write_bytes(b"demo")
    dest = tmp_path / "profiles"

    def fake(cmd, **kwargs):
        if cmd[1] == "build":
            (dest / "base.sif").write_bytes(b"test")
        elif "--no-index" in cmd:
            runtime = dest / "framework/biopipelines/_runtime"
            runtime.mkdir(parents=True)
            (runtime / "config.local.yaml").touch()

    # Host paths with drive letters are valid on the test machine.
    with patch("biopipelines.environment_image.subprocess.run", side_effect=fake) as run:
        main([str(dest), "--build", "apptainer", "--requirements", str(pins_file),
              "--base", "python:3.12", "--wheel", str(wheel), "--gpu", "--archive",
              "--tool-env", f"Mock.alt={pins_file}"])
    profile = json.loads((dest / "framework/biopipelines/_runtime/.config.local.yaml").read_text())
    assert profile["installations"]["Mock"]["alt"]["bin_dir"] == "/bp/tools/Mock.alt/venv/bin"
    assert any("venv" in c.args[0] for c in run.call_args_list)
    assert "APPTAINERENV_CUDA_VISIBLE_DEVICES" in (dest / "run").read_text()
    result = verify(tmp_path / "profiles.tar", (tmp_path / "profiles.tar.sha256").read_text().split()[0])
    assert result["nvidia_passthrough"]
    assert result["tool_requirements"]["Mock.alt"] == hashlib.sha256(b"demo==2\n").hexdigest()


def test_profile_input_guards(tmp_path):
    source = tmp_path / "pins"
    source.write_text("demo==2\n")
    with pytest.raises(ValueError, match="Duplicate"):
        tool_specs([f"Mock.alt={source}"], ["mock.ALT=python"])
    with pytest.raises(ValueError, match="Expected"):
        tool_specs(["../out=any"], [])
    with pytest.raises(SystemExit):
        main(["unused", "--base", "demo", "--requirements", str(source), "--gpu"])


@pytest.mark.skipif(not shutil.which("uv"), reason="requires uv")
def test_freeze_offline_virtualenv(tmp_path, monkeypatch):
    monkeypatch.setenv("UV_OFFLINE", "1")
    venv = tmp_path / "venv"
    python = venv / ("Scripts/python.exe" if sys.platform == "win32" else "bin/python")
    subprocess.run(["uv", "venv", "--python", sys.executable, str(venv)], check=True)
    with zipfile.ZipFile(tmp_path / "demo-1.0-py3-none-any.whl", "w") as wheel:
        root = "demo-1.0.dist-info/"
        wheel.writestr(root + "METADATA", "Metadata-Version: 2.1\nName: demo\nVersion: 1.0\n")
        wheel.writestr(root + "WHEEL", "Wheel-Version: 1.0\nRoot-Is-Purelib: true\nTag: py3-none-any\n")
        wheel.writestr(root + "RECORD", "")
    subprocess.run(["uv", "pip", "install", "--python", str(python), "--no-index",
                    "--find-links", str(tmp_path), "demo==1.0"], check=True)
    dest = tmp_path / "image"
    main([str(dest), "--python", str(python), "--base", "python:3.12"])
    assert (dest / "requirements.txt").read_bytes() == b"demo==1.0\n"
