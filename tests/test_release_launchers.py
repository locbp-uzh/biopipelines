"""Exercise the installed Bash entry points without touching a real scheduler."""
import os
from pathlib import Path
import shutil
import subprocess
import sys

import pytest

from biopipelines.cli import _cmd_init


@pytest.fixture
def launch(tmp_path):
    if not shutil.which("bash"):
        pytest.skip("Requires Bash")
    repo = Path(__file__).resolve().parents[1]
    for name in ("run", "submit", "pipe_scripts/launcher.sh"):
        target = tmp_path / name
        target.parent.mkdir(exist_ok=True)
        target.write_bytes((repo / name).read_bytes().replace(b"\r\n", b"\n"))
    site = tmp_path / "a site"
    _cmd_init([str(site), "--variant", "cluster"])
    stub = tmp_path / "sbatch"
    stub.write_bytes(b'#!/bin/bash\nprintf "%s\\n" "$*" >> calls\nprintf "12345\\n"\n')
    stub.chmod(0o755)
    env = dict(os.environ, BIOPIPELINES_CONFIG_DIR=site.as_posix(),
               BIOPIPELINES_CONFIG_VARIANT="cluster",
               PATH=os.pathsep.join([str(tmp_path), str(Path(sys.executable).parent), os.environ["PATH"]]))

    def invoke(script, command="submit"):
        (tmp_path / "test.py").write_text(script, encoding="utf8")
        return subprocess.run(["bash", command, "test.py"], env=env, cwd=tmp_path,
                              capture_output=True, text=True, errors="replace", timeout=45)
    return invoke


SCRIPT = """
from pathlib import Path
p = Path("with spaces/RunTime").resolve()
p.mkdir(parents=True, exist_ok=True)
print("Pipeline saved to: " + (p / "pipeline.sh").as_posix())
"""


def test_generation_error_never_submits(launch, tmp_path):
    r = launch(SCRIPT + '(p/"slurm.sh").touch()\nraise SystemExit(27)')
    assert r.returncode != 0
    assert "exit code 27" in r.stdout
    assert not (tmp_path / "calls").exists()


def test_missing_script_fails(launch, tmp_path):
    r = launch(SCRIPT)
    assert r.returncode != 0 and "No slurm script" in r.stderr
    assert not (tmp_path / "calls").exists()


@pytest.mark.parametrize("scripts", [["slurm.sh"], ["slurm_batch1.sh", "slurm_batch2.sh"]])
def test_spaces(launch, tmp_path, scripts):
    r = launch(SCRIPT + f"for name in {scripts!r}: (p/name).touch()")
    assert r.returncode == 0, (r.stdout, r.stderr)
    calls = (tmp_path / "calls").read_text().splitlines()
    assert len(calls) == len(scripts)
    assert all(name in call and "with spaces" in call for name, call in zip(scripts, calls))


def test_run_uses_venv_overlay(launch, tmp_path):
    root = tmp_path / "venvs"
    script = root / "biopipelines/bin/activate"
    script.parent.mkdir(parents=True)
    script.write_bytes(b'export ACTIVE_TEST=yes\n')
    (tmp_path / "a site/.config.cluster.yaml").write_text(
        f"machine:\n  env_manager:\n    name: venv\n    venv_root: {root.as_posix()}\n")
    r = launch('import os; assert os.environ["ACTIVE_TEST"] == "yes"', "run")
    assert r.returncode == 0, (r.stdout, r.stderr)


def test_portable_mock_without_framework():
    source = Path(__file__).resolve().parents[1] / "pipe_scripts/pipe_mock.py"
    subprocess.run([sys.executable, "-IS", "-c",
                    "import runpy, sys; f=runpy.run_path(sys.argv[1])['_resolve_parent_ids']; "
                    "assert f({'parent_ids':['a','b_<0..1>']})[0]==['a','b_0','b_1']", str(source)], check=True)
