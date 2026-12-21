"""Read-only checks on the host running this process. No activation or submission."""
import argparse
from importlib import metadata
import json
import os
from pathlib import Path
import re
import shutil

import yaml
from packaging.requirements import Requirement

from . import installations, __version__
from .cli import _resolve_folders
from .config_manager import ConfigManager, runtime_root


def _site(variant):
    # Keep the active configuration of long-running MCP sessions intact.
    if not re.fullmatch(r"[\w.-]+", variant):
        raise ValueError("Invalid variant")
    site = object.__new__(ConfigManager)
    site._config = site._load_config(variant)
    return site


def _dependencies():
    for entry in metadata.requires("biopipelines") or []:
        req = Requirement(entry)
        if req.marker and not req.marker.evaluate({"extra": ""}):
            continue
        try:
            installed = metadata.version(req.name)
        except metadata.PackageNotFoundError:
            installed = None
        if not installed or not req.specifier.contains(installed, prereleases=True):
            yield str(req)


def inspect_host(variant=None, tool=None, installation=None, job=None):
    checks = []

    def check(name, ok, action, severity="error"):
        checks.append(dict(name=name, status="ok" if ok else severity,
                           **({} if ok else {"action": action})))

    def profile_checks(name, spec):
        folder = spec.get("bin_dir")
        for label, directory in (spec.get("folders") or {}).items():
            check(f"{name} folder {label}", Path(directory).is_dir(), "Check the profile folder.")
        if folder:
            check(f"{name} bin_dir", Path(folder).is_dir(), "Check the profile bin_dir.")
        for cmd in spec.get("commands", []):
            found = shutil.which(cmd, path=folder) if folder else shutil.which(cmd)
            check(f"{name} command {cmd}", bool(found), "Check the executable on this host.",
                  "error" if folder else "warning")
        for i, filename in enumerate(spec.get("files", []), 1):
            p = Path(filename)
            check(f"{name} file {i}", p.is_file() and p.stat().st_size > 0,
                  "Check the required file in the installation profile.")
        if spec.get("environments") and manager != "pip":
            check(f"{name} environment", False, "Verify dependencies in the intended environment.", "warning")

    record = {}
    try:
        if job:
            record = json.loads((Path(job) / "manifest.json").read_text(encoding="utf8"))
            if not isinstance(record, dict) or not isinstance(record.get("tools"), list):
                raise ValueError("Missing tool list")
        variant = variant or os.environ.get("BIOPIPELINES_CONFIG_VARIANT") or record.get("variant") or "local"
        site = _site(variant)
        scheduler, manager = site.get_scheduler(), site.get_env_manager()
        folders = _resolve_folders(site)
        check("configuration", True, "")
        output = folders.get("biopipelines_output")
        if output:
            parent = Path(output).resolve()
            while not parent.exists() and parent != parent.parent:
                parent = parent.parent
            check("output directory", parent.is_dir() and os.access(parent, os.W_OK | os.X_OK),
                  "Choose a writable folders.base.biopipelines_output.")
        if job:
            for key, actual in (("variant", variant), ("scheduler", scheduler), ("env_manager", manager)):
                if record.get(key):
                    check(f"saved {key}", record[key] == actual, "Check the saved run against this site.")
        check("bash", bool(shutil.which("bash")), "Install Bash or use a supported shell host.")
        for script in ("run", "submit"):
            check(script, (Path(runtime_root()) / script).is_file(), "Reinstall the complete wheel.")
        scripts = Path(folders.get("pipe_scripts", ""))
        check("runtime helpers", (scripts / "pipe_check_completion.py").is_file() and
              (Path(runtime_root()) / "pipe_scripts/launcher.sh").is_file(),
              "Check folders.infrastructure.pipe_scripts.")
        try:
            missing = list(_dependencies())
            check("Python packages", not missing, "Install compatible versions of " + ", ".join(missing))
        except metadata.PackageNotFoundError:
            check("Python metadata", False, "Install the package to check dependency versions.", "warning")
        command = {"slurm": "sbatch", "pbs": "qsub", "lsf": "bsub"}.get(scheduler)
        if command:
            check(command, bool(shutil.which(command)), "Check scheduler access on the submission host.",
                  "warning" if site.get_scheduler_init() or site.get_scheduler_modules() else "error")
        elif scheduler not in ("none", "colab"):
            check("scheduler", False, "Check the scheduler name.")
        if manager not in ("pip", "venv"):
            check(manager, bool(shutil.which(manager)), "Check the environment manager after site initialization.", "warning")
        if manager == "venv":
            check("venv", (Path(site.get_venv_root()) / "biopipelines/bin/activate").is_file(),
                  "Check the configured virtual environment root.")
        if installation and not tool:
            raise ValueError("Specify a tool")
        selected = set()
        for item in record.get("tools", []):
            name = item["tool"]
            if tool and name != tool:
                continue
            selected.add(name)
            profile = item.get("installation") or {}
            profile_checks(name, profile or {"environments": item.get("environments")})
            if profile.get("name"):
                current = installations.profiles(site, name).get(profile["name"]) or {}
                check(f"{name} revision", bool(current) and current.get("revision") == profile.get("revision"),
                      "Review the saved profile and revision against this site.")
        if tool:
            if job:
                check("selected step", tool in selected, "Use a tool present in the saved job.")
            selected.add(tool)
            if installation:
                env = site.get_environment(tool) or "biopipelines"
                spec = installations.select(site, tool, installation, env if isinstance(env, list) else [env])
                profile_checks(tool, installations.resolve(spec, folders)[1])
            elif not job:
                check("tool mapping", bool(site.get_environment(tool) or installations.profiles(site, tool)),
                      "Check the tool name and environment mapping.", "warning")
        if "BioEmu" in selected:
            caches = [Path.home() / ".cache/colabfold/params"]
            if folders.get("AlphaFoldParams"):
                caches.append(Path(folders["AlphaFoldParams"]) / "params")
            check("parameter cache", any((p / "download_finished.txt").is_file() and
                  (p / "params_model_3.npz").is_file() and (p / "params_model_3.npz").stat().st_size
                  for p in caches), "Check cache visibility before allocating resources.", "warning")
    except (ValueError, KeyError, TypeError, OSError, RuntimeError, AttributeError, yaml.YAMLError) as exc:
        check("configuration or input", False, f"Check variant, job and profile names ({type(exc).__name__}).")
    state = next((s for s in ("error", "warning") if any(c["status"] == s for c in checks)), "ok")
    return dict(version=__version__, variant=variant, status=state, checks=checks,
                scope="Current host and Python only. No activation, GPU checks or scheduler calls.")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for key in ("variant", "tool", "installation", "job"):
        parser.add_argument("--" + key)
    parser.add_argument("--json", action="store_true")
    args = vars(parser.parse_args())
    structured = args.pop("json")
    result = inspect_host(**args)
    if structured:
        print(json.dumps(result))
    else:
        print(f"BioPipelines {__version__} · {result['variant']} · {result['status']}")
        print(result["scope"])
        for item in result["checks"]:
            print(f"[{item['status']}] {item['name']}", item.get("action", ""))
    return int(result["status"] == "error")
