"""Build a minimal Python environment image without copying a working tree."""

import argparse
import hashlib
import json
import os
import re
import shutil
import subprocess
import tarfile
from pathlib import Path


def checksum(path, root=None):
    name = path.relative_to(root).as_posix() if root else path.name
    if not name.isprintable() or "\\" in name:
        raise ValueError("Unexpected file name in image bundle")
    digest = hashlib.sha256()
    with path.open("rb") as stream:
        for block in iter(lambda: stream.read(1024 * 1024), b""):
            digest.update(block)
    return f"{digest.hexdigest()}  {name}\n"


def anonymous_member(info):
    info.uid = info.gid = 0
    info.uname = info.gname = ""
    return info


def tool_specs(files, interpreters):
    result = {}
    seen = set()
    for source, freeze in ((files, False), (interpreters, True)):
        for arg in source:
            label, sep, path = arg.partition("=")
            if not sep or not path or not re.fullmatch(r"[A-Za-z][A-Za-z0-9_]*\.[A-Za-z0-9_][A-Za-z0-9_-]*", label):
                raise ValueError("Expected Tool.profile=PATH")
            if label.casefold() in seen:
                raise ValueError(f"Duplicate tool profile {label}")
            seen.add(label.casefold())
            if freeze:
                raw = subprocess.run(["uv", "pip", "freeze", "--no-python-downloads", "--python", path],
                                     check=True, capture_output=True, text=True).stdout
            else:
                raw = Path(path).read_text(encoding="utf-8-sig")
            result[label] = pins(raw).encode()
    return result


def install_tools(dest, prefix, env, specs):
    runtime = dest / "framework/biopipelines/_runtime"
    if not (runtime / "config.local.yaml").is_file():
        raise ValueError("Tool profiles require a wheel with the bundled local configuration")
    profiles = {}
    for label, data in specs.items():
        tool, alias = label.split(".")
        directory = dest / "tools" / label
        directory.mkdir(parents=True)
        (directory / "requirements.txt").write_bytes(data)
        root = "/bp/tools/" + label
        venv = root + "/venv"
        subprocess.run(prefix + ["python", "-m", "venv", "--copies", venv], check=True, cwd=dest, env=env)
        # venv creates this redundant alias even with --copies on Linux.
        alias_path = directory / "venv/lib64"
        if alias_path.is_symlink() and os.readlink(alias_path) == "lib":
            alias_path.unlink()
        pip = prefix + [venv + "/bin/python", "-m", "pip"]
        subprocess.run(pip + ["install", "--only-binary=:all:", "--no-deps", "--no-cache-dir",
                              "--no-compile", "-r", root + "/requirements.txt"], check=True, cwd=dest, env=env)
        subprocess.run(pip + ["check"], check=True, cwd=dest, env=env)
        profiles.setdefault(tool, {})[alias] = {
            "revision": "sha256:" + hashlib.sha256(data).hexdigest(),
            "bin_dir": venv + "/bin", "commands": ["python"], "portable_venv": True,
        }
    with (runtime / ".config.local.yaml").open("x", encoding="utf8") as overlay:
        json.dump({"installations": profiles}, overlay, indent=2)


def apptainer_bundle(dest, base, pipeline=None, wheel=None, specs=None, gpu=False):
    """Keep site packages outside the immutable SIF on unprivileged clusters."""
    env = dict(os.environ, APPTAINER_BINDPATH="", APPTAINER_BIND="", BP_GPU="0")
    subprocess.run(["apptainer", "build", "base.sif", "docker://" + base],
                   check=True, cwd=dest, env=env)
    # A zip file of wheels cannot load native extensions. Keep an unpacked
    # installation and explicitly bind the directory even on non-standard mounts.
    (dest / "packages").mkdir()
    root = str(dest.resolve())
    prefix = ["apptainer", "exec", "--cleanenv", "--no-home", "--bind", root + ":/bp",
              "--pwd", "/bp", "base.sif"]
    subprocess.run(prefix + ["python", "-m", "pip", "install", "--no-cache-dir",
                              "--only-binary=:all:", "--no-deps", "--no-compile", "--target", "/bp/packages",
                              "-r", "/bp/requirements.txt"], check=True, cwd=dest, env=env)
    if wheel:
        copied = dest / wheel.name
        shutil.copyfile(wheel, copied)
        subprocess.run(prefix + ["python", "-m", "pip", "install", "--no-index", "--no-deps",
                                  "--no-compile", "--no-cache-dir", "--target", "/bp/framework",
                                  "/bp/" + wheel.name], check=True, cwd=dest, env=env)
    if specs:
        install_tools(dest, prefix, env, specs)
    if gpu:
        (dest / "gpu-check.py").write_bytes(b"""import ctypes as c
import json
import os
driver = c.CDLL("libcuda.so.1")
def check(code):
    if code:
        raise SystemExit(f"CUDA driver error {code}")
check(driver.cuInit(0))
count = c.c_int()
version = c.c_int()
check(driver.cuDeviceGetCount(c.byref(count)))
check(driver.cuDriverGetVersion(c.byref(version)))
if count.value < 1:
    raise SystemExit("No CUDA devices visible")
print(json.dumps(dict(devices=count.value, driver_api=version.value,
                      visible=os.getenv("CUDA_VISIBLE_DEVICES"))))
""")
    launcher = dest / "run"
    launcher.write_bytes(b"""#!/bin/sh
set -eu
root=$(CDPATH= cd -- "$(dirname -- "$0")" && pwd -P)
set -- --cleanenv --no-home --bind "$root:/bp:ro" "$root/base.sif" "$@"
if [ "${BP_GPU:-0}" = 1 ]; then
  test -f "$root/gpu-check.py" || { echo "Bundle built without --gpu" >&2; exit 1; }
  if [ -n "${SLURM_JOB_ID:-}" ] && [ -z "${CUDA_VISIBLE_DEVICES:-}" ]; then
    echo "Missing Slurm GPU allocation" >&2
    exit 1
  fi
  if [ "${CUDA_VISIBLE_DEVICES+x}" = x ]; then
    export APPTAINERENV_CUDA_VISIBLE_DEVICES="$CUDA_VISIBLE_DEVICES"
  fi
  set -- --nv "$@"
fi
exec apptainer exec \\
  --env PYTHONPATH=/bp/framework:/bp/packages --env PYTHONNOUSERSITE=1 \\
  --env PREPEND_PATH=/bp/framework/bin:/bp/packages/bin "$@"
""")
    launcher.chmod(0o700)
    subprocess.run([str(launcher.resolve()), "python", "-m", "pip", "check"], check=True, env=env)
    if pipeline:
        shutil.copyfile(pipeline, dest / "pipeline.py")
        (dest / "pipeline").write_bytes(b"""#!/bin/sh
set -eu
root=$(CDPATH= cd -- "$(dirname -- "$0")" && pwd -P)
exec "$root/run" python /bp/pipeline.py "$@"
""")
        (dest / "pipeline").chmod(0o700)
    files = []
    for f in dest.rglob("*"):
        if f.is_symlink():
            raise ValueError("Cannot package a symbolic link: " + str(f.relative_to(dest)))
        if f.is_file():
            files.append(f)
    files.sort()
    with (dest / "SHA256SUMS").open("w", encoding="utf8", newline="\n") as out:
        for f in files:
            out.write(checksum(f, dest))


def export_sqsh(dest, tag):
    """Podman storage on Alps can disappear when the allocation ends."""
    image = dest.resolve() / "environment.sqsh"
    subprocess.run(["enroot", "import", "-x", "mount", "-o", str(image),
                    "podman://" + tag], check=True)
    with image.open("rb") as stream:
        if stream.read(4) != b"hsqs":
            raise ValueError("Missing SquashFS header")
    (dest / "environment.sqsh.sha256").write_text(
        checksum(image), encoding="ascii", newline="\n")
    (dest / "environment.toml").write_text(
        f"image = {json.dumps(str(image), ensure_ascii=False)}\n", encoding="utf8")


def pins(text):
    """Only simple package pins. Never forward index URLs, local paths or comments."""
    packages = {}
    for n, line in enumerate(text.splitlines(), 1):
        line = line.partition("#")[0].strip()
        if not line:
            continue
        if not re.fullmatch(r"[a-zA-Z0-9][a-zA-Z0-9_.-]*==[0-9a-zA-Z][0-9a-zA-Z_.+!-]*", line):
            raise ValueError(f"Expected name==version on line {n}. Review direct or editable installs.")
        key = re.sub(r"[-_.]+", "-", line.split("==")[0]).lower()
        if key in packages:
            raise ValueError(f"Duplicate package on line {n}")
        packages[key] = line
    if not packages:
        raise ValueError("No package pins found")
    return "".join(packages[k] + "\n" for k in sorted(packages))


def main(args):
    parser = argparse.ArgumentParser(prog="bp-config image")
    parser.add_argument("directory", type=Path, help="New, private build directory")
    source = parser.add_mutually_exclusive_group(required=True)
    source.add_argument("--requirements", type=Path, help="Complete set of name==version pins")
    source.add_argument("--python", help="Use uv pip freeze on this Python executable")
    parser.add_argument("--base", required=True, help="Trusted Python image with pip, preferably pinned by digest")
    parser.add_argument("--build", choices=("podman", "docker", "apptainer"), help="Build locally without pushing")
    parser.add_argument("--tag")
    parser.add_argument("--sqsh", action="store_true", help="Export Podman image with Enroot and write EDF")
    parser.add_argument("--archive", action="store_true", help="Also make a portable Apptainer tar with checksum")
    parser.add_argument("--pipeline", type=Path, help="Include one reviewed Python entry point in the bundle")
    parser.add_argument("--wheel", type=Path, help="Install an explicit BioPipelines wheel offline in the bundle")
    parser.add_argument("--tool-env", action="append", default=[], metavar="Tool.profile=PINS")
    parser.add_argument("--tool-python", action="append", default=[], metavar="Tool.profile=PYTHON")
    parser.add_argument("--gpu", action="store_true", help="Allow opt-in NVIDIA passthrough with BP_GPU=1")
    opts = parser.parse_args(args)
    if (opts.tool_env or opts.tool_python) and not opts.wheel:
        parser.error("Portable tool environments require --wheel")
    if opts.gpu and opts.build != "apptainer":
        parser.error("--gpu requires --build apptainer")
    if (opts.pipeline or opts.wheel) and opts.build != "apptainer":
        parser.error("--pipeline and --wheel require --build apptainer")
    if opts.pipeline and (not opts.pipeline.is_file() or opts.pipeline.suffix != ".py"):
        parser.error("Expected a Python script")
    if opts.wheel and (not opts.wheel.is_file() or
                       not re.fullmatch(r"biopipelines-[\w.+-]+\.whl", opts.wheel.name)):
        parser.error("Expected a BioPipelines wheel")
    if (opts.build in ("docker", "podman")) != bool(opts.tag):
        parser.error("--tag is required only for Docker and Podman")
    resolved = opts.directory.resolve()
    if opts.build == "apptainer" and any(c in str(resolved.relative_to(resolved.anchor)) for c in ":,"):
        parser.error("Use a path without colons or commas for Apptainer binds")
    if opts.sqsh and opts.build != "podman":
        parser.error("--sqsh requires --build podman and --tag")
    ref = r"[a-zA-Z0-9][a-zA-Z0-9./:_-]*"
    if not re.fullmatch(ref + r"(?:@sha256:[0-9a-f]{64})?", opts.base):
        parser.error("Invalid base image reference")
    if opts.tag and not re.fullmatch(ref, opts.tag):
        parser.error("Invalid local image tag")
    if "@sha256:" not in opts.base:
        print("Warning: a mutable base image may change between builds.")
    dest = opts.directory
    archive = dest.with_name(dest.name + ".tar") if opts.archive and dest.name else None
    if opts.archive and (opts.build != "apptainer" or not archive or archive.exists()
                         or archive.with_suffix(".tar.sha256").exists()):
        parser.error("--archive requires --build apptainer and a new archive path")
    try:
        specs = tool_specs(opts.tool_env, opts.tool_python)
        if opts.requirements:
            raw = opts.requirements.read_text(encoding="utf-8-sig")
        else:
            exclude = ["--exclude", "biopipelines"] if opts.wheel else []
            raw = subprocess.run(["uv", "pip", "freeze", "--no-python-downloads", "--python", opts.python, *exclude],
                                 check=True, capture_output=True, text=True).stdout
        requirements = pins(raw).encode("utf-8")
        if opts.wheel and re.search(rb"(?im)^biopipelines==", requirements):
            parser.error("Remove the BioPipelines pin when supplying --wheel")
        digest = hashlib.sha256(requirements).hexdigest()
        recipe = (
            f"FROM {opts.base}\n"
            f'LABEL org.biopipelines.requirements.sha256="{digest}"\n'
            "COPY requirements.txt /opt/bp/requirements.txt\n"
            "RUN python -m pip install --no-cache-dir --only-binary=:all: --no-deps "
            "-r /opt/bp/requirements.txt && python -m pip check\n"
        )
        dest.mkdir(mode=0o700)
        (dest / ".dockerignore").write_bytes(b"*\n!requirements.txt\n!Dockerfile\n")
        (dest / "requirements.txt").write_bytes(requirements)
        (dest / "Dockerfile").write_bytes(recipe.encode("ascii"))
        print(f"Prepared {dest} with requirements sha256:{digest}")
        if opts.build == "apptainer":
            apptainer_bundle(dest, opts.base, opts.pipeline, opts.wheel, specs, opts.gpu)
            if archive:
                with archive.open("xb") as handle:
                    archive.chmod(0o600)
                    with tarfile.open(fileobj=handle, mode="w") as bundle:
                        bundle.add(dest, arcname="environment", filter=anonymous_member)
                with archive.with_suffix(".tar.sha256").open("x", encoding="utf8", newline="\n") as out:
                    out.write(checksum(archive))
        elif opts.build:
            subprocess.run([opts.build, "build", "--tag", opts.tag, "."], cwd=dest, check=True)
            if opts.sqsh:
                export_sqsh(dest, opts.tag)
    except subprocess.CalledProcessError as exc:
        parser.error(f"{exc.cmd[0]} failed with status {exc.returncode}")
    except (ValueError, OSError) as exc:
        parser.error(str(exc))


if __name__ == "__main__":
    import sys
    main(sys.argv[1:])
