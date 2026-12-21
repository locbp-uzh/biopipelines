"""Read and restore a portable environment. Never import or execute its contents."""

import argparse
import hashlib
import json
import ntpath
import os
import re
import tarfile
import tempfile
from pathlib import Path, PureWindowsPath


def _name(name):
    parts = name.split("/")
    if (not name.isprintable() or "\\" in name or ":" in name or
            any(p in ("", ".", "..") or p.endswith((" ", ".")) or
                (ntpath.isreserved(p) if hasattr(ntpath, "isreserved")
                 else PureWindowsPath(p).is_reserved()) for p in parts)):
        raise ValueError("Unsafe bundle path")
    return name


def _inspect(handle, root):
    hashes = {}
    listed = {}
    seen = set()
    with tarfile.open(fileobj=handle, mode="r:") as tar:
        for item in tar:
            if item.name == "environment" and item.isdir():
                continue
            if not item.name.startswith("environment/") or item.issparse():
                raise ValueError("Unexpected archive member")
            name = _name(item.name[len("environment/"):])
            if name.casefold() in seen:
                raise ValueError("Duplicate bundle entry")
            seen.add(name.casefold())
            if item.isdir():
                continue
            if not item.isfile():
                raise ValueError("Only regular files and directories are supported")
            source = tar.extractfile(item)
            if name == "SHA256SUMS":
                if item.size > 64 * 1024 * 1024:
                    raise ValueError("Checksum list too large")
                data = source.read()
                for line in data.decode("utf8").splitlines():
                    sha, sep, key = line.partition("  ")
                    if not sep or not re.fullmatch("[a-f0-9]{64}", sha) or key in listed:
                        raise ValueError("Malformed checksum list")
                    listed[_name(key)] = sha
                source.seek(0)
            digest = hashlib.sha256()
            output = None
            if root:
                path = root / name
                path.parent.mkdir(parents=True, exist_ok=True)
                output = path.open("xb")
            try:
                for block in iter(lambda: source.read(1024 * 1024), b""):
                    digest.update(block)
                    if output:
                        output.write(block)
            finally:
                if output:
                    output.close()
            if root:
                path.chmod(0o700 if item.mode & 0o111 else 0o600)
            if name != "SHA256SUMS":
                hashes[name] = digest.hexdigest()
    if not {"requirements.txt", "base.sif", "run"} <= hashes.keys() or hashes != listed:
        raise ValueError("Missing, changed or unlisted bundle files")
    if ("pipeline" in hashes) != ("pipeline.py" in hashes):
        raise ValueError("Incomplete pipeline entry point")
    return {"files": len(hashes), "pipeline_sha256": hashes.get("pipeline.py"),
            "nvidia_passthrough": "gpu-check.py" in hashes,
            "tool_requirements": {k.split("/")[1]: v for k, v in hashes.items()
                                  if re.fullmatch(r"tools/[^/]+/requirements.txt", k)},
            "requirements_sha256": hashes["requirements.txt"], "sif_sha256": hashes["base.sif"],
            "wheel_sha256": next((v for k, v in hashes.items() if k.startswith("biopipelines-")
                                  and k.endswith(".whl")), None)}


def verify(archive, sha256, destination=None):
    expected = sha256.removeprefix("sha256:")
    if not re.fullmatch("[a-f0-9]{64}", expected):
        raise ValueError("Provide a trusted SHA-256 digest")
    path = Path(archive)
    if path.is_dir():
        path = path / (expected + ".tar")
    if not path.is_file() or path.suffix != ".tar":
        raise ValueError("Expected a local .tar bundle or a directory containing <sha256>.tar")
    dest = Path(destination) if destination else None
    if dest and (dest.exists() or dest.is_symlink()):
        raise ValueError("Destination already exists")
    with path.open("rb") as handle:
        initial = os.fstat(handle.fileno())
        digest = hashlib.sha256()
        for block in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(block)
        if digest.hexdigest() != expected:
            raise ValueError("Archive SHA-256 mismatch")
        handle.seek(0)

        def read_verified(root):
            report = _inspect(handle, root)
            current = os.fstat(handle.fileno())
            if initial.st_size != current.st_size or initial.st_mtime_ns != current.st_mtime_ns:
                raise ValueError("Archive changed during verification")
            return report

        if dest:
            with tempfile.TemporaryDirectory(dir=dest.parent) as tmp:
                stage = Path(tmp) / "environment"
                stage.mkdir(mode=0o700)
                report = read_verified(stage)
                stage.rename(dest)
        else:
            report = read_verified(None)
    return dict(report, sha256=expected, verified=True)


def main(args):
    parser = argparse.ArgumentParser(prog="bp-config bundle")
    parser.add_argument("archive", help="Local tar or directory indexed by SHA-256")
    parser.add_argument("--sha256", required=True, help="Digest obtained from a trusted sender")
    parser.add_argument("--restore", type=Path, help="Extract to a new private directory after verification")
    opts = parser.parse_args(args)
    try:
        print(json.dumps(verify(opts.archive, opts.sha256, opts.restore), indent=2))
    except (OSError, ValueError, tarfile.TarError) as exc:
        parser.error(str(exc))


if __name__ == "__main__":
    import sys
    main(sys.argv[1:])
