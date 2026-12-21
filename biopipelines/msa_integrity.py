"""Atomic publication and validation of alignment files."""

import csv
import hashlib
import json
import os
import tempfile
from contextlib import contextmanager
from pathlib import Path


def digest(path):
    sha = hashlib.sha256()
    with open(path, "rb") as f:
        for block in iter(lambda: f.read(1024 * 1024), b""):
            sha.update(block)
    return sha.hexdigest()


def fingerprint(path):
    path = Path(path)
    meta = path.with_suffix(".a3m_meta")
    return [digest(path), digest(meta) if path.suffix == ".csv" and meta.is_file() else None]


def read_record(path):
    try:
        value = json.loads(Path(path).read_text(encoding="utf8"))
        return value if isinstance(value, dict) else {}
    except (OSError, ValueError):
        return {}


@contextmanager
def staged(path, *, alignment=False):
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(dir=path.parent) as directory:
        tmp = Path(directory) / path.name
        yield str(tmp)
        if alignment and path.suffix == ".csv":
            side = tmp.with_suffix(".a3m_meta")
            if side.is_file():
                os.replace(side, path.with_suffix(".a3m_meta"))
            elif path.name.endswith(".csv") and path.with_suffix(".a3m_meta").is_file():
                path.with_suffix(".a3m_meta").unlink()
        os.replace(tmp, path)


def record(path, data):
    with staged(path) as tmp:
        Path(tmp).write_text(json.dumps(data), encoding="utf8")


def _sequences(handle, fmt):
    if fmt == "csv":
        reader = csv.DictReader(handle, strict=True)
        if "sequence" not in (reader.fieldnames or []):
            raise ValueError("Missing sequence column")
        for row in reader:
            if None in row or None in row.values():
                raise ValueError("Incomplete CSV row")
            yield row["sequence"]
        return
    current = None
    for line in handle:
        line = line.strip()
        if not line or line.startswith("#"):
            continue
        if line.startswith(">"):
            if current is not None:
                yield "".join(current)
            current = []
        elif current is None:
            raise ValueError("Missing A3M header")
        else:
            current.append(line)
    if current is not None:
        yield "".join(current)


def validate(path, expected=None):
    query = None
    with open(path, encoding="utf-8-sig", newline="") as handle:
        def checked():
            for line in handle:
                if "\x00" in line:
                    raise ValueError("NUL byte in alignment")
                yield line
        for seq in _sequences(checked(), Path(path).suffix[1:]):
            if not seq or any(c.isspace() for c in seq):
                raise ValueError("Empty or malformed sequence")
            width = sum(not c.islower() and c != "." for c in seq)
            if query is None:
                query = seq
                size = width
                if expected and query != expected:
                    raise ValueError("Query differs from input")
            if not width or width != size:
                raise ValueError("Inconsistent aligned width")
    if not query:
        raise ValueError("Empty alignment")
    return query
