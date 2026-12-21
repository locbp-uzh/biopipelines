"""Offline review data and portable human/agent decisions."""
import csv
import base64
import hashlib
import json
import re
from pathlib import Path

SCHEMA = "biopipelines.review/1"


class ReviewSet:
    """A JSON review. The original Selection tool remains independent."""

    def __init__(self, data):
        if not isinstance(data, dict) or data.get("schema") != SCHEMA:
            raise ValueError("Expected a BioPipelines ReviewSet")
        if not isinstance(data.get("items"), list) or not data["items"]:
            raise ValueError("A review needs at least one item")
        if not isinstance(data.get("author"), str) or not data["author"].strip():
            raise ValueError("Missing review author")
        seen = set()
        for item in data["items"]:
            if not isinstance(item, dict) or not all(isinstance(item.get(k), str) and item[k]
                                                    for k in ("job", "step", "id", "version")):
                raise ValueError("Review items require job, step, id and version")
            if not re.fullmatch("[a-f0-9]{64}", item["version"]):
                raise ValueError("Invalid review version")
            key = tuple(item[k] for k in ("job", "step", "id"))
            if key in seen:
                raise ValueError("Duplicate review item")
            seen.add(key)
        self.data = data

    @classmethod
    def load(cls, filename):
        return cls(json.loads(Path(filename).read_text(encoding="utf-8-sig")))

    def save(self, filename):
        with Path(filename).open("x", encoding="utf8") as handle:
            json.dump(self.data, handle, indent=2, ensure_ascii=False)

    def ids_for(self, job, step, version=None):
        items = [i for i in self.data["items"] if i["job"] == job and i["step"] == step]
        if not items:
            raise ValueError("Review contains no matching job and step")
        if version and any(i["version"] != version for i in items):
            raise ValueError("Review is stale. Results or provenance changed")
        return [i["id"] for i in items]


def source(folder, root, output, info=None):
    """Hash run identity and the step's tabular records independently of view filters."""
    folder, root = Path(folder).resolve(), Path(root).resolve()
    record = root / "manifest.json"
    run = json.loads(record.read_text(encoding="utf8")) if record.is_file() else {}
    digest = hashlib.sha256(json.dumps(run, sort_keys=True).encode())
    from .visualize import _tables_of, _meta
    seen = set()

    def hash_file(file, label):
        if file.is_file() and file.resolve() not in seen:
            seen.add(file.resolve())
            digest.update(label.encode())
            with file.open("rb") as handle:
                for block in iter(lambda: handle.read(1 << 20), b""):
                    digest.update(block)

    for file in sorted([*folder.glob("*.csv"), *folder.glob("*/*.csv"),
                        root / "ToolOutputs" / (folder.name + ".json"),
                        root / "ToolOutputs" / ".internal" / (folder.name + ".json")]):
        if "_extras" not in file.parts:
            hash_file(file, file.parent.name + "/" + file.name)

    for name, table in sorted(_tables_of(output).items()):
        path = getattr(_meta(table), "path", None)
        if path:
            hash_file(Path(path), "table/" + name)
    for name, stream in sorted(output.streams.items()):
        path = getattr(stream, "map_table", None)
        if path:
            hash_file(Path(path), "map/" + name)

    if info is None:
        from .visualize import locate_tool_outputs_json
        _, metadata = locate_tool_outputs_json(str(folder))
        info = json.loads(Path(metadata).read_text(encoding="utf8"))
    order = info.get("execution_order")
    tool = next((t for t in run.get("tools", []) if order is not None
                 and str(t.get("order")) == str(order) and t.get("tool") == info.get("tool_name")), {})
    params = (tool.get("parameters") or {}).get("passed", {})
    params = {k: v for k, v in params.items() if isinstance(v, (int, float, bool, str))
              and not re.search(r"secret|token|key|password|credential", k, re.I)
              and not re.search(r"[/\\]", str(v)) and len(str(v)) <= 160}
    return dict(job=root.name, step=folder.relative_to(root).as_posix(), version=digest.hexdigest(),
                tool=tool.get("tool"), release=tool.get("tool_version"),
                installation=(tool.get("installation") or {}).get("name"),
                parameters=params)


def check_ids(ids, records):
    if set(ids).difference(r["id"] for r in records):
        raise ValueError("Review contains IDs absent from the displayed streams and tables")


def rows(output, folder, previews, interactive=False, *, ids_only=False):
    from .visualize import _tables_of, _meta
    from .renderers.structures import _iter_id_file, _resolve_path
    from .datastream import DataStream
    selection = (getattr(output, "rendering_parameters", None) or {}).get("_selection", {})
    cap = selection.get("max_items") or 0
    order = selection.get("ids") or []
    rank = {v: i for i, v in enumerate(order)}
    records = {}
    def row(key):
        return records.setdefault(str(key), dict(id=str(key), values={}, assets=[]))

    for name, info in _tables_of(output).items():
        path = getattr(_meta(info), "path", None)
        if not path or not Path(path).is_file():
            continue
        with open(path, newline="", encoding="utf-8-sig") as file:
            table = csv.DictReader(file)
            if "id" not in (table.fieldnames or []):
                continue
            if ids_only:
                for item in table:
                    if item.get("id"):
                        row(item["id"])
                continue
            matches = [r for r in table if r.get("id") and
                       ((not rank and not selection.get("explicit")) or r["id"] in rank)]
            if rank:
                matches.sort(key=lambda r: rank[r["id"]])
            for item in matches[:cap or None]:
                values = row(item["id"])["values"]
                for key, value in item.items():
                    if key and key != "id":
                        field = f"{name}.{key}"
                        if field in values and values[field] != value:
                            values[field] = "[multiple values]"
                        else:
                            values[field] = value
    for name, stream in output.streams.items():
        if not isinstance(stream, DataStream):
            continue
        for key in stream.ids_expanded:
            row(key)
        if ids_only:
            continue
        try:
            frame = stream._get_map_data()
        except (ValueError, OSError):
            frame = None
        if frame is not None and "id" in frame:
            for col in ("sequence", "seq", "content"):
                if col in frame:
                    for key, value in zip(frame["id"], frame[col]):
                        if str(key) in records:
                            row(key)["values"][f"{name}.{col}"] = str(value)
        if stream.is_shared_file and stream.files and str(stream.files).lower().endswith((".fa", ".fasta", ".faa")):
            from .renderers.fasta import _parse_fasta
            if Path(stream.files).is_file():
                for key, sequence in _parse_fasta(Path(stream.files).read_text(encoding="utf8")):
                    if key in records:
                        row(key)["values"][f"{name}.sequence"] = sequence
        if not stream.files:
            continue
        if stream.is_shared_file:
            path = Path(stream.files).resolve()
            if (path.suffix.lower() in (".png", ".jpg", ".jpeg", ".gif", ".webp")
                    and path.is_file() and path.is_relative_to(Path(folder).resolve())
                    and not selection.get("explicit") and not order):
                previews.append(path.relative_to(Path(folder).resolve()).as_posix())
            continue
        embedded = set(list(records)[:20])
        for key, filename in _iter_id_file(stream):
            if str(key) not in records or not filename:
                continue
            resolved = _resolve_path(str(filename)) or _resolve_path(str(Path(folder) / filename))
            if not resolved:
                continue
            path = Path(resolved)
            ext = path.suffix.lower()[1:]
            if ext in ("png", "jpg", "jpeg", "webp", "gif"):
                if path.resolve().is_relative_to(Path(folder).resolve()):
                    previews.append(path.resolve().relative_to(Path(folder).resolve()).as_posix())
                    asset = dict(name=path.name, format=ext, stream=name, image=True)
                    if not interactive or str(key) in embedded:
                        asset["text"] = base64.b64encode(path.read_bytes()).decode("ascii")
                    row(key)["assets"].append(asset)
            elif ext in ("pdb", "cif", "pqr", "fasta", "fa", "faa"):
                asset = dict(name=path.name, format=ext, stream=name)
                if not interactive or str(key) in embedded:
                    asset["text"] = path.read_text(encoding="utf8", errors="replace")
                row(key)["assets"].append(asset)
    return list(records.values())


def render(groups, mode, filters, review=None):
    from importlib.resources import files
    page = files("biopipelines.renderers").joinpath("review.html").read_text(encoding="utf8")
    payload = dict(groups=groups, mode=mode, filters=filters, schema=SCHEMA, review=review)
    return page.replace("__REVIEW_DATA__", json.dumps(payload, ensure_ascii=True).replace("<", "\\u003c"))
