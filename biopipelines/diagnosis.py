"""Reconcile recorded IDs without submitting work or reading user payloads."""

import csv
import io
import json
import re
from collections import Counter

from . import id_patterns, job_status, remote


def _rows(fs, path):
    if not fs.is_file(path):
        return None
    reader = csv.DictReader(io.StringIO(fs.read_text(path).lstrip("\ufeff")), strict=True)
    if "id" not in (reader.fieldnames or []):
        raise ValueError(f"Missing id column in {path}")
    rows = list(reader)
    if any(not row["id"] or None in row or None in row.values() for row in rows):
        raise ValueError(f"Incomplete row in {path}")
    return rows


def _summary(values, limit):
    return {"count": len(values), "sample": sorted(values)[:limit]}


def _inspect(fs, root, limit):
    manifest = fs.join(root, ".expected_outputs.json")
    if not fs.is_file(manifest):
        return {"finding": "unknown", "reason": "no output declaration"}
    data = json.loads(fs.read_text(manifest))["output_structure"]
    missing = _rows(fs, fs.join(root, "tables", "missing.csv"))
    causes = {row["id"]: row for row in missing or []}
    streams = {}
    for name, stream in data.items():
        if not isinstance(stream, dict) or "ids" not in stream or "files" not in stream:
            continue
        path = (stream.get("map_table") or "").replace("\\", "/")
        leaf = path.split("/")[-1]
        if any(x in name + leaf for x in ("/", "\\", ":")) or name in (".", "..") or leaf in ("", ".", ".."):
            streams[name] = {"finding": "unknown", "reason": "no local map declared"}
            continue
        relative = path.split("/")[-2:]
        if len(relative) != 2 or relative[0] not in (name, "tables"):
            streams[name] = {"finding": "unknown", "reason": "external map"}
            continue
        rows = _rows(fs, fs.join(root, *relative))
        ids, complete = id_patterns.try_expand_ids(stream["ids"])
        if rows is None or not complete:
            streams[name] = {"finding": "unknown", "reason": "missing map or unresolved declaration"}
            continue
        counts = Counter(row["id"] for row in rows)
        expected, present = set(ids), set(counts)
        absent = expected - present
        explained = absent.intersection(causes)
        failures = {i for i in explained if causes[i].get("kind") == "failure"}
        unresolved = absent - explained
        duplicates = {i for i, n in counts.items() if n > 1}
        conflicts = expected & present & causes.keys()
        issues = unresolved or duplicates or conflicts or present - expected or len(ids) != len(expected)
        finding = "inconsistent" if issues else "partial" if absent else "accounted"
        streams[name] = dict(finding=finding, source="/".join(relative), declared=len(ids),
                             mapped=len(present), duplicate=_summary(duplicates, limit),
                             unexpected=_summary(present - expected, limit),
                             conflicting=_summary(conflicts, limit), unresolved=_summary(unresolved, limit),
                             failures=_summary(failures, limit), explained=len(explained),
                             causes=[{k: causes[i].get(k, "")[:300] for k in ("id", "kind", "removed_by", "cause")}
                                     for i in sorted(explained)[:limit]])
    if not streams:
        return dict(finding="unknown", streams={}, missing_report=missing is not None,
                    reason="No file streams with declared IDs. Check table rows or other outputs directly.")
    findings = {s["finding"] for s in streams.values()}
    overall = next(k for k in ("inconsistent", "partial", "unknown", "accounted") if k in findings)
    return dict(finding=overall, streams=streams, missing_report=missing is not None)


def _steps(job, fs):
    items = job_status.steps(job, fs)
    graph_file = fs.join(job, "RunTime", "pipeline_graph.json")
    if not fs.is_file(graph_file):
        return items
    graph = json.loads(fs.read_text(graph_file))
    prefix = graph["pipeline"]["output_folder"].replace(chr(92), "/").rstrip("/") + "/"
    folders = set()
    for entry in graph["steps"]:
        path = entry["output_folder"].replace(chr(92), "/")
        if entry.get("internal") or not path.startswith(prefix):
            continue
        parts = path[len(prefix):].split("/")[:-1]
        if parts and all(p not in ("", ".", "..") and ":" not in p for p in parts):
            folders.add(tuple(parts))
    for parts in sorted(folders):
        for item in job_status.steps(fs.join(job, *parts), fs):
            item["folder"] = "/".join((*parts, item["folder"]))
            items.append(item)
    return sorted(items, key=lambda item: int(item["index"]))


def _explain(job, fs, item):
    try:
        log = job_status.log(job, item["step"], tail=80, fs=fs)
    except (OSError, remote.RemoteError):
        log = None
    rules = [
        ("memory", r"out of memory|oom[_ -]kill|memoryerror", "Check the memory limit and measured peak."),
        ("scheduler", r"time limit|node_fail|preempt|slurmstepd|cancelled at", "Confirm the scheduler's final state."),
        ("environment", r"modulenotfounderror|importerror|command not found|cannot open shared object",
         "Check the recorded interpreter and installation profile."),
        ("storage", r"no space left|disk quota|read-only file system|permission denied",
         "Check quota and the writable output path."),
        ("code", r"traceback|typeerror|attributeerror|syntaxerror", "Inspect the final exception and the recorded parameters."),
    ]
    for category, pattern, action in rules:
        match = re.search(pattern, (log or {}).get("text", ""), re.I)
        if match:
            return {"hypothesis": category, "evidence": match.group(), "check": action}
    return {"hypothesis": None, "check": "Read the step log and confirm scheduler state."}


def diagnose(job, fs=None, step=None, limit=10):
    fs = fs or remote.LocalFS()
    if not 1 <= limit <= 100:
        raise ValueError("limit must be between 1 and 100")
    reports = []
    try:
        items = _steps(job, fs)
    except (ValueError, KeyError, AttributeError, TypeError, OSError, remote.RemoteError) as exc:
        return {"error": f"Could not enumerate run steps: {exc}", "steps": [], "matched": 0}
    for item in items:
        if step and step not in (item["step"], item["folder"]):
            continue
        try:
            report = _inspect(fs, fs.join(job, *item["folder"].split("/")), limit)
        except (KeyError, TypeError, ValueError, AttributeError, OSError, csv.Error, remote.RemoteError) as exc:
            report = {"finding": "unknown", "reason": str(exc)[:300]}
        report.update(step=item["folder"], marker=item["status"])
        if item.get("conflicting_markers"):
            report["conflicting_markers"] = item["conflicting_markers"]
            report["finding"] = "inconsistent"
        if item["status"] == "pending":
            report["next_action"] = "check_scheduler_before_retry"
        elif item["status"] == "completed" and report["finding"] == "unknown" and report.get("streams") == {}:
            report["next_action"] = "inspect_outputs_directly"
        elif item["status"] != "completed" or report["finding"] != "accounted":
            report["next_action"] = "inspect_logs_and_missing_before_retry"
        else:
            report["next_action"] = "verify_payloads_before_reuse"
        if item["status"] in ("failed", "warning"):
            report["diagnostic"] = _explain(job, fs, item)
        reports.append(report)
    candidates = [r["step"] for r in reports if r["marker"] == "completed" and r["finding"] == "accounted"]
    inspect = [r["step"] for r in reports if r["step"] not in candidates]
    next_read = None
    for r in reports:
        if r["marker"] in ("failed", "warning"):
            next_read = {"tool": "bp_logs", "step": r["step"].split("/")[-1]}
            break
    if not next_read and candidates:
        next_read = {"tool": "bp_visualize", "step": candidates[0]}
    if not next_read:
        for report in reversed(reports):
            if report["next_action"] == "inspect_outputs_directly":
                next_read = {"tool": "bp_visualize", "step": report["step"]}
                break
    return {"scope": "public step markers and exact ID maps only, payloads unchecked",
            "steps": reports, "matched": len(reports), "next": next_read,
            "recovery": {"verify_before_reuse": candidates, "inspect_before_retry": inspect,
                         "review_count": len(inspect), "automatic_retry": False}}
