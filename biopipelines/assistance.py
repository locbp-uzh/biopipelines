"""Read-only run summaries shared by MCP and the local CLI."""
import argparse
import csv
import hashlib
import io
import json
import math
import re
from collections import Counter
from statistics import median

from . import diagnosis, job_status, lineage, manifest, project_docs, remote


def _json(fs, path):
    return json.loads(fs.read_text(path)) if fs.is_file(path) else {}


def _key(value):
    return hashlib.sha256(json.dumps(value, sort_keys=True, default=str).encode()).hexdigest()


def _job(job):
    return str(job).replace("\\", "/").rstrip("/").rsplit("/", 1)[-1]


def _record(job, fs):
    if not fs.is_dir(job):
        raise ValueError(f"No run directory at {job}")
    return manifest.read(job, fs=fs) or {}


def _usage(job, fs):
    measurements = _json(fs, fs.join(job, "RunTime", "usage.json"))
    if "elapsed_seconds" not in measurements:
        local = _json(fs, fs.join(job, "RunTime", "local_elapsed.json"))
        measurements["elapsed_seconds"] = local.get("elapsed_seconds")
    result = {}
    for field in ("elapsed_seconds", "gpu_hours", "peak_memory_mb", "disk_bytes"):
        v = measurements.get(field)
        result[field] = v if type(v) in (int, float) and math.isfinite(v) and v >= 0 else None
    return result


def suggest(steps):
    """Return a concrete next read without automatically executing any action."""
    for status in ("failed", "warning", "completed", "pending"):
        for item in (reversed(steps) if status == "completed" else steps):
            if item["status"] != status:
                continue
            step = item["folder"]
            if status in ("failed", "warning") or item.get("conflicting_markers"):
                return {"tool": "bp_diagnose", "step": step, "reason": "inspect recorded failures and missing IDs"}
            if status == "completed":
                return {"tool": "bp_visualize", "step": step, "reason": "inspect results and save a ReviewSet"}
            return {"tool": "bp_context", "reason": "check for changes before retrying"}
    return {"tool": "bp_plan", "reason": "inspect the saved run before submission"}


def context(job, fs, level="brief", previous=None):
    if level not in ("brief", "standard", "full", "delta"):
        raise ValueError("Expected brief, standard, full or delta")
    if not fs.is_dir(job):
        raise ValueError("Run not found")
    steps = diagnosis._steps(job, fs)
    record = manifest.read(job, fs=fs, environments_too=level == "full") or {}
    identity = _key([str(job), record.get("created")])
    values = {s["folder"]: {k: s[k] for k in ("status", "has_log", "conflicting_markers") if k in s}
              for s in steps}
    cursor = {"run": identity, "manifest": record.get("hash"),
              "steps": {name: _key(value)[:16] for name, value in values.items()}}
    result = {"job": _job(job), "counts": dict(Counter(s["status"] for s in steps)),
              "next": suggest(steps), "cursor": cursor}
    if level == "delta":
        if not isinstance(previous, dict) or previous.get("run") != identity:
            raise ValueError("Pass the cursor from this run's prior bp_context response")
        old = previous["steps"]
        if previous == cursor:
            return {"changed": {}, "removed": [], "manifest_changed": False}
        changed = {k: v for k, v in values.items() if old.get(k) != cursor["steps"][k]}
        return {"changed": changed,
                "removed": sorted(set(old) - set(values)),
                "manifest_changed": previous.get("manifest") != cursor["manifest"],
                "next": suggest([s for s in steps if s["folder"] in changed]) if changed else None,
                "cursor": cursor}
    if level != "brief":
        result.update(usage=_usage(job, fs), tools=[{k: t.get(k) for k in
                      ("tool", "order", "tool_version", "installation")} for t in record.get("tools", [])],
                      diagnosis=diagnosis.diagnose(job, fs, limit=3))
        for summary, tool in zip(result["tools"], record.get("tools", [])):
            summary["passed"] = (tool.get("parameters") or {}).get("passed", {})
    if level == "full":
        result["manifest"] = record
    return result


def _summary(values):
    return {"count": len(values), "sample": sorted(values)[:10]}


def _table(job, step, table, fs):
    names = lineage.tables(job, step, fs=fs)
    if "/" not in table and sum(n.rsplit("/", 1)[-1].lower().removesuffix(".csv") ==
                                table.lower().removesuffix(".csv") for n in names) > 1:
        raise ValueError("Ambiguous table. Include its folder")
    match = lineage._match_table(table, names)
    if not match:
        raise ValueError(f"No unique table {table} in {step}. Available: {names}")
    reader = csv.DictReader(io.StringIO(fs.read_text(fs.join(job, step, *match.split("/"))).lstrip("\ufeff")))
    if "id" not in (reader.fieldnames or []):
        raise ValueError("Comparisons require an id column")
    rows = {}
    for item in reader:
        if not item["id"] or item["id"] in rows:
            raise ValueError("Cannot pair empty or duplicate IDs")
        rows[item["id"]] = item
    return rows, reader.fieldnames


def compare(job, against, fs, step=None, table=None, column=None):
    a, b = (_record(j, fs) for j in (job, against))
    left, right = (diagnosis.diagnose(j, fs, step, limit=3) for j in (job, against))
    if step and not (left["matched"] and right["matched"]):
        raise ValueError("Choose a step present in both runs")
    result = {"jobs": [_job(job), _job(against)],
              "changes": manifest.compare(a, b) if a and b else None,
              "usage": [_usage(j, fs) for j in (job, against)],
              "accounting": [left, right],
              "comparability": "Check definitions, units and input identity before interpreting shared IDs"}
    result["markers"] = [dict(Counter(s["marker"] for s in run["steps"])) for run in (left, right)]
    result["usage_delta"] = {k: value - result["usage"][0][k] for k, value in result["usage"][1].items()
                             if value is not None and result["usage"][0][k] is not None}
    if table or column:
        if not step or not table or left["matched"] != 1 or right["matched"] != 1:
            raise ValueError("Choose one common step and table")
        (x, xc), (y, yc) = (_table(j, r["steps"][0]["step"], table, fs)
                            for j, r in ((job, left), (against, right)))
        common = sorted(x.keys() & y.keys())
        result.update(shared=len(common), added=_summary(y.keys() - x.keys()),
                      removed=_summary(x.keys() - y.keys()))
        if column and (column not in xc or column not in yc):
            raise ValueError("Metric absent from one or both tables")
        metrics = {}
        for k in ([column] if column else [c for c in xc if c in yc and c != "id"][:30]):
            paired = []
            for sid in common:
                try:
                    u, v = float(x[sid][k]), float(y[sid][k])
                except (TypeError, ValueError):
                    continue
                if all(math.isfinite(n) for n in (u, v, v-u)):
                    paired.append((sid, u, v))
            if not paired:
                continue
            def stats(nums):
                return {"min": min(nums), "median": median(nums), "max": max(nums)}
            metrics[k] = dict(pairs=len(paired), skipped=len(common)-len(paired),
                              left=stats([u for _, u, v in paired]), right=stats([v for _, u, v in paired]),
                              change=stats([v-u for _, u, v in paired]),
                              examples=[{"id": sid, "left": u, "right": v, "delta": v-u}
                                        for sid, u, v in paired[:10]])
        result["metrics"] = metrics
        if not metrics:
            result["comparability"] = "No finite numeric pairs on shared IDs"
    return result


def _graph(job, fs):
    return _json(fs, fs.join(job, "RunTime", "pipeline_graph.json"))


def _declared_count(ids):
    from . import id_patterns
    if isinstance(ids, str):
        ids = [ids]
    if any(not isinstance(i, str) or id_patterns.is_lazy(i) for i in ids):
        return None
    return id_patterns.count_ids(ids)


def plan(job, fs, history=None):
    """Inspect saved declarations without importing the user's pipeline."""
    record = _record(job, fs)
    graph = _graph(job, fs)
    if not record and not graph:
        raise ValueError("Save the pipeline first. No manifest or graph found")
    steps = diagnosis._steps(job, fs)
    resources = [s.get("resources") or {} for s in graph.get("steps", [])]
    gpu = [r for r in resources if str(r.get("gpu") or "").strip().lower() not in ("none", "")
           and r.get("gpus", 1) not in (0, "0")]
    declared = {}
    for s in steps:
        expected = _json(fs, fs.join(job, s["folder"], ".expected_outputs.json"))
        outputs = expected.get("output_structure", {})
        declared[s["folder"]] = {name: _declared_count(v["ids"])
                                 for name, v in outputs.items() if isinstance(v, dict)
                                 and isinstance(v.get("ids"), list) and "files" in v}
    unavailable, unchecked = [], []
    for t in record.get("tools", []):
        profile = t.get("installation") or {}
        if not profile:
            unchecked.extend(t.get("environments") or [])
        for path in [profile.get("bin_dir"), *(profile.get("folders") or {}).values()]:
            if path and not fs.is_dir(path):
                unavailable.append(path)
        unavailable.extend(p for p in profile.get("files", []) if not fs.is_file(p))
        for command in profile.get("commands", []):
            if profile.get("bin_dir"):
                path = fs.join(profile["bin_dir"], command)
                if not fs.is_file(path):
                    unavailable.append(path)
            else:
                unchecked.append(command)
    result = {"job": _job(job), "steps": len(graph.get("steps") or record.get("tools", [])),
              "input_ids_per_step": {str(t["order"]): _declared_count(t["parameters"]["passed"]["ids"])
                                     for t in record.get("tools", [])
                                     if isinstance((t.get("parameters") or {}).get("passed", {}).get("ids"), (list, str))},
              "gpu_steps": len(gpu) if resources else None, "resources": resources,
              "declared_per_stream": declared, "missing_paths": sorted(set(unavailable)),
              "unchecked_environments_or_commands": sorted(set(unchecked)),
              "completed_candidates": [s["folder"] for s in steps if s["status"] == "completed"
                                       and not s.get("conflicting_markers")],
              "estimate": None, "basis": "Saved plan only. Check scheduler, payloads and execution host before reuse."}
    samples = []
    if history is None:
        parent = str(job).replace("\\", "/").rstrip("/").rsplit("/", 1)
        if len(parent) == 2 and parent[0]:
            history = [fs.join(parent[0], name) for name in project_docs.job_dirs(parent[0], fs)
                       if name != parent[1]][:5]
    for other in dict.fromkeys(history or []):
        past = _record(other, fs)
        if other == job or not past:
            continue
        changes = manifest.compare(past, record) if record else None
        result.setdefault("history", []).append({"run": _job(other), "changes": changes})
        previous = diagnosis._steps(other, fs)
        old_resources = [s.get("resources") or {} for s in _graph(other, fs).get("steps", [])]
        if (record.get("hash") and record["hash"] == past.get("hash") and resources
                and resources == old_resources and previous
                and all(s["status"] == "completed" and not s.get("conflicting_markers") for s in previous)):
            samples.append(_usage(other, fs))
    if samples:
        estimates = {}
        for field in samples[0]:
            values = [s[field] for s in samples if s[field] is not None]
            if len(values) >= 2:
                estimates[field] = {"n": len(values), "median": median(values),
                                    "low": min(values), "high": max(values)}
        result["estimate"] = estimates or None
    return result


def handoff(job, fs, decisions=None, hypotheses=None, questions=None):
    record = _record(job, fs)
    parent = str(job).replace("\\", "/").rstrip("/").rsplit("/", 1)[0]
    docs = project_docs.paths(parent, fs)
    facts = context(job, fs, "standard")
    facts.pop("cursor", None)
    project = fs.read_text(docs["project"])[:2500] if fs.is_file(docs["project"]) else ""
    history = project_docs.history_entries(parent, fs)[-8:]
    completed = []
    for name in project_docs.job_dirs(parent, fs)[:12]:
        path = fs.join(parent, name)
        state = diagnosis._steps(path, fs)
        if state and all(s["status"] == "completed" and not s.get("conflicting_markers") for s in state):
            previous = manifest.read(path, fs, environments_too=False) or {}
            if previous.get("created"):
                completed.append((previous["created"], name))
    return {"facts": facts, "project_excerpt": project, "history": history,
            "latest_completed_by_creation": max(completed)[1] if completed else None,
            "history_scope": "Up to 12 sibling runs, completion markers only",
            "environment_digests": record.get("environments_resolved", {}),
            "input_files": [t["parameters"]["input_files"] for t in record.get("tools", [])
                            if (t.get("parameters") or {}).get("input_files")],
            "user_decisions": decisions or [], "agent_hypotheses": hypotheses or [],
            "open_questions": questions or [], "next": facts["next"]}


def main():
    parser = argparse.ArgumentParser(prog="bp-inspect")
    parser.add_argument("action", choices=["plan", "compare", "context", "handoff", "diagnose"])
    parser.add_argument("job")
    parser.add_argument("--against")
    parser.add_argument("--step")
    parser.add_argument("--table")
    parser.add_argument("--column")
    parser.add_argument("--history", action="append")
    parser.add_argument("--level", default="brief")
    parser.add_argument("--cursor", help="JSON cursor from a previous context")
    args = parser.parse_args()
    fs = remote.LocalFS()
    try:
        if args.action == "compare":
            if not args.against:
                parser.error("compare requires --against")
            report = compare(args.job, args.against, fs, args.step, args.table, args.column)
        elif args.action == "plan":
            report = plan(args.job, fs, args.history)
        elif args.action == "diagnose":
            report = diagnosis.diagnose(args.job, fs, args.step)
        elif args.action == "context":
            report = context(args.job, fs, args.level, json.loads(args.cursor) if args.cursor else None)
        else:
            report = handoff(args.job, fs)
        print(json.dumps(report, indent=2, ensure_ascii=False))
    except (ValueError, OSError, KeyError) as exc:
        parser.error(str(exc))
