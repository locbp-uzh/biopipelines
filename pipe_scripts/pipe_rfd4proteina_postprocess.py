#!/usr/bin/env python3
# Authors (2026): G. Quargnali & P. Rivera-Fuentes @ LOCBP (https://www.locbp.com/) University of Zurich Switzerland
#
# Licensed under the MIT License. See LICENSE file in the project root for details.

"""
Post-process RFD4-Proteina outputs into BioPipelines streams and tables.

`rfd4-generate` writes `<run>/inference_samples/<key>_<i>/<key>_<i>_generated.cif` for every spec key and replicate `i` counted from 0. Here each of those becomes the design `<key>_<i+1>`: the annotated CIF is converted to PDB, its polymer sequences are read off, and one row per design lands in the structures, sequences and metrics tables. Upstream's inline metrics (`inference_metrics/per_example_metrics*.csv`) are re-keyed to the design ids.

The ids come from the inputs manifest, not from the files found, so a design that was expected and never written is a failure row rather than a silent gap.

Usage:
    python pipe_rfd4proteina_postprocess.py \\
        --run-dir <rfd4 out_dir> --manifest-json <inputs_manifest.json> --num-designs N \\
        --structures-dir <dir> --structures-map-csv <csv> --sequences-csv <csv> \\
        --structures-csv <csv> --metrics-csv <csv> --local-missing-csv <csv>
"""

import argparse
import glob
import json
import math
import os
import sys
from typing import Dict, List, Optional, Tuple

import pandas as pd

sys.path.append(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
sys.path.append(os.path.dirname(os.path.abspath(__file__)))
from biopipelines.biopipelines_io import step_id_from_table_path  # noqa: E402
from biopipelines.sele_utils import list_to_sele  # noqa: E402
# The CIF to PDB conversion and the sequence reader are shared with RFdiffusion3, which solved the same Biopython column and ligand bond problems.
from pipe_rfdiffusion3_postprocess import convert_cif_to_pdb, extract_sequence_from_pdb  # noqa: E402

# Upstream annotates every atom of its generated CIF with the conditioning it was built under. The first column names the preserved region a coordinate-conditioned atom came from ('.' when the atom was designed); the second is its coordinate group, kept as the fallback for a build that writes one and not the other.
CONDITIONED_COLUMNS = ("_atom_site.annotation_src-coordinate-conditioned-region_1_atom",
                       "_atom_site.condition_CoordinateGroup_1_atom")
UNCONDITIONED_VALUES = (".", "?", "", "-1", "False", "false")

# Columns of upstream's per-example metrics CSV that are paths or the configuration dump; seed, ckpt_path and ckpt_name stay as the run record.
DROPPED_PREFIXES = ("generation.",)
DROPPED_COLUMNS = ("designed_structure_path", "output_base_dir", "dataset_name", "input_json_path", "metrics_tags")


def design_id(source_id: str, replicate: int) -> str:
    """BioPipelines id of replicate `replicate` (counted from 1)."""
    return f"{source_id}_{replicate}"


def upstream_id(source_id: str, replicate: int) -> str:
    """Upstream names replicates from 0: key `binder` gives `binder_0`, `binder_1`, ..."""
    return f"{source_id}_{replicate - 1}"


def locate_generated_cif(run_dir: str, uid: str) -> Optional[str]:
    path = os.path.join(run_dir, "inference_samples", uid, f"{uid}_generated.cif")
    return path if os.path.isfile(path) and os.path.getsize(path) > 0 else None


def conditioned_selections(cif_path: str) -> Tuple[str, str]:
    """(fixed, designed) selections of one design, read off the generated CIF's conditioning annotation.

    Both are chain-aware PyMOL selection strings in the design's own numbering, the numbering its PDB carries, so a downstream fixed/redesigned argument names the right positions without a mapping. A residue counts as fixed when any of its atoms was coordinate-conditioned. Lengths are the sampled ones, which is why this is read from the output rather than parsed from the contig: a preserved segment whose parent has unresolved residues arrives shorter than the contig asks for.
    """
    columns: List[str] = []
    held: Dict[Tuple[str, int], bool] = {}
    with open(cif_path) as f:
        for line in f:
            if line.startswith("_atom_site."):
                columns.append(line.strip())
            elif line.startswith(("ATOM", "HETATM")):
                if not columns:
                    return "", ""
                break
    key = next((c for c in CONDITIONED_COLUMNS if c in columns), None)
    if key is None or "_atom_site.auth_asym_id" not in columns or "_atom_site.auth_seq_id" not in columns:
        print(f"WARNING: {os.path.basename(cif_path)} carries no conditioning annotation; 'fixed' and 'designed' stay empty", file=sys.stderr)
        return "", ""
    i_key, i_chain, i_seq = (columns.index(key), columns.index("_atom_site.auth_asym_id"),
                             columns.index("_atom_site.auth_seq_id"))
    with open(cif_path) as f:
        for line in f:
            if not line.startswith(("ATOM", "HETATM")):
                continue
            fields = line.split()
            if len(fields) != len(columns):
                print(f"WARNING: {os.path.basename(cif_path)} has an atom row of {len(fields)} fields against {len(columns)} columns; 'fixed' and 'designed' stay empty", file=sys.stderr)
                return "", ""
            try:
                residue = (fields[i_chain], int(fields[i_seq]))
            except ValueError:
                continue
            held[residue] = held.get(residue, False) or fields[i_key] not in UNCONDITIONED_VALUES
    order = sorted(held)
    return (list_to_sele([r for r in order if held[r]]),
            list_to_sele([r for r in order if not held[r]]))


def read_inference_metrics(run_dir: str) -> Optional[pd.DataFrame]:
    """Upstream's per-example metrics, all job and re-evaluation files together, or None when scoring was off."""
    frames = []
    for path in sorted(glob.glob(os.path.join(run_dir, "inference_metrics", "per_example_metrics*.csv"))):
        try:
            frames.append(pd.read_csv(path, dtype={"example_id": str}))
        except Exception as e:
            print(f"WARNING: could not read {path}: {e}", file=sys.stderr)
    if not frames:
        return None
    merged = pd.concat(frames, ignore_index=True)
    if "example_id" not in merged.columns:
        return None
    merged = merged.drop_duplicates("example_id", keep="last")
    keep = [c for c in merged.columns
            if not c.startswith(DROPPED_PREFIXES) and c not in DROPPED_COLUMNS]
    return merged[keep]


def build_metrics_table(ids: List[str], uid_by_id: Dict[str, str], source_by_id: Dict[str, str],
                        frame: Optional[pd.DataFrame]) -> pd.DataFrame:
    """One row per design id with its source structure; the upstream metric columns follow, NaN where scoring did not reach a design."""
    base = pd.DataFrame({"id": ids, "structures.id": [source_by_id[i] for i in ids]})
    if frame is None:
        return base
    id_by_uid = {uid: oid for oid, uid in uid_by_id.items()}
    scored = frame.copy()
    scored["id"] = scored["example_id"].map(id_by_uid)
    scored = scored.dropna(subset=["id"]).drop(columns=["example_id"])
    return base.merge(scored, on="id", how="left")


def main():
    p = argparse.ArgumentParser(description="Post-process RFD4-Proteina outputs")
    p.add_argument("--run-dir", required=True)
    p.add_argument("--manifest-json", required=True)
    p.add_argument("--num-designs", type=int, required=True)
    p.add_argument("--structures-dir", required=True)
    p.add_argument("--structures-map-csv", required=True)
    p.add_argument("--sequences-csv", required=True)
    p.add_argument("--structures-csv", required=True)
    p.add_argument("--metrics-csv", required=True)
    p.add_argument("--local-missing-csv", required=True)
    args = p.parse_args()

    if not os.path.isfile(args.manifest_json):
        print(f"ERROR: inputs manifest not found: {args.manifest_json}", file=sys.stderr)
        sys.exit(1)
    with open(args.manifest_json) as f:
        manifest = json.load(f)
    failed_inputs = manifest.get("failed", {})

    os.makedirs(args.structures_dir, exist_ok=True)
    step_id = step_id_from_table_path(args.local_missing_csv)

    structures_rows, map_rows, sequences_rows, local_missing_rows = [], [], [], []
    ids, uid_by_id, source_by_id = [], {}, {}
    attempted = failures = 0

    for sid in manifest.get("attempted", []):
        for replicate in range(1, args.num_designs + 1):
            oid = design_id(sid, replicate)
            uid = upstream_id(sid, replicate)
            ids.append(oid)
            uid_by_id[oid] = uid
            source_by_id[oid] = sid
            attempted += 1
            row = {"id": oid, "structures.id": sid, "design": replicate, "cif": "", "pdb": "",
                   "n_chains": math.nan, "n_residues": math.nan, "fixed": "", "designed": ""}
            try:
                if sid in failed_inputs:
                    raise RuntimeError(f"input preparation failed: {failed_inputs[sid]}")
                cif = locate_generated_cif(args.run_dir, uid)
                if cif is None:
                    raise FileNotFoundError(f"no generated CIF for {uid} under {args.run_dir}/inference_samples")
                row["cif"] = cif
                pdb_path = os.path.join(args.structures_dir, f"{oid}.pdb")
                if not convert_cif_to_pdb(cif, pdb_path):
                    if os.path.exists(pdb_path):
                        os.remove(pdb_path)
                    raise RuntimeError("CIF to PDB conversion failed (see the step log)")
                chains = extract_sequence_from_pdb(pdb_path)
                if not chains:
                    raise RuntimeError("the designed structure has no polymer chain")
                row["pdb"] = pdb_path
                row["n_chains"] = len(chains)
                row["n_residues"] = sum(len(s) for s in chains.values())
                row["fixed"], row["designed"] = conditioned_selections(cif)
                map_rows.append({"id": oid, "file": pdb_path, "structures.id": sid})
                for chain_id, sequence in chains.items():
                    sequences_rows.append({
                        "id": f"{oid}_{chain_id}" if len(chains) > 1 else oid,
                        "design": oid,
                        "structures.id": sid,
                        "source_pdb": pdb_path,
                        "chain": chain_id,
                        "sequence": sequence,
                        "length": len(sequence),
                    })
            except Exception as e:
                print(f"WARNING: {oid} failed: {e}", file=sys.stderr)
                failures += 1
                local_missing_rows.append({
                    "id": oid, "removed_by": step_id, "kind": "failure", "cause": str(e)[:200]})
            structures_rows.append(row)

    for path in (args.structures_map_csv, args.sequences_csv, args.structures_csv,
                 args.metrics_csv, args.local_missing_csv):
        os.makedirs(os.path.dirname(path), exist_ok=True)

    pd.DataFrame(structures_rows, columns=["id", "structures.id", "design", "cif", "pdb", "n_chains", "n_residues",
                                           "fixed", "designed"]).to_csv(args.structures_csv, index=False)
    pd.DataFrame(map_rows, columns=["id", "file", "structures.id"]).to_csv(args.structures_map_csv, index=False)
    pd.DataFrame(sequences_rows, columns=["id", "design", "structures.id", "source_pdb", "chain", "sequence", "length"]
                 ).to_csv(args.sequences_csv, index=False)
    build_metrics_table(ids, uid_by_id, source_by_id, read_inference_metrics(args.run_dir)).to_csv(args.metrics_csv, index=False)
    pd.DataFrame(local_missing_rows, columns=["id", "removed_by", "kind", "cause"]
                 ).to_csv(args.local_missing_csv, index=False)

    print(f"Structures: {len(map_rows)} of {attempted} design(s) -> {args.structures_map_csv}")
    print(f"Sequences: {len(sequences_rows)} row(s) -> {args.sequences_csv}")
    print(f"Local failures: {failures}")

    # Nothing attempted means no input reached the model; every attempt failing means the step produced nothing.
    if not attempted:
        print("ERROR: no designs expected (no input structure was prepared)", file=sys.stderr)
        sys.exit(1)
    if failures == attempted:
        print(f"ERROR: all {attempted} expected design(s) failed", file=sys.stderr)
        sys.exit(1)


if __name__ == "__main__":
    main()
