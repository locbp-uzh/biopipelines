#!/usr/bin/env python3
# Authors (2026): G. Quargnali & P. Rivera-Fuentes @ LOCBP (https://www.locbp.com/) University of Zurich Switzerland
#
# Licensed under the MIT License. See LICENSE file in the project root for details.

"""
MSA format conversion between CSV and A3M.

Reads an input MSA table CSV and converts each referenced MSA file to the target format.

CSV format: columns `key, sequence` (key=-1 for all rows) — Boltz2 public server convention.
A3M format: FASTA-like with `>header\\nsequence\\n` pairs, query sequence first.
"""

import argparse
import csv
import shutil
import json
import os
import sys

import pandas as pd

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from biopipelines import id_patterns, msa_integrity as integrity
from biopipelines.biopipelines_io import MISSING_COLUMNS, step_id_from_table_path  # noqa: E402
from biopipelines.id_map_utils import MsaLookup, prune_redundant_provenance_columns  # noqa: E402


def parse_arguments():
    parser = argparse.ArgumentParser(
        description='Convert MSA files between CSV and A3M formats'
    )
    parser.add_argument(
        '--config', required=True,
        help='Path to MSA conversion config JSON'
    )
    return parser.parse_args()


def a3m_meta_path(csv_file: str) -> str:
    """Sidecar beside a CSV MSA holding its A3M `#` meta line and `>` headers.

    Boltz rejects a CSV whose columns are not exactly ('key', 'sequence'), so the
    identifiers cannot be a column and live next to the file instead.
    """
    return os.path.splitext(csv_file)[0] + ".a3m_meta"


def read_a3m_meta(csv_file: str):
    """Return (meta_line, headers) for a CSV MSA, or ("", []) when there is no sidecar."""
    path = a3m_meta_path(csv_file)
    if not os.path.exists(path):
        return "", []
    with open(path) as f:
        lines = f.read().split("\n")
    meta = lines[0].strip() if lines else ""
    headers = list(lines[1:])
    while headers and headers[-1] == "":
        headers.pop()
    return meta, headers


def write_a3m_meta(csv_file: str, meta: str, headers) -> None:
    """Persist the A3M meta line and per-row headers beside a CSV MSA."""
    if not meta and not any(headers):
        return
    with open(a3m_meta_path(csv_file), 'w') as f:
        f.write((meta or "") + "\n")
        for hdr in headers:
            f.write(hdr + "\n")


def convert_csv_to_a3m(csv_file: str, output_a3m: str) -> str:
    """
    Convert a Boltz2-style CSV MSA file to A3M format.

    Writes the A3M header line (``#<query_length>\\t<cardinality>``) followed by
    FASTA-like ``>index\\nsequence\\n`` pairs.  The first sequence is treated as
    the query.

    Field order matters: ColabFold splits that line on tab and reads field 1 as
    the per-chain query length(s) and field 2 as the chain cardinality, then
    treats anything with cardinality != 1 as a multi-chain complex.

    A CSV with an `.a3m_meta` sidecar round-trips its real UniRef identifiers; without
    one the headers are synthesised as indices, which ColabFold cannot pair chains on.

    Args:
        csv_file: Input CSV with columns `key, sequence`
        output_a3m: Output A3M file path

    Returns:
        Query sequence (first sequence in the MSA)
    """
    df = pd.read_csv(csv_file, dtype=str, keep_default_na=False)

    if 'sequence' not in df.columns:
        raise ValueError(f"CSV file missing 'sequence' column: {csv_file}")

    sequences = df['sequence'].tolist()
    if not sequences:
        raise ValueError(f"No sequences found in CSV file: {csv_file}")

    meta, headers = read_a3m_meta(csv_file)
    headers = (headers + [""] * len(sequences))[:len(sequences)]
    if not meta:
        meta = f"#{len(sequences[0])}\t1"

    with open(output_a3m, 'w') as f:
        f.write(meta + "\n")
        for i, (seq, hdr) in enumerate(zip(sequences, headers)):
            f.write(f">{hdr or (100 + i)}\n{seq}\n")

    return sequences[0]


def convert_a3m_to_csv(a3m_file: str, output_csv: str) -> str:
    """
    Convert an A3M file to Boltz2-style CSV format.

    The ``#`` metadata line and every ``>`` header are kept in an `.a3m_meta` sidecar,
    so converting the CSV back to A3M restores the original identifiers.

    Args:
        a3m_file: Input A3M file
        output_csv: Output CSV file path

    Returns:
        Query sequence (first sequence in the A3M)
    """
    sequences = []
    headers = []
    meta = ""
    current_seq = ""

    with open(a3m_file, 'r') as f:
        for line in f:
            line = line.strip()
            if not line:
                continue
            if line.startswith('#'):
                if not meta:
                    meta = line
                continue
            if line.startswith('>'):
                if current_seq:
                    sequences.append(current_seq)
                    current_seq = ""
                headers.append(line[1:])
            else:
                current_seq += line

    if current_seq:
        sequences.append(current_seq)

    if not sequences:
        raise ValueError(f"No sequences found in A3M file: {a3m_file}")

    headers = (headers + [""] * len(sequences))[:len(sequences)]
    msa_data = [{'key': -1, 'sequence': seq} for seq in sequences]
    msa_df = pd.DataFrame(msa_data)
    msa_df.to_csv(output_csv, index=False)

    write_a3m_meta(output_csv, meta, headers)

    return sequences[0]


def selected_rows(df, patterns):
    """Match exact stream ids first, then unambiguous legacy aliases."""
    if "id" not in df:
        raise ValueError("Input MSA table missing id column")
    ids, complete = id_patterns.try_expand_ids(patterns)
    if not complete:
        ids = id_patterns.select_ids(patterns, df["id"].tolist(), where="MSA")
    if len(set(ids)) != len(ids):
        raise ValueError("Duplicate selected MSA id")
    return MsaLookup.select_rows(df.to_dict("records"), ids)


def main():
    args = parse_arguments()

    with open(args.config, 'r') as f:
        config = json.load(f)

    input_msa_table = config['input_msa_table']
    convert = config['convert']
    output_folder = config['output_folder']
    output_msas_csv = config['output_msas_csv']
    local_missing_csv = config['local_missing_csv']

    os.makedirs(output_folder, exist_ok=True)

    if not os.path.exists(input_msa_table):
        print(f"Error: Input MSA table not found: {input_msa_table}")
        sys.exit(1)

    df = pd.read_csv(input_msa_table, dtype=str, keep_default_na=False)

    if 'file' not in df.columns:
        print(f"Error: Input MSA table missing 'file' column")
        sys.exit(1)

    ext = ".a3m" if convert == "a3m" else ".csv"
    output_rows = []
    failures = []
    step_id = step_id_from_table_path(local_missing_csv)

    rows = (selected_rows(df, config["selected_ids"]) if "selected_ids" in config
            else df.to_dict("records"))
    print(f"Selected {len(rows)} of {len(df)} MSA rows")
    version = integrity.digest(__file__)
    reused = 0
    for row in rows:
        msa_file = row['file']
        msa_file = '' if pd.isna(msa_file) else str(msa_file)
        out_id = str(row.get('id', '') or '')
        provenance = row.get('sequences.id', '')
        provenance = '' if pd.isna(provenance) else str(provenance)

        if not msa_file or not os.path.exists(msa_file):
            cause = f"MSA file not found: {msa_file}" if msa_file else "no file is listed for this id in the input MSA table"
            print(f"Warning: {out_id}: {cause}")
            failures.append({"id": out_id, "removed_by": step_id, "kind": "failure", "cause": cause})
            continue

        output_file = os.path.join(output_folder, f"{out_id}{ext}")

        if not out_id or any(c in out_id for c in ("/", chr(92))):
            raise ValueError("Invalid MSA output id")
        checkpoint = output_file + ".conversion.json"
        try:
            key = [version, integrity.fingerprint(msa_file), convert, row.get("sequence")]
            previous = integrity.read_record(checkpoint)
            if (previous.get("key") == key and previous.get("query") and os.path.isfile(output_file)
                    and previous.get("output") == integrity.fingerprint(output_file)):
                query_seq = previous["query"]
                reused += 1
            else:
                query_seq = integrity.validate(msa_file, row.get("sequence"))
                with integrity.staged(output_file, alignment=True) as tmp:
                    if msa_file.endswith(ext):
                        shutil.copyfile(msa_file, tmp)
                        if convert == "csv" and os.path.isfile(a3m_meta_path(msa_file)):
                            shutil.copyfile(a3m_meta_path(msa_file), a3m_meta_path(tmp))
                    elif convert == "a3m":
                        convert_csv_to_a3m(msa_file, tmp)
                    else:
                        convert_a3m_to_csv(msa_file, tmp)
                    integrity.validate(tmp, query_seq)
                integrity.record(checkpoint, {"key": key, "query": query_seq,
                                              "output": integrity.fingerprint(output_file)})
        except (ValueError, csv.Error) as exc:
            failures.append(dict(id=out_id, removed_by=step_id, kind="failure", cause=str(exc)))
            continue

        output_rows.append({
            'id': out_id,
            'sequences.id': provenance,
            'sequence': query_seq,
            'file': output_file
        })

    output_df = prune_redundant_provenance_columns(
        pd.DataFrame(output_rows, columns=['id', 'sequences.id', 'sequence', 'file']))
    with integrity.staged(output_msas_csv) as tmp:
        output_df.to_csv(tmp, index=False)
    os.makedirs(os.path.dirname(local_missing_csv), exist_ok=True)
    with integrity.staged(local_missing_csv) as tmp:
        pd.DataFrame(failures, columns=MISSING_COLUMNS).to_csv(tmp, index=False)
    print(f"Selected {len(rows)}, converted {len(output_rows) - reused}, reused {reused}, failed {len(failures)}")
    print(f"Output table: {output_msas_csv}")


if __name__ == "__main__":
    main()
