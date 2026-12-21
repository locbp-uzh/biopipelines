#!/usr/bin/env python3
# Authors (2026): G. Quargnali & P. Rivera-Fuentes @ LOCBP (https://www.locbp.com/) University of Zurich Switzerland
#
# Licensed under the MIT License. See LICENSE file in the project root for details.

"""
Runtime helper script for Load filtering.

Filters CSV tables based on filtered IDs and saves them to Load's output folder.
"""

import os
import sys
import argparse
import json
import csv
import tempfile


def filter_csv_file(input_path, output_path, filtered_ids):
    folder = os.path.dirname(output_path) or "."
    os.makedirs(folder, exist_ok=True)
    count = 0
    with open(input_path, encoding="utf-8-sig", newline="") as src:
        reader = csv.reader(src, strict=True)
        header = next(reader, [])
        if "id" not in header:
            raise ValueError(f"Missing id column in {input_path}")
        index = header.index("id")
        temp = tempfile.NamedTemporaryFile(dir=folder, mode="w", encoding="utf8", newline="", delete=False)
        try:
            with temp:
                writer = csv.writer(temp)
                writer.writerow(header)
                for row in reader:
                    if not row:
                        continue
                    if len(row) != len(header):
                        raise ValueError(f"Invalid row {reader.line_num} in {input_path}")
                    if row[index] in filtered_ids:
                        writer.writerow(row)
                        count += 1
            os.replace(temp.name, output_path)
        finally:
            if os.path.exists(temp.name):
                os.unlink(temp.name)
    print(f"{output_path}: {count} rows")
    return count


def filter_tables(config_data):
    ids = set(config_data["filtered_ids"])
    if "copies" not in config_data:
        raise ValueError("Regenerate this Load step to record the original filter paths")
    copies = config_data["copies"]
    sources = {os.path.realpath(item["source"]) for item in copies}
    for source in sources:
        if not os.path.isfile(source):
            raise FileNotFoundError(source)
    for item in copies:
        if os.path.realpath(item["destination"]) in sources:
            raise ValueError("Refusing to overwrite a filter source")
    for item in copies:
        filter_csv_file(item["source"], item["destination"], ids)
    return 0


def main():
    parser = argparse.ArgumentParser(description='Filter Load tables')
    parser.add_argument('--config', required=True, help='JSON config file with filter parameters')

    args = parser.parse_args()

    # Load configuration
    if not os.path.exists(args.config):
        print(f"Error: Config file not found: {args.config}", file=sys.stderr)
        sys.exit(1)

    try:
        with open(args.config, 'r') as f:
            config_data = json.load(f)
    except Exception as e:
        print(f"Error loading config: {e}", file=sys.stderr)
        sys.exit(1)

    # Filter tables
    exit_code = filter_tables(config_data)
    sys.exit(exit_code)


if __name__ == "__main__":
    main()
