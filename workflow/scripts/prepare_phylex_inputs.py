#!/usr/bin/env python3

import argparse
import csv
import os


def read_matrix(path):
    with open(path, newline="", encoding="utf-8") as handle:
        reader = csv.reader(handle, delimiter="\t")
        header = next(reader)
        cells = header[1:]
        rows = {}
        for row in reader:
            if row:
                rows[row[0]] = row[1:]
    return cells, rows


def read_bulk(path):
    with open(path, newline="", encoding="utf-8") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        fields = reader.fieldnames or []
        required = {"ID", "b", "d", "major_cn", "minor_cn"}
        missing = required - set(fields)
        if missing:
            raise SystemExit(
                "PhylEx bulk table is missing columns: " + ", ".join(sorted(missing))
            )
        return fields, list(reader)


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--alt-matrix", required=True)
    parser.add_argument("--dp-matrix", required=True)
    parser.add_argument("--bulk-input", required=True)
    parser.add_argument("--bulk-output", required=True)
    parser.add_argument("--sc-output", required=True)
    args = parser.parse_args()

    cells, alt_rows = read_matrix(args.alt_matrix)
    dp_cells, dp_rows = read_matrix(args.dp_matrix)
    if cells != dp_cells:
        raise SystemExit("ALT and DP matrices have different cell order")
    fields, bulk_rows = read_bulk(args.bulk_input)
    shared = [
        row["ID"] for row in bulk_rows
        if row["ID"] in alt_rows and row["ID"] in dp_rows
    ]
    if not shared:
        raise SystemExit(
            "no variant IDs overlap PhylEx bulk table and scLongTrace matrices"
        )
    shared_set = set(shared)
    os.makedirs(os.path.dirname(args.bulk_output), exist_ok=True)
    with open(args.bulk_output, "w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields, delimiter="\t")
        writer.writeheader()
        for row in bulk_rows:
            if row["ID"] in shared_set:
                writer.writerow(row)

    with open(args.sc_output, "w", newline="", encoding="utf-8") as handle:
        writer = csv.writer(handle, delimiter="\t")
        writer.writerow(["ID", "Cell", "a", "d"])
        for variant in shared:
            for index, cell in enumerate(cells):
                depth_value = dp_rows[variant][index]
                alt_value = alt_rows[variant][index]
                if depth_value in {"", "NA"}:
                    continue
                depth = int(float(depth_value))
                alt = 0 if alt_value in {"", "NA"} else int(float(alt_value))
                if depth > 0:
                    writer.writerow([variant, cell, max(0, depth - alt), depth])


if __name__ == "__main__":
    main()
