#!/usr/bin/env python3

import argparse
import csv
import os


def to_int(value, default=0):
    try:
        if value in ("", ".", None):
            return default
        return int(float(value))
    except ValueError:
        return default


def read_tsv(path):
    with open(path, "r", encoding="utf-8") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def write_matrix(path, row_ids, col_ids, values, missing):
    os.makedirs(os.path.dirname(path), exist_ok=True)
    with open(path, "w", newline="", encoding="utf-8") as handle:
        writer = csv.writer(handle, delimiter="\t")
        writer.writerow(["variant_id"] + col_ids)
        for rid in row_ids:
            writer.writerow([rid] + [values.get((rid, col), missing) for col in col_ids])


def build_matrices(args):
    somatic_rows = read_tsv(args.somatic)
    per_cell_rows = read_tsv(args.per_cell_counts)
    variants = [
        row["variant_id"] for row in somatic_rows
        if row.get("somatic_status") == "PASS"
    ]
    variant_set = set(variants)
    cells = sorted({row["cell_id"] for row in per_cell_rows if row["variant_id"] in variant_set})

    alt_values = {}
    dp_values = {}
    vaf_values = {}
    binary_values = {}

    for row in per_cell_rows:
        vid = row["variant_id"]
        if vid not in variant_set:
            continue
        cell = row["cell_id"]
        dp = to_int(row.get("dp"))
        alt = to_int(row.get("alt"))
        vaf = alt / dp if dp > 0 else None

        alt_values[(vid, cell)] = str(alt)
        dp_values[(vid, cell)] = str(dp)
        vaf_values[(vid, cell)] = args.missing_value if vaf is None else f"{vaf:.6g}"

        if dp < args.min_cell_depth:
            binary = args.missing_value
        elif alt >= args.min_cell_alt_count and vaf is not None and vaf >= args.min_cell_vaf:
            binary = "1"
        else:
            binary = "0"
        binary_values[(vid, cell)] = binary

    prefix = os.path.join(args.outdir, args.sample_id)
    write_matrix(prefix + ".AltMatrix.tsv", variants, cells, alt_values, args.missing_value)
    write_matrix(prefix + ".DpMatrix.tsv", variants, cells, dp_values, args.missing_value)
    write_matrix(prefix + ".VAFMatrix.tsv", variants, cells, vaf_values, args.missing_value)
    write_matrix(prefix + ".BinaryMatrix.tsv", variants, cells, binary_values, args.missing_value)


def parse_args():
    parser = argparse.ArgumentParser()
    parser.add_argument("--somatic", required=True)
    parser.add_argument("--per-cell-counts", required=True)
    parser.add_argument("--outdir", required=True)
    parser.add_argument("--sample-id", required=True)
    parser.add_argument("--min-cell-depth", type=int, default=3)
    parser.add_argument("--min-cell-alt-count", type=int, default=1)
    parser.add_argument("--min-cell-vaf", type=float, default=0.2)
    parser.add_argument("--missing-value", default="NA")
    return parser.parse_args()


def main():
    args = parse_args()
    build_matrices(args)


if __name__ == "__main__":
    main()
