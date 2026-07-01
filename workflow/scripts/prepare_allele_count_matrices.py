#!/usr/bin/env python3

import argparse
import csv
import gzip
import os


def open_text(path):
    return gzip.open(path, "rt") if path.endswith(".gz") else open(
        path, encoding="utf-8"
    )


def read_cells(path):
    with open(path, newline="", encoding="utf-8") as handle:
        return [
            row["cell_id"]
            for row in csv.DictReader(handle, delimiter="\t")
        ]


def read_variants(path):
    with open(path, newline="", encoding="utf-8") as handle:
        return [
            row["variant_id"]
            for row in csv.DictReader(handle, delimiter="\t")
            if row.get("selected") == "1"
        ]


def write_matrix(path, variants, cells, values, missing):
    os.makedirs(os.path.dirname(path), exist_ok=True)
    with open(path, "w", newline="", encoding="utf-8") as handle:
        writer = csv.writer(handle, delimiter="\t")
        writer.writerow(["variant_id"] + cells)
        for variant in variants:
            writer.writerow(
                [variant] + [
                    values.get((variant, cell), missing) for cell in cells
                ]
            )


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--variant-cell-long", required=True)
    parser.add_argument("--informative-variants", required=True)
    parser.add_argument("--cells", required=True)
    parser.add_argument("--alt-output", required=True)
    parser.add_argument("--dp-output", required=True)
    parser.add_argument("--binary-output", required=True)
    parser.add_argument("--min-depth", type=int, default=3)
    parser.add_argument("--min-alt", type=int, default=1)
    parser.add_argument("--min-vaf", type=float, default=0.2)
    args = parser.parse_args()

    cells = read_cells(args.cells)
    cell_set = set(cells)
    variants = read_variants(args.informative_variants)
    variant_set = set(variants)
    alt_values = {}
    dp_values = {}
    binary_values = {}
    with open_text(args.variant_cell_long) as handle:
        for row in csv.DictReader(handle, delimiter="\t"):
            cell = row.get("cell_id")
            variant = row.get("variant_id")
            if cell not in cell_set or variant not in variant_set:
                continue
            depth = int(float(row.get("dp") or 0))
            alt = int(float(row.get("alt") or 0))
            alt_values[(variant, cell)] = alt
            dp_values[(variant, cell)] = depth
            if depth >= args.min_depth:
                vaf = alt / depth if depth else 0
                binary_values[(variant, cell)] = int(
                    alt >= args.min_alt and vaf >= args.min_vaf
                )

    write_matrix(args.alt_output, variants, cells, alt_values, "NA")
    write_matrix(args.dp_output, variants, cells, dp_values, "NA")
    write_matrix(args.binary_output, variants, cells, binary_values, "NA")


if __name__ == "__main__":
    main()
