#!/usr/bin/env python3

import argparse
import csv
import gzip
import math
import os


def open_text(path):
    return gzip.open(path, "rt") if path.endswith(".gz") else open(
        path, encoding="utf-8"
    )


def read_binary(path):
    with open(path, newline="", encoding="utf-8") as handle:
        reader = csv.reader(handle, delimiter="\t")
        header = next(reader)
        cells = header[1:]
        variants = []
        rows = []
        for row in reader:
            if not row:
                continue
            variants.append(row[0])
            rows.append(row[1:])
    return cells, variants, rows


def read_cnv_profile(path):
    with open_text(path) as handle:
        reader = csv.reader(handle, delimiter="\t")
        header = next(reader)
        if len(header) < 2:
            raise SystemExit("CNV profile needs cell_id plus numeric features")
        profiles = {}
        for row in reader:
            if not row or not row[0]:
                continue
            try:
                profiles[row[0]] = [float(value) for value in row[1:]]
            except ValueError as error:
                raise SystemExit(
                    f"non-numeric CNV value for cell {row[0]}: {error}"
                )
    if not profiles:
        raise SystemExit("CNV profile contains no cells")
    widths = {len(values) for values in profiles.values()}
    if len(widths) != 1:
        raise SystemExit("CNV profile rows have inconsistent feature counts")
    return header[1:], profiles


def cosine(left, right):
    numerator = sum(a * b for a, b in zip(left, right))
    left_norm = math.sqrt(sum(value * value for value in left))
    right_norm = math.sqrt(sum(value * value for value in right))
    if left_norm == 0 or right_norm == 0:
        return 0.0
    return numerator / (left_norm * right_norm)


def write_tsv(path, rows):
    os.makedirs(os.path.dirname(path), exist_ok=True)
    with open(path, "w", newline="", encoding="utf-8") as handle:
        csv.writer(handle, delimiter="\t").writerows(rows)


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--binary-matrix", required=True)
    parser.add_argument("--cnv-profile", required=True)
    parser.add_argument("--cells-output", required=True)
    parser.add_argument("--snv-output", required=True)
    parser.add_argument("--cnv-output", required=True)
    parser.add_argument("--labels-output", required=True)
    parser.add_argument("--missing-value", default="3")
    parser.add_argument("--min-overlap-cells", type=int, default=3)
    args = parser.parse_args()

    cells, _variants, binary_rows = read_binary(args.binary_matrix)
    _features, cnv_profiles = read_cnv_profile(args.cnv_profile)
    retained = [index for index, cell in enumerate(cells) if cell in cnv_profiles]
    if len(retained) < args.min_overlap_cells:
        raise SystemExit(
            f"only {len(retained)} cells overlap genotype and CNV inputs; "
            f"at least {args.min_overlap_cells} are required"
        )

    retained_cells = [cells[index] for index in retained]
    snv_rows = []
    for index in retained:
        values = []
        for row in binary_rows:
            value = row[index]
            values.append("0" if value in {args.missing_value, "NA", ""} else value)
        snv_rows.append(values)

    cnv_rows = []
    for left_cell in retained_cells:
        cnv_rows.append([
            f"{cosine(cnv_profiles[left_cell], cnv_profiles[right_cell]):.10g}"
            for right_cell in retained_cells
        ])

    write_tsv(args.cells_output, [["cell_index", "cell_id"]] + [
        [index, cell] for index, cell in enumerate(retained_cells)
    ])
    write_tsv(args.snv_output, snv_rows)
    write_tsv(args.cnv_output, cnv_rows)
    # SCGclust currently requires a labels file even for unsupervised use.
    # Unique placeholders avoid influencing silhouette-based model selection.
    write_tsv(
        args.labels_output,
        [["group"]] + [[f"placeholder_{index}"] for index, _cell in enumerate(
            retained_cells
        )],
    )


if __name__ == "__main__":
    main()
