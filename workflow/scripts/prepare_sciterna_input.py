#!/usr/bin/env python3

import argparse
import csv
import gzip
import os
from collections import Counter, defaultdict


def open_text(path):
    if path.endswith(".gz"):
        return gzip.open(path, "rt")
    return open(path, "r", encoding="utf-8")


def to_int(value):
    try:
        return max(0, int(float(value)))
    except (TypeError, ValueError):
        return 0


def read_cells(path):
    with open_text(path) as handle:
        return [line.strip() for line in handle if line.strip()]


def read_selected_variants(path):
    selected = []
    with open(path, newline="", encoding="utf-8") as handle:
        for row in csv.DictReader(handle, delimiter="\t"):
            if row.get("selected") != "1":
                continue
            try:
                rank = int(row.get("selection_rank", ""))
            except ValueError:
                rank = 10**9
            selected.append((rank, row["variant_id"]))
    selected.sort()
    return [variant_id for _rank, variant_id in selected]


def write_count_matrix(path, cells, variants, values):
    with open(path, "w", newline="", encoding="utf-8") as handle:
        writer = csv.writer(handle)
        writer.writerow(["Cell", *variants])
        for cell_id in cells:
            writer.writerow([
                cell_id,
                *(values.get((cell_id, variant_id), 0) for variant_id in variants),
            ])


def main():
    parser = argparse.ArgumentParser(
        description="Convert scLongTrace allele counts to SCITE-RNA ref/alt CSV matrices."
    )
    parser.add_argument("--variant-cell-long", required=True)
    parser.add_argument("--ranked-variants", required=True)
    parser.add_argument("--all-cells", required=True)
    parser.add_argument("--ref-output", required=True)
    parser.add_argument("--alt-output", required=True)
    parser.add_argument("--cell-map-output", required=True)
    parser.add_argument("--variant-map-output", required=True)
    parser.add_argument("--min-observed-variants", type=int, default=3)
    parser.add_argument("--max-cells", type=int, default=500)
    args = parser.parse_args()

    variants = read_selected_variants(args.ranked_variants)
    if not variants:
        raise SystemExit("no selected informative variants are available for SCITE-RNA")
    variant_set = set(variants)
    all_cells = read_cells(args.all_cells)
    all_cell_set = set(all_cells)

    ref_counts = {}
    alt_counts = {}
    observed = Counter()
    alt_sum = Counter()
    depth_sum = Counter()
    with open_text(args.variant_cell_long) as handle:
        for row in csv.DictReader(handle, delimiter="\t"):
            variant_id = row.get("variant_id", "")
            cell_id = row.get("cell_id", "")
            if variant_id not in variant_set or cell_id not in all_cell_set:
                continue
            depth = to_int(row.get("dp"))
            alt = to_int(row.get("alt"))
            other = to_int(row.get("oth"))
            # SCITE-RNA models biallelic reference/alternative counts. Reads
            # assigned to other alleles are excluded from both categories.
            ref = max(depth - alt - other, 0)
            alt = min(alt, depth)
            ref_counts[(cell_id, variant_id)] = ref
            alt_counts[(cell_id, variant_id)] = alt
            if ref + alt > 0:
                observed[cell_id] += 1
                alt_sum[cell_id] += alt
                depth_sum[cell_id] += ref + alt

    eligible = [
        cell_id for cell_id in all_cells
        if observed[cell_id] >= args.min_observed_variants
    ]
    eligible.sort(
        key=lambda cell_id: (
            -observed[cell_id],
            -alt_sum[cell_id],
            -depth_sum[cell_id],
            cell_id,
        )
    )
    if args.max_cells > 0:
        eligible = eligible[:args.max_cells]
    if len(eligible) < 2:
        raise SystemExit("fewer than two cells pass the SCITE-RNA coverage filter")

    for path in (
        args.ref_output,
        args.alt_output,
        args.cell_map_output,
        args.variant_map_output,
    ):
        os.makedirs(os.path.dirname(path), exist_ok=True)

    write_count_matrix(args.ref_output, eligible, variants, ref_counts)
    write_count_matrix(args.alt_output, eligible, variants, alt_counts)

    with open(args.cell_map_output, "w", newline="", encoding="utf-8") as handle:
        writer = csv.writer(handle, delimiter="\t")
        writer.writerow([
            "sciterna_cell_index",
            "cell_id",
            "observed_variants",
            "total_alt_count",
            "total_biallelic_depth",
        ])
        for index, cell_id in enumerate(eligible):
            writer.writerow([
                index,
                cell_id,
                observed[cell_id],
                alt_sum[cell_id],
                depth_sum[cell_id],
            ])

    with open(args.variant_map_output, "w", newline="", encoding="utf-8") as handle:
        writer = csv.writer(handle, delimiter="\t")
        writer.writerow(["sciterna_variant_index", "variant_id"])
        for index, variant_id in enumerate(variants):
            writer.writerow([index, variant_id])


if __name__ == "__main__":
    main()
