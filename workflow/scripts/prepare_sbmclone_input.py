#!/usr/bin/env python3

import argparse
import csv
import os
from collections import Counter


MISSING = {"", ".", "3", "NA", "NaN", "nan"}


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--binary-matrix", required=True)
    parser.add_argument("--edge-output", required=True)
    parser.add_argument("--cell-map-output", required=True)
    parser.add_argument("--variant-map-output", required=True)
    parser.add_argument("--min-mutations-per-cell", type=int, default=1)
    parser.add_argument("--min-cells-per-variant", type=int, default=2)
    args = parser.parse_args()

    with open(args.binary_matrix, newline="", encoding="utf-8") as handle:
        reader = csv.reader(handle, delimiter="\t")
        header = next(reader)
        cells = header[1:]
        variants = []
        raw_edges = []
        cell_mutations = Counter()
        variant_cells = Counter()
        for variant_index, row in enumerate(reader):
            if not row:
                continue
            variant_id = row[0]
            variants.append(variant_id)
            for cell_index, value in enumerate(row[1:]):
                if value in MISSING or value != "1":
                    continue
                raw_edges.append((cell_index, variant_index))
                cell_mutations[cell_index] += 1
                variant_cells[variant_index] += 1

    retained_cells = set(cell_mutations)
    retained_variants = set(variant_cells)
    while True:
        filtered_edges = [
            (cell_index, variant_index)
            for cell_index, variant_index in raw_edges
            if cell_index in retained_cells and variant_index in retained_variants
        ]
        current_cell_mutations = Counter(
            cell_index for cell_index, _variant_index in filtered_edges
        )
        current_variant_cells = Counter(
            variant_index for _cell_index, variant_index in filtered_edges
        )
        next_cells = {
            index for index, count in current_cell_mutations.items()
            if count >= args.min_mutations_per_cell
        }
        next_variants = {
            index for index, count in current_variant_cells.items()
            if count >= args.min_cells_per_variant
        }
        if next_cells == retained_cells and next_variants == retained_variants:
            break
        retained_cells = next_cells
        retained_variants = next_variants

    filtered_edges = [
        (cell_index, variant_index)
        for cell_index, variant_index in raw_edges
        if cell_index in retained_cells and variant_index in retained_variants
    ]
    cells_with_edges = {cell_index for cell_index, _variant_index in filtered_edges}
    variants_with_edges = {variant_index for _cell_index, variant_index in filtered_edges}
    retained_cell_order = sorted(cells_with_edges)
    retained_variant_order = sorted(variants_with_edges)
    cell_reindex = {
        old_index: new_index
        for new_index, old_index in enumerate(retained_cell_order)
    }
    variant_reindex = {
        old_index: new_index
        for new_index, old_index in enumerate(retained_variant_order)
    }

    if not filtered_edges:
        raise SystemExit("no mutation edges remain for SBMClone")
    os.makedirs(os.path.dirname(args.edge_output), exist_ok=True)
    with open(args.edge_output, "w", newline="", encoding="utf-8") as handle:
        writer = csv.writer(handle)
        for cell_index, variant_index in filtered_edges:
            writer.writerow([
                cell_reindex[cell_index],
                variant_reindex[variant_index],
            ])

    with open(args.cell_map_output, "w", newline="", encoding="utf-8") as handle:
        writer = csv.writer(handle, delimiter="\t")
        writer.writerow(["sbm_cell_index", "cell_id"])
        for old_index in retained_cell_order:
            writer.writerow([cell_reindex[old_index], cells[old_index]])

    with open(args.variant_map_output, "w", newline="", encoding="utf-8") as handle:
        writer = csv.writer(handle, delimiter="\t")
        writer.writerow(["sbm_variant_index", "variant_id"])
        for old_index in retained_variant_order:
            writer.writerow([variant_reindex[old_index], variants[old_index]])


if __name__ == "__main__":
    main()
