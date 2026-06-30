#!/usr/bin/env python3

import argparse
import csv
import os
from collections import defaultdict


def read_map(path, index_column, value_column):
    values = {}
    with open(path, newline="", encoding="utf-8") as handle:
        for row in csv.DictReader(handle, delimiter="\t"):
            values[int(row[index_column])] = row[value_column]
    return values


def read_assignments(path):
    with open(path, encoding="utf-8") as handle:
        lines = [line.strip() for line in handle if line.strip()]
    if len(lines) < 2:
        raise SystemExit("SBMClone assignment output must contain two lines")
    return (
        [int(value) for value in lines[0].split(",")],
        [int(value) for value in lines[1].split(",")],
    )


def rank_markers(members, all_cells, mutated_cells_by_variant):
    member_set = set(members)
    outside = all_cells - member_set
    ranked = []
    for variant_id, mutated_cells in mutated_cells_by_variant.items():
        in_mutated = len(mutated_cells & member_set)
        out_mutated = len(mutated_cells & outside)
        in_fraction = in_mutated / len(member_set) if member_set else 0.0
        out_fraction = out_mutated / len(outside) if outside else 0.0
        difference = in_fraction - out_fraction
        ranked.append((
            difference,
            in_fraction,
            in_mutated,
            -out_fraction,
            variant_id,
        ))
    ranked.sort(reverse=True)
    defining = [
        variant_id
        for difference, in_fraction, in_mutated, _neg_out, variant_id in ranked
        if in_mutated >= 2 and in_fraction >= 0.2 and difference >= 0.1
    ][:20]
    supporting = [
        variant_id
        for difference, _in_fraction, in_mutated, _neg_out, variant_id
        in ranked
        if in_mutated >= 1 and difference > 0
    ][:20]
    return defining, supporting


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--assignment", required=True)
    parser.add_argument("--edges", required=True)
    parser.add_argument("--cell-map", required=True)
    parser.add_argument("--variant-map", required=True)
    parser.add_argument("--sample-id", required=True)
    parser.add_argument("--cell-output", required=True)
    parser.add_argument("--clone-output", required=True)
    parser.add_argument("--mutation-block-output", required=True)
    parser.add_argument("--min-clone-cells", type=int, default=10)
    args = parser.parse_args()

    cell_map = read_map(
        args.cell_map,
        "sbm_cell_index",
        "cell_id",
    )
    variant_map = read_map(
        args.variant_map,
        "sbm_variant_index",
        "variant_id",
    )
    cell_blocks, mutation_blocks = read_assignments(args.assignment)
    if len(cell_blocks) != len(cell_map):
        raise SystemExit(
            f"cell assignment length ({len(cell_blocks)}) "
            f"!= mapped cell count ({len(cell_map)})"
        )
    if len(mutation_blocks) != len(variant_map):
        raise SystemExit(
            f"mutation assignment length ({len(mutation_blocks)}) "
            f"!= mapped variant count ({len(variant_map)})"
        )

    mutated_by_cell = defaultdict(list)
    mutated_cells_by_variant = defaultdict(set)
    with open(args.edges, newline="", encoding="utf-8") as handle:
        for row in csv.reader(handle):
            if len(row) < 2:
                continue
            cell_id = cell_map[int(row[0])]
            variant_id = variant_map[int(row[1])]
            mutated_by_cell[cell_id].append(variant_id)
            mutated_cells_by_variant[variant_id].add(cell_id)

    clone_cells = defaultdict(list)
    cell_clone = {}
    for index, block in enumerate(cell_blocks):
        cell_id = cell_map[index]
        clone_id = f"sbm_clone_{block}"
        clone_cells[clone_id].append(cell_id)
        cell_clone[cell_id] = clone_id

    os.makedirs(os.path.dirname(args.cell_output), exist_ok=True)
    with open(args.cell_output, "w", newline="", encoding="utf-8") as handle:
        writer = csv.writer(handle, delimiter="\t")
        writer.writerow([
            "sample_id", "cell_id", "clone_id",
            "n_mutated_top_markers", "mutated_variants",
        ])
        for index in sorted(cell_map):
            cell_id = cell_map[index]
            variants = mutated_by_cell.get(cell_id, [])
            writer.writerow([
                args.sample_id,
                cell_id,
                cell_clone[cell_id],
                len(variants),
                ";".join(variants),
            ])

    all_cells = set(cell_map.values())
    with open(args.clone_output, "w", newline="", encoding="utf-8") as handle:
        writer = csv.writer(handle, delimiter="\t")
        writer.writerow([
            "sample_id", "clone_id", "n_cells", "top_marker_variants",
            "clone_status", "supporting_variants", "clone_method",
        ])
        for clone_id, members in sorted(
            clone_cells.items(),
            key=lambda item: (-len(item[1]), item[0]),
        ):
            defining, supporting = rank_markers(
                members,
                all_cells,
                mutated_cells_by_variant,
            )
            status = (
                "variant_defined"
                if len(members) >= args.min_clone_cells
                else "small_variant_defined"
            )
            writer.writerow([
                args.sample_id,
                clone_id,
                len(members),
                ";".join(defining),
                status,
                ";".join(supporting),
                "SBMClone",
            ])

    with open(
        args.mutation_block_output,
        "w",
        newline="",
        encoding="utf-8",
    ) as handle:
        writer = csv.writer(handle, delimiter="\t")
        writer.writerow([
            "sample_id", "variant_id", "sbm_mutation_block",
        ])
        for index, block in enumerate(mutation_blocks):
            writer.writerow([
                args.sample_id,
                variant_map[index],
                block,
            ])


if __name__ == "__main__":
    main()
