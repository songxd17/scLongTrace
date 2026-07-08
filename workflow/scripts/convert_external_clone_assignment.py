#!/usr/bin/env python3

import argparse
import csv
import os
from collections import defaultdict


def read_cells(path):
    with open(path, newline="", encoding="utf-8") as handle:
        return [
            row["cell_id"]
            for row in csv.DictReader(handle, delimiter="\t")
        ]


def read_labels(path):
    with open(path, encoding="utf-8") as handle:
        return [line.strip() for line in handle if line.strip()]


def read_binary(path):
    with open(path, newline="", encoding="utf-8") as handle:
        reader = csv.reader(handle, delimiter="\t")
        header = next(reader)
        cells = header[1:]
        mutated = defaultdict(set)
        for row in reader:
            if not row:
                continue
            for index, value in enumerate(row[1:]):
                if value == "1":
                    mutated[row[0]].add(cells[index])
    return set(cells), mutated


def rank_markers(members, all_cells, mutated_cells):
    member_set = set(members)
    outside = all_cells - member_set
    ranked = []
    for variant_id, carriers in mutated_cells.items():
        inside_count = len(carriers & member_set)
        outside_count = len(carriers & outside)
        inside_rate = inside_count / len(member_set) if member_set else 0
        outside_rate = outside_count / len(outside) if outside else 0
        ranked.append((
            inside_rate - outside_rate,
            inside_rate,
            inside_count,
            variant_id,
        ))
    ranked.sort(reverse=True)
    defining = [
        variant
        for difference, rate, count, variant in ranked
        if count >= 2 and rate >= 0.2 and difference >= 0.1
    ][:20]
    supporting = [
        variant for difference, _rate, count, variant in ranked
        if count >= 1 and difference > 0
    ][:20]
    return defining, supporting


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--assignment", required=True)
    parser.add_argument("--cells", required=True)
    parser.add_argument("--binary-matrix", required=True)
    parser.add_argument("--sample-id", required=True)
    parser.add_argument("--method", required=True)
    parser.add_argument("--clone-prefix", required=True)
    parser.add_argument("--cell-output", required=True)
    parser.add_argument("--clone-output", required=True)
    parser.add_argument("--min-clone-cells", type=int, default=20)
    args = parser.parse_args()

    cells = read_cells(args.cells)
    labels = read_labels(args.assignment)
    if len(cells) != len(labels):
        raise SystemExit(
            f"assignment length ({len(labels)}) != cell count ({len(cells)})"
        )
    matrix_cells, mutated_cells = read_binary(args.binary_matrix)
    clone_members = defaultdict(list)
    cell_variants = defaultdict(list)
    for variant_id, carriers in mutated_cells.items():
        for cell in carriers:
            cell_variants[cell].append(variant_id)
    cell_clones = {}
    for cell, label in zip(cells, labels):
        clone_id = f"{args.clone_prefix}_{label}"
        clone_members[clone_id].append(cell)
        cell_clones[cell] = clone_id

    os.makedirs(os.path.dirname(args.cell_output), exist_ok=True)
    with open(args.cell_output, "w", newline="", encoding="utf-8") as handle:
        writer = csv.writer(handle, delimiter="\t")
        writer.writerow([
            "sample_id", "cell_id", "clone_id",
            "n_mutated_top_markers", "mutated_variants",
        ])
        for cell in cells:
            variants = sorted(cell_variants[cell])
            writer.writerow([
                args.sample_id, cell, cell_clones[cell],
                len(variants), ";".join(variants),
            ])

    with open(args.clone_output, "w", newline="", encoding="utf-8") as handle:
        writer = csv.writer(handle, delimiter="\t")
        writer.writerow([
            "sample_id", "clone_id", "n_cells", "top_marker_variants",
            "clone_status", "supporting_variants", "clone_method",
        ])
        for clone_id, members in sorted(
            clone_members.items(), key=lambda item: (-len(item[1]), item[0])
        ):
            defining, supporting = rank_markers(
                members, matrix_cells, mutated_cells
            )
            status = (
                "variant_defined"
                if len(members) >= args.min_clone_cells
                else "small_variant_defined"
            )
            writer.writerow([
                args.sample_id, clone_id, len(members), ";".join(defining),
                status, ";".join(supporting), args.method,
            ])


if __name__ == "__main__":
    main()
