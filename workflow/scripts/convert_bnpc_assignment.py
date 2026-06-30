#!/usr/bin/env python3

import argparse
import csv
import os
from collections import defaultdict


MISSING = {"", ".", "3", "NA", "NaN", "nan"}


def read_binary_matrix(path):
    with open(path, newline="", encoding="utf-8") as handle:
        reader = csv.reader(handle, delimiter="\t")
        header = next(reader)
        cells = header[1:]
        mutated_by_cell = defaultdict(list)
        mutated_cells_by_variant = {}
        observed_cells_by_variant = {}
        for row in reader:
            if not row:
                continue
            variant_id = row[0]
            mutated = set()
            observed = set()
            for cell_id, value in zip(cells, row[1:]):
                if value in MISSING:
                    continue
                observed.add(cell_id)
                if value == "1":
                    mutated.add(cell_id)
                    mutated_by_cell[cell_id].append(variant_id)
            mutated_cells_by_variant[variant_id] = mutated
            observed_cells_by_variant[variant_id] = observed
    return cells, mutated_by_cell, mutated_cells_by_variant, observed_cells_by_variant


def read_assignment(path, estimator):
    preferred = None
    fallback = None
    with open(path, newline="", encoding="utf-8") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        for row in reader:
            assignment = row.get("Assignment", "").strip()
            if not assignment:
                continue
            fallback = assignment
            row_estimator = row.get("estimator", row.get("Estimation", ""))
            row_chain = row.get("chain", row.get("Chain", ""))
            if row_estimator == estimator and row_chain in ("mean", "0", "00"):
                preferred = assignment
                break
            if row_estimator == estimator:
                preferred = assignment
    assignment = preferred or fallback
    if not assignment:
        raise SystemExit(f"no assignment found in {path}")
    return assignment.split()


def rank_clone_markers(
    members,
    all_cells,
    mutated_cells_by_variant,
    observed_cells_by_variant,
):
    member_set = set(members)
    outside = all_cells - member_set
    ranked = []
    for variant_id, mutated_cells in mutated_cells_by_variant.items():
        observed_cells = observed_cells_by_variant[variant_id]
        in_observed = len(observed_cells & member_set)
        out_observed = len(observed_cells & outside)
        in_mutated = len(mutated_cells & member_set)
        out_mutated = len(mutated_cells & outside)
        in_fraction = in_mutated / in_observed if in_observed else 0.0
        out_fraction = out_mutated / out_observed if out_observed else 0.0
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
    supporting = [variant_id for _diff, _in_frac, _in_mut, _out, variant_id in ranked[:20]]
    return defining, supporting


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--assignment", required=True)
    parser.add_argument("--binary-matrix", required=True)
    parser.add_argument("--variant-summary", required=True)
    parser.add_argument("--sample-id", required=True)
    parser.add_argument("--cell-output", required=True)
    parser.add_argument("--clone-output", required=True)
    parser.add_argument("--estimator", default="posterior")
    parser.add_argument("--min-clone-cells", type=int, default=20)
    parser.add_argument("--collapse-small-clones", default="false")
    args = parser.parse_args()

    (
        cells,
        mutated_by_cell,
        mutated_cells_by_variant,
        observed_cells_by_variant,
    ) = read_binary_matrix(args.binary_matrix)
    assignments = read_assignment(args.assignment, args.estimator)
    if len(assignments) != len(cells):
        raise SystemExit(
            f"assignment length ({len(assignments)}) != cell count ({len(cells)})"
        )

    raw_clone_cells = defaultdict(list)
    for cell_id, raw_clone in zip(cells, assignments):
        raw_clone_cells[f"bnpc_clone_{raw_clone}"].append(cell_id)

    collapse_small = str(args.collapse_small_clones).lower() in {
        "true", "1", "yes"
    }
    small_clone_map = {}
    if collapse_small:
        small_clone_map = {
            clone_id: "bnpc_unresolved_small"
            for clone_id, members in raw_clone_cells.items()
            if len(members) < args.min_clone_cells
        }

    final_clone_cells = defaultdict(list)
    cell_clone = {}
    for clone_id, members in raw_clone_cells.items():
        final_clone = small_clone_map.get(clone_id, clone_id)
        final_clone_cells[final_clone].extend(members)
        for cell_id in members:
            cell_clone[cell_id] = final_clone

    os.makedirs(os.path.dirname(args.cell_output), exist_ok=True)
    with open(args.cell_output, "w", newline="", encoding="utf-8") as handle:
        writer = csv.writer(handle, delimiter="\t")
        writer.writerow([
            "sample_id", "cell_id", "clone_id",
            "n_mutated_top_markers", "mutated_variants",
        ])
        for cell_id in cells:
            variants = mutated_by_cell.get(cell_id, [])
            writer.writerow([
                args.sample_id,
                cell_id,
                cell_clone[cell_id],
                len(variants),
                ";".join(variants),
            ])

    all_cell_set = set(cells)
    with open(args.clone_output, "w", newline="", encoding="utf-8") as handle:
        writer = csv.writer(handle, delimiter="\t")
        writer.writerow([
            "sample_id", "clone_id", "n_cells", "top_marker_variants",
            "clone_status", "supporting_variants", "clone_method",
        ])
        for clone_id, members in sorted(
            final_clone_cells.items(),
            key=lambda item: (-len(item[1]), item[0]),
        ):
            defining, supporting = rank_clone_markers(
                members,
                all_cell_set,
                mutated_cells_by_variant,
                observed_cells_by_variant,
            )
            if clone_id == "bnpc_unresolved_small":
                status = "unresolved_small_signature"
            elif len(members) < args.min_clone_cells:
                status = "small_variant_defined"
            else:
                status = "variant_defined"
            writer.writerow([
                args.sample_id,
                clone_id,
                len(members),
                ";".join(defining),
                status,
                ";".join(supporting),
                "BnpC",
            ])


if __name__ == "__main__":
    main()
