#!/usr/bin/env python3

import argparse
import csv
import glob
import os
import re


def read_tokens(path):
    with open(path, encoding="utf-8") as handle:
        return [
            token
            for token in re.split(r"[\s,]+", handle.read().strip())
            if token
        ]


def latest_round_file(raw_dir, subdir, prefix):
    paths = glob.glob(os.path.join(raw_dir, subdir, f"{prefix}_*r*.txt"))
    if not paths:
        raise SystemExit(f"SCITE-RNA output is missing: {subdir}/{prefix}_*r*.txt")

    def key(path):
        match = re.search(r"_(\d+)r", os.path.basename(path))
        return int(match.group(1)) if match else -1

    return max(paths, key=key)


def read_map(path, index_field, value_field):
    values = {}
    with open(path, newline="", encoding="utf-8") as handle:
        for row in csv.DictReader(handle, delimiter="\t"):
            values[int(row[index_field])] = row[value_field]
    return values


def quote_newick(value):
    return "'" + str(value).replace("'", "''") + "'"


def build_newick(parent_vector, cell_ids):
    children = {index: [] for index in range(len(parent_vector))}
    roots = []
    for child, parent in enumerate(parent_vector):
        if parent < 0:
            roots.append(child)
        else:
            children.setdefault(parent, []).append(child)
    if len(roots) != 1:
        raise SystemExit(f"expected one SCITE-RNA tree root, found {len(roots)}")

    def render(node):
        node_children = children.get(node, [])
        if not node_children:
            return quote_newick(cell_ids.get(node, f"node_{node}"))
        return "(" + ",".join(render(child) for child in node_children) + f")node_{node}"

    return render(roots[0]) + ";\n"


def main():
    parser = argparse.ArgumentParser(
        description="Convert SCITE-RNA native outputs to stable scLongTrace tables."
    )
    parser.add_argument("--raw-dir", required=True)
    parser.add_argument("--cell-map", required=True)
    parser.add_argument("--variant-map", required=True)
    parser.add_argument("--sample-id", required=True)
    parser.add_argument("--edges-output", required=True)
    parser.add_argument("--newick-output", required=True)
    parser.add_argument("--mutation-output", required=True)
    parser.add_argument("--summary-output", required=True)
    args = parser.parse_args()

    cells = read_map(
        args.cell_map,
        "sciterna_cell_index",
        "cell_id",
    )
    variants = read_map(
        args.variant_map,
        "sciterna_variant_index",
        "variant_id",
    )
    parent_path = latest_round_file(
        args.raw_dir,
        "sciterna_parent_vec",
        "sciterna_parent_vec",
    )
    parent_vector = [int(value) for value in read_tokens(parent_path)]
    expected_nodes = 2 * len(cells) - 1
    if len(parent_vector) != expected_nodes:
        raise SystemExit(
            f"parent vector has {len(parent_vector)} nodes; expected {expected_nodes}"
        )

    selected_path = os.path.join(args.raw_dir, "selected.txt")
    selected = [int(value) for value in read_tokens(selected_path)]
    mutation_location_path = latest_round_file(
        args.raw_dir,
        "sciterna_mutation_location",
        "sciterna_mutation_location",
    )
    mutation_locations = [
        int(value) for value in read_tokens(mutation_location_path)
    ]
    if len(mutation_locations) != len(selected):
        raise SystemExit(
            "SCITE-RNA selected variants and mutation locations have different lengths"
        )

    inferred_type_path = latest_round_file(
        args.raw_dir,
        "sciterna_inferred_mut_types",
        "sciterna_inferred_mut_types",
    )
    mutation_types = read_tokens(inferred_type_path)
    split = len(mutation_types) // 2
    gt1 = mutation_types[:split]
    gt2 = mutation_types[split:]

    for path in (
        args.edges_output,
        args.newick_output,
        args.mutation_output,
        args.summary_output,
    ):
        os.makedirs(os.path.dirname(path), exist_ok=True)

    with open(args.edges_output, "w", newline="", encoding="utf-8") as handle:
        writer = csv.writer(handle, delimiter="\t")
        writer.writerow([
            "sample_id",
            "child_node",
            "parent_node",
            "node_type",
            "cell_id",
        ])
        for child, parent in enumerate(parent_vector):
            writer.writerow([
                args.sample_id,
                child,
                parent if parent >= 0 else "ROOT",
                "cell" if child in cells else "internal",
                cells.get(child, ""),
            ])

    with open(args.newick_output, "w", encoding="utf-8") as handle:
        handle.write(build_newick(parent_vector, cells))

    with open(args.mutation_output, "w", newline="", encoding="utf-8") as handle:
        writer = csv.writer(handle, delimiter="\t")
        writer.writerow([
            "sample_id",
            "selected_order",
            "sciterna_variant_index",
            "variant_id",
            "mutation_node",
            "ancestral_genotype",
            "derived_genotype",
        ])
        for order, (variant_index, node) in enumerate(
            zip(selected, mutation_locations)
        ):
            writer.writerow([
                args.sample_id,
                order,
                variant_index,
                variants.get(variant_index, f"variant_{variant_index}"),
                node,
                gt1[order] if order < len(gt1) else "",
                gt2[order] if order < len(gt2) else "",
            ])

    root_count = sum(parent < 0 for parent in parent_vector)
    with open(args.summary_output, "w", newline="", encoding="utf-8") as handle:
        writer = csv.writer(handle, delimiter="\t")
        writer.writerow([
            "sample_id",
            "n_cells",
            "n_input_variants",
            "n_selected_variants",
            "n_tree_nodes",
            "n_roots",
            "parent_vector_file",
        ])
        writer.writerow([
            args.sample_id,
            len(cells),
            len(variants),
            len(selected),
            len(parent_vector),
            root_count,
            parent_path,
        ])


if __name__ == "__main__":
    main()
