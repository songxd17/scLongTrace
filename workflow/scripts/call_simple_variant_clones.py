#!/usr/bin/env python3

import argparse
import csv
import gzip
import hashlib
import os
from collections import Counter, defaultdict


def open_text(path):
    return gzip.open(path, "rt") if path.endswith(".gz") else open(path, "r", encoding="utf-8")


def to_int(value, default=0):
    try:
        if value in ("", ".", None):
            return default
        return int(float(value))
    except ValueError:
        return default


def to_float(value, default=0.0):
    try:
        if value in ("", ".", None):
            return default
        return float(value)
    except ValueError:
        return default


def load_high_confidence_variants(path):
    allowed = set()
    ranking = {}
    with open(path, newline="", encoding="utf-8") as handle:
        for row in csv.DictReader(handle, delimiter="\t"):
            if row.get("somatic_status") != "PASS":
                continue
            vid = row["variant_id"]
            allowed.add(vid)
            ranking[vid] = (
                1 if to_float(row.get("tissue_vaf")) > 0 else 0,
                to_int(row.get("support_cell_count")),
                to_int(row.get("total_alt_count")),
                to_float(row.get("VAF")),
            )
    return allowed, ranking


def read_cells(path):
    cells = set()
    if not path:
        return cells
    with open_text(path) as handle:
        for line in handle:
            cell = line.strip()
            if cell:
                cells.add(cell)
    return cells


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--variant-cell-long", required=True)
    parser.add_argument("--high-confidence-variants", required=True)
    parser.add_argument("--cell-output", required=True)
    parser.add_argument("--clone-output", required=True)
    parser.add_argument("--all-cells", default="")
    parser.add_argument("--top-variant-markers", type=int, default=200)
    parser.add_argument("--min-clone-cells", type=int, default=20)
    parser.add_argument("--collapse-small-clones", default="true")
    args = parser.parse_args()

    allowed_variants, variant_rank = load_high_confidence_variants(args.high_confidence_variants)
    cell_variants = defaultdict(set)
    all_cells = read_cells(args.all_cells)
    marker_counts = Counter()
    sample_id = ""
    with open_text(args.variant_cell_long) as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        for row in reader:
            sample_id = row["sample_id"]
            all_cells.add(row["cell_id"])
            if row["variant_id"] not in allowed_variants:
                continue
            if row["binary"] == "1":
                cell_variants[row["cell_id"]].add(row["variant_id"])
                marker_counts[row["variant_id"]] += 1

    ranked_variants = sorted(
        marker_counts,
        key=lambda v: (
            variant_rank.get(v, (0, 0, 0, 0.0))[0],
            variant_rank.get(v, (0, 0, 0, 0.0))[1],
            variant_rank.get(v, (0, 0, 0, 0.0))[2],
            variant_rank.get(v, (0, 0, 0, 0.0))[3],
            marker_counts[v],
            v,
        ),
        reverse=True,
    )
    top_markers = ranked_variants[:args.top_variant_markers]
    top_marker_set = set(top_markers)
    clone_to_cells = defaultdict(list)
    clone_defining_markers = {}
    cell_rows = []
    for cell_id in sorted(all_cells):
        variants = cell_variants.get(cell_id, set())
        signature_bits = ["1" if marker in variants else "0" for marker in top_markers]
        signature = "".join(signature_bits)
        n_top_markers = signature.count("1")
        if not variants:
            clone_id = "clone_ref"
        elif n_top_markers == 0:
            clone_id = "clone_unresolved"
        else:
            clone_id = f"clone_{hashlib.md5(signature.encode()).hexdigest()[:8]}"
            clone_defining_markers[clone_id] = [
                marker for marker, bit in zip(top_markers, signature_bits) if bit == "1"
            ]
        clone_to_cells[clone_id].append(cell_id)
        cell_rows.append([sample_id, cell_id, clone_id, n_top_markers, ";".join(sorted(variants))])

    small_clone_map = {}
    collapse_small = str(args.collapse_small_clones).lower() in {"true", "1", "yes"}
    for clone_id, cells in clone_to_cells.items():
        if collapse_small and clone_id.startswith("clone_") and clone_id not in {"clone_ref", "clone_unresolved"} and len(cells) < args.min_clone_cells:
            small_clone_map[clone_id] = "clone_unresolved_small"

    os.makedirs(os.path.dirname(args.cell_output), exist_ok=True)
    with open(args.cell_output, "w", newline="", encoding="utf-8") as handle:
        writer = csv.writer(handle, delimiter="\t")
        writer.writerow(["sample_id", "cell_id", "clone_id", "n_mutated_top_markers", "mutated_variants"])
        for sample, cell, clone, n_markers, variants in cell_rows:
            writer.writerow([sample, cell, small_clone_map.get(clone, clone), n_markers, variants])

    final_clone_cells = defaultdict(list)
    final_clone_variants = defaultdict(Counter)
    final_clone_defining_markers = defaultdict(Counter)
    for sample, cell, clone, _n, variants in cell_rows:
        final_clone = small_clone_map.get(clone, clone)
        final_clone_cells[final_clone].append(cell)
        for marker in clone_defining_markers.get(clone, []):
            final_clone_defining_markers[final_clone][marker] += 1
        for variant in variants.split(";"):
            if variant:
                final_clone_variants[final_clone][variant] += 1

    with open(args.clone_output, "w", newline="", encoding="utf-8") as handle:
        writer = csv.writer(handle, delimiter="\t")
        writer.writerow(["sample_id", "clone_id", "n_cells", "top_marker_variants", "clone_status", "supporting_variants"])
        for clone_id, cells in sorted(final_clone_cells.items(), key=lambda x: (-len(x[1]), x[0])):
            defining_markers = [v for v, _ in final_clone_defining_markers[clone_id].most_common(20)]
            supporting_variants = [v for v, _ in final_clone_variants[clone_id].most_common(20)]
            if clone_id == "clone_ref":
                status = "no_mutation_reference"
                defining_markers = []
                supporting_variants = []
            elif clone_id == "clone_unresolved":
                status = "unresolved_non_top_marker"
                defining_markers = []
            elif clone_id == "clone_unresolved_small":
                status = "unresolved_small_signature"
                defining_markers = []
                supporting_variants = []
            elif len(cells) < args.min_clone_cells:
                status = "small_variant_defined"
            else:
                status = "variant_defined"
            writer.writerow([sample_id, clone_id, len(cells), ";".join(defining_markers), status, ";".join(supporting_variants)])


if __name__ == "__main__":
    main()
