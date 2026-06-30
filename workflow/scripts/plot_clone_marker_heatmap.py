#!/usr/bin/env python3

import argparse
import csv
import os
import re
from collections import Counter, defaultdict

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap


def read_clone_summary(path):
    clones = []
    with open(path, newline="", encoding="utf-8") as handle:
        for row in csv.DictReader(handle, delimiter="\t"):
            row["n_cells"] = int(row["n_cells"])
            clones.append(row)
    clones.sort(key=lambda row: (-row["n_cells"], row["clone_id"]))
    return clones


def split_variants(value):
    return [item for item in str(value or "").split(";") if item]


def annotate_variants(variants, gene_gtf_path=None):
    if not gene_gtf_path:
        return {variant: "intergenic" for variant in variants}

    sites = []
    for variant in variants:
        chrom, pos, _change = variant.split(":", 2)
        sites.append((chrom.removeprefix("chr"), int(pos), variant))

    hits = {variant: [] for _chrom, _pos, variant in sites}
    with open(gene_gtf_path, encoding="utf-8") as handle:
        for row in csv.reader(handle, delimiter="\t"):
            if len(row) < 9:
                continue
            chrom = row[0].removeprefix("chr")
            try:
                start = int(row[3])
                end = int(row[4])
            except ValueError:
                continue
            match = re.search(r'gene_name "([^"]+)"', row[8])
            gene_name = match.group(1) if match else ""
            if not gene_name:
                continue
            for site_chrom, pos, variant in sites:
                if chrom == site_chrom and start <= pos <= end:
                    hits[variant].append(gene_name)

    labels = {}
    for variant in variants:
        genes = sorted(set(hits[variant]))
        labels[variant] = ",".join(genes) if genes else "intergenic"
    return labels


def read_assignments(path):
    clone_cells = Counter()
    clone_variant_cells = defaultdict(Counter)
    variant_cells = Counter()
    with open(path, newline="", encoding="utf-8") as handle:
        for row in csv.DictReader(handle, delimiter="\t"):
            clone = row["clone_id"]
            clone_cells[clone] += 1
            variants = split_variants(row.get("mutated_variants", ""))
            for variant in set(variants):
                clone_variant_cells[clone][variant] += 1
                variant_cells[variant] += 1
    return clone_cells, clone_variant_cells, variant_cells


def write_matrix(path, clones, variants, clone_cells, clone_variant_cells, variant_gene_map):
    os.makedirs(os.path.dirname(path), exist_ok=True)
    with open(path, "w", newline="", encoding="utf-8") as handle:
        writer = csv.writer(handle, delimiter="\t")
        writer.writerow(
            ["clone_id", "n_cells"]
            + [f"{variant} ({variant_gene_map.get(variant, 'intergenic')})" for variant in variants]
        )
        for clone in clones:
            clone_id = clone["clone_id"]
            n_cells = clone_cells.get(clone_id, int(clone["n_cells"]))
            values = []
            for variant in variants:
                values.append(clone_variant_cells[clone_id][variant] / n_cells if n_cells else 0.0)
            writer.writerow([clone_id, n_cells] + [f"{v:.6g}" for v in values])


def plot_heatmap(path, clones, variants, clone_cells, clone_variant_cells, title, variant_gene_map):
    matrix = []
    ylabels = []
    for clone in clones:
        clone_id = clone["clone_id"]
        n_cells = clone_cells.get(clone_id, int(clone["n_cells"]))
        ylabels.append(f"{clone_id} ({n_cells})")
        matrix.append([
            clone_variant_cells[clone_id][variant] / n_cells if n_cells else 0.0
            for variant in variants
        ])

    width = max(12, min(28, 0.34 * len(variants) + 5))
    height = max(7, min(18, 0.36 * len(clones) + 3))
    plt.rcParams.update({
        "font.size": 12,
        "axes.titlesize": 16,
        "axes.labelsize": 13,
        "xtick.labelsize": 10,
        "ytick.labelsize": 11,
    })
    fig, ax = plt.subplots(figsize=(width, height))
    fig.patch.set_facecolor("#FAFAF8")
    ax.set_facecolor("#FAFAF8")
    cmap = LinearSegmentedColormap.from_list(
        "clone_marker_fraction",
        ["#F4F1EA", "#2A9D8F", "#D1495B"],
    )
    image = ax.imshow(matrix, aspect="auto", interpolation="nearest", cmap=cmap, vmin=0, vmax=1)
    ax.set_title(title)
    ax.set_xlabel("Marker variants")
    ax.set_ylabel("Variant-defined clones")
    ax.set_yticks(range(len(ylabels)))
    ax.set_yticklabels(ylabels, fontsize=11)
    ax.set_xticks(range(len(variants)))
    ax.set_xticklabels(
        [f"{variant} ({variant_gene_map.get(variant, 'intergenic')})" for variant in variants],
        rotation=90,
        fontsize=9,
    )
    ax.set_xticks([x - 0.5 for x in range(1, len(variants))], minor=True)
    ax.set_yticks([y - 0.5 for y in range(1, len(clones))], minor=True)
    ax.grid(which="minor", color="white", linewidth=0.8)
    ax.tick_params(which="minor", bottom=False, left=False)
    for row_index, values in enumerate(matrix):
        for column_index, value in enumerate(values):
            if value >= 0.05:
                ax.text(
                    column_index,
                    row_index,
                    f"{value:.0%}",
                    ha="center",
                    va="center",
                    fontsize=8.5,
                    color="white" if value >= 0.65 else "#243238",
                )
    cbar = fig.colorbar(image, ax=ax, fraction=0.025, pad=0.015)
    cbar.set_label("Fraction of cells with marker")
    fig.tight_layout()
    os.makedirs(os.path.dirname(path), exist_ok=True)
    fig.savefig(path, dpi=220, facecolor=fig.get_facecolor())
    plt.close(fig)


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--clone-summary", required=True)
    parser.add_argument("--cell-assignment", required=True)
    parser.add_argument("--output-prefix", required=True)
    parser.add_argument("--top-clones", type=int, default=25)
    parser.add_argument("--top-markers", type=int, default=50)
    parser.add_argument("--include-clone-small", default="false")
    parser.add_argument("--include-reference", default="false")
    parser.add_argument("--include-unresolved", default="false")
    parser.add_argument("--clone-ids", default="")
    parser.add_argument("--gene-gtf", default="")
    args = parser.parse_args()

    include_small = str(args.include_clone_small).lower() in {"true", "1", "yes"}
    include_reference = str(args.include_reference).lower() in {"true", "1", "yes"}
    include_unresolved = str(args.include_unresolved).lower() in {"true", "1", "yes"}
    clone_summary = read_clone_summary(args.clone_summary)
    if not include_small:
        clone_summary = [
            row for row in clone_summary
            if row["clone_id"] not in {"clone_small", "clone_unresolved_small"}
            and row.get("clone_status") not in {"collapsed_small", "small", "unresolved_small_signature"}
        ]
    if not include_reference:
        clone_summary = [
            row for row in clone_summary
            if row["clone_id"] != "clone_ref" and row.get("clone_status") != "no_mutation_reference"
        ]
    if not include_unresolved:
        clone_summary = [
            row for row in clone_summary
            if row["clone_id"] not in {"clone_unresolved", "clone_unresolved_small"}
            and row.get("clone_status") not in {"unresolved_non_top_marker", "unresolved_small_signature"}
        ]
    requested_clone_ids = [item for item in str(args.clone_ids or "").split(",") if item]
    if requested_clone_ids:
        requested_set = set(requested_clone_ids)
        selected_clones = [row for row in clone_summary if row["clone_id"] in requested_set]
        selected_clones.sort(key=lambda row: requested_clone_ids.index(row["clone_id"]))
    else:
        selected_clones = clone_summary[:args.top_clones]
    selected_clone_ids = {row["clone_id"] for row in selected_clones}

    clone_cells, clone_variant_cells, variant_cells = read_assignments(args.cell_assignment)
    selected_variant_counts = Counter()
    for row in selected_clones:
        for variant in split_variants(row.get("top_marker_variants", "")):
            selected_variant_counts[variant] += int(row["n_cells"])
    if not selected_variant_counts:
        for clone_id in selected_clone_ids:
            selected_variant_counts.update(clone_variant_cells[clone_id])
    selected_variants = [
        variant for variant, _count in selected_variant_counts.most_common(args.top_markers)
    ]
    variant_gene_map = annotate_variants(selected_variants, args.gene_gtf or None)

    matrix_path = f"{args.output_prefix}.CloneMarkerFractionMatrix.tsv"
    png_path = f"{args.output_prefix}.CloneMarkerHeatmap.png"
    write_matrix(
        matrix_path,
        selected_clones,
        selected_variants,
        clone_cells,
        clone_variant_cells,
        variant_gene_map,
    )
    plot_heatmap(
        png_path,
        selected_clones,
        selected_variants,
        clone_cells,
        clone_variant_cells,
        title=f"Clone-marker heatmap: {len(selected_clones)} selected clones x {len(selected_variants)} markers",
        variant_gene_map=variant_gene_map,
    )
    print(matrix_path)
    print(png_path)


if __name__ == "__main__":
    main()
