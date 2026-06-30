#!/usr/bin/env python3

import argparse
import csv
import math
import os
import re
from collections import Counter, defaultdict

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap
import numpy as np
import pandas as pd


def write_status(args, status, detail, n_rows=0, n_selected=0):
    status_path = os.path.splitext(args.output)[0] + ".status.tsv"
    os.makedirs(os.path.dirname(args.output), exist_ok=True)
    with open(status_path, "w", newline="", encoding="utf-8") as handle:
        writer = csv.writer(handle, delimiter="\t")
        writer.writerow(
            ["sample_label", "transcript_id", "status", "detail", "n_tested_clone_rows", "n_selected_clones"]
        )
        writer.writerow([args.sample_label, args.transcript_id, status, detail, n_rows, n_selected])


def write_placeholder(args, status, detail, n_rows=0):
    fig, ax = plt.subplots(figsize=(12, 6.5))
    fig.patch.set_facecolor("#FAFAF8")
    ax.set_facecolor("#FAFAF8")
    ax.axis("off")
    ax.text(
        0.04,
        0.83,
        f"{args.transcript_id}",
        transform=ax.transAxes,
        fontsize=22,
        fontweight="bold",
        color="#263238",
    )
    ax.text(
        0.04,
        0.70,
        args.sample_label,
        transform=ax.transAxes,
        fontsize=13,
        color="#50595E",
    )
    ax.text(
        0.04,
        0.48,
        status,
        transform=ax.transAxes,
        fontsize=18,
        fontweight="bold",
        color="#A33F4B",
    )
    ax.text(
        0.04,
        0.34,
        detail,
        transform=ax.transAxes,
        fontsize=12,
        color="#50595E",
        wrap=True,
    )
    os.makedirs(os.path.dirname(args.output), exist_ok=True)
    fig.savefig(args.output, dpi=220, bbox_inches="tight", facecolor=fig.get_facecolor())
    plt.close(fig)
    write_status(args, status, detail, n_rows=n_rows)


def split_variants(value):
    if value is None or (isinstance(value, float) and math.isnan(value)):
        return []
    missing_tokens = {"", "na", "nan", "none", "."}
    return [
        item
        for item in str(value).split(";")
        if item.strip().lower() not in missing_tokens and item.count(":") >= 2
    ]


def annotate_variants(variants, gene_gtf_path):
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
    with open(path, newline="", encoding="utf-8") as handle:
        for row in csv.DictReader(handle, delimiter="\t"):
            clone = row["clone_id"]
            clone_cells[clone] += 1
            variants = split_variants(row.get("mutated_variants", ""))
            for variant in set(variants):
                clone_variant_cells[clone][variant] += 1
    return clone_cells, clone_variant_cells


def short_clone(value):
    return str(value).replace("clone_", "")


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--traceable", required=True)
    parser.add_argument("--clone-celltype-summary", required=True)
    parser.add_argument("--cell-assignment", required=True)
    parser.add_argument("--transcript-id", required=True)
    parser.add_argument("--gene-gtf", required=True)
    parser.add_argument("--output", required=True)
    parser.add_argument("--sample-label", required=True)
    parser.add_argument("--fdr-max", type=float, default=0.05)
    parser.add_argument("--min-positive-cells", type=int, default=5)
    parser.add_argument("--max-clones", type=int, default=10)
    parser.add_argument("--top-markers", type=int, default=40)
    args = parser.parse_args()

    traceable = pd.read_csv(args.traceable, sep="\t")
    summary = pd.read_csv(args.clone_celltype_summary, sep="\t")

    subset = traceable.loc[traceable["transcript_id"] == args.transcript_id].copy()
    if subset.empty:
        write_placeholder(
            args,
            "Isoform not detected or not testable",
            "No clone-enrichment row was available for this transcript in this sample.",
        )
        return

    for column in [
        "n_isoform_pos_cells",
        "n_clone_cells",
        "n_isoform_pos_in_clone",
        "clone_cancer_fraction",
        "enrichment_OR",
        "p_value",
        "FDR",
    ]:
        subset[column] = pd.to_numeric(subset[column], errors="coerce")

    tested_rows = len(subset)
    expressed_subset = subset.loc[
        subset["n_isoform_pos_in_clone"] >= args.min_positive_cells
    ].copy()
    if expressed_subset.empty:
        subset = subset.loc[subset["n_isoform_pos_in_clone"] > 0].copy()
        minimum_note = "using at least one positive cell"
    else:
        subset = expressed_subset
        minimum_note = f"using at least {args.min_positive_cells} positive cell(s)"
    if subset.empty:
        write_placeholder(
            args,
            "No isoform-positive clone",
            "The transcript was tested, but no SBMClone clone contained a positive cell.",
            n_rows=tested_rows,
        )
        return
    subset["is_fdr_significant"] = subset["FDR"] <= args.fdr_max
    n_significant = int(subset["is_fdr_significant"].sum())
    selection_note = (
        f"Showing clones that express the isoform ({minimum_note}); "
        f"{n_significant}/{len(subset)} pass FDR<={args.fdr_max}."
    )
    selection_status = "isoform_expressing_clones"

    subset = subset.sort_values(
        ["n_isoform_pos_in_clone", "clone_cancer_fraction", "enrichment_OR"],
        ascending=[False, False, False],
    ).head(args.max_clones).reset_index(drop=True)
    subset["outside_clone"] = subset["n_isoform_pos_cells"] - subset["n_isoform_pos_in_clone"]
    subset["log2_OR"] = np.log2(subset["enrichment_OR"].replace(0, np.nan))

    summary = summary.rename(columns={"clone_id": "top_clone"})
    subset = subset.merge(
        summary[["top_clone", "n_cells", "n_cancer_cells", "cancer_fraction", "top_cell_type"]],
        on="top_clone",
        how="left",
    )
    subset["cancer_fraction"] = pd.to_numeric(subset["cancer_fraction"], errors="coerce")
    subset["panel_label"] = [
        (
            f"{short_clone(clone)} | "
            f"{frac:.1%} PAAD{' *' if significant else ''}"
            if not pd.isna(frac)
            else f"{short_clone(clone)} | cancer NA{' *' if significant else ''}"
        )
        for clone, frac, significant in zip(
            subset["top_clone"],
            subset["clone_cancer_fraction"],
            subset["is_fdr_significant"],
        )
    ]

    selected_variants = []
    variant_weight = Counter()
    for row in subset.itertuples():
        for variant in split_variants(row.top_marker_variants):
            variant_weight[variant] += int(row.n_isoform_pos_in_clone)
    selected_variants = [variant for variant, _ in variant_weight.most_common(args.top_markers)]
    if not selected_variants:
        write_placeholder(
            args,
            "No marker variants available",
            "Isoform-positive clones were found, but no clone marker variants were available for the combined heatmap.",
            n_rows=tested_rows,
        )
        return
    variant_gene_map = annotate_variants(selected_variants, args.gene_gtf)

    clone_cells, clone_variant_cells = read_assignments(args.cell_assignment)
    heatmap = []
    for row in subset.itertuples():
        clone_id = row.top_clone
        n_cells = clone_cells.get(clone_id, int(row.n_clone_cells))
        heatmap.append([
            clone_variant_cells[clone_id][variant] / n_cells if n_cells else 0.0
            for variant in selected_variants
        ])

    plt.rcParams.update({
        "font.size": 12,
        "axes.titlesize": 15,
        "axes.labelsize": 13,
        "xtick.labelsize": 10,
        "ytick.labelsize": 11,
        "legend.fontsize": 11,
    })
    fig = plt.figure(figsize=(max(18, 0.48 * len(selected_variants) + 9), max(13, 0.72 * len(subset) + 8)))
    fig.patch.set_facecolor("#FAFAF8")
    grid = fig.add_gridspec(
        2,
        2,
        height_ratios=[1.0, 1.55],
        width_ratios=[1.3, 0.85],
        hspace=0.25,
        wspace=0.15,
    )
    ax_a = fig.add_subplot(grid[0, 0])
    ax_b = fig.add_subplot(grid[0, 1])
    ax_c = fig.add_subplot(grid[1, :])

    for ax in [ax_a, ax_b, ax_c]:
        ax.set_facecolor("#FAFAF8")
        ax.spines[["top", "right"]].set_visible(False)

    y = np.arange(len(subset))
    bar_colors = [
        "#9C9C9C" if pd.isna(value) else "#D1495B" if value >= 0.5 else "#2F6B9A"
        for value in subset["clone_cancer_fraction"]
    ]
    ax_a.barh(y, subset["outside_clone"], color="#D5DADF", label="Positive cells outside clone")
    ax_a.barh(
        y,
        subset["n_isoform_pos_in_clone"],
        left=subset["outside_clone"],
        color=bar_colors,
        label="Positive cells in clone",
    )
    ax_a.set_yticks(y)
    ax_a.set_yticklabels(subset["panel_label"], fontsize=12)
    ax_a.invert_yaxis()
    ax_a.set_xlabel(f"{args.transcript_id} positive cells")
    ax_a.set_title("A  Isoform-positive cells by clone", loc="left", fontweight="bold")
    ax_a.grid(axis="x", color="#D9DDD9", linewidth=0.7)
    for yi, row in enumerate(subset.itertuples()):
        ax_a.text(
            row.n_isoform_pos_cells + max(subset["n_isoform_pos_cells"]) * 0.01,
            yi,
            f"{int(row.n_isoform_pos_in_clone)}/{int(row.n_isoform_pos_cells)}",
            va="center",
            fontsize=11,
            color="#394046",
        )
    ax_a.legend(frameon=False, loc="lower right", fontsize=11)

    cancer_values = subset["clone_cancer_fraction"].fillna(0.0)
    ax_b.barh(y, cancer_values, color=bar_colors, height=0.68)
    ax_b.set_yticks(y)
    ax_b.set_yticklabels([""] * len(subset))
    ax_b.invert_yaxis()
    ax_b.set_xlim(0, 1)
    ax_b.set_xlabel("Cancer cell fraction within clone")
    ax_b.set_title("B  Cancer enrichment of traced clones", loc="left", fontweight="bold")
    ax_b.grid(axis="x", color="#D9DDD9", linewidth=0.7)
    for yi, row in enumerate(subset.itertuples()):
        cancer_text = (
            "cancer NA"
            if pd.isna(row.clone_cancer_fraction)
            else f"{row.clone_cancer_fraction:.1%}"
        )
        ax_b.text(
            min(
                (0.02 if pd.isna(row.clone_cancer_fraction) else float(row.clone_cancer_fraction) + 0.02),
                0.98,
            ),
            yi,
            f"{cancer_text} | n={int(row.n_clone_cells)}",
            va="center",
            fontsize=11,
            color="#394046",
        )

    cmap = LinearSegmentedColormap.from_list(
        "clone_marker_fraction",
        ["#F4F1EA", "#2A9D8F", "#D1495B"],
    )
    image = ax_c.imshow(heatmap, aspect="auto", interpolation="nearest", cmap=cmap, vmin=0, vmax=1)
    ax_c.set_yticks(range(len(subset)))
    ax_c.set_yticklabels(
        [f"{row.top_clone} ({int(row.n_clone_cells)})" for row in subset.itertuples()],
        fontsize=12,
    )
    ax_c.set_xticks(range(len(selected_variants)))
    ax_c.set_xticklabels(
        [f"{variant} ({variant_gene_map.get(variant, 'intergenic')})" for variant in selected_variants],
        rotation=90,
        fontsize=10,
    )
    ax_c.set_xlabel("Marker variants")
    ax_c.set_ylabel("Traceable clones")
    ax_c.set_title("C  Marker variants of the traced clones", loc="left", fontweight="bold")
    ax_c.set_xticks([x - 0.5 for x in range(1, len(selected_variants))], minor=True)
    ax_c.set_yticks([y0 - 0.5 for y0 in range(1, len(subset))], minor=True)
    ax_c.grid(which="minor", color="white", linewidth=0.8)
    ax_c.tick_params(which="minor", bottom=False, left=False)
    for row_index, values in enumerate(heatmap):
        for column_index, value in enumerate(values):
            if value >= 0.12:
                ax_c.text(
                    column_index,
                    row_index,
                    f"{value:.0%}",
                    ha="center",
                    va="center",
                    fontsize=9,
                    color="white" if value >= 0.65 else "#243238",
                )
    cbar = fig.colorbar(image, ax=ax_c, fraction=0.02, pad=0.015)
    cbar.set_label("Fraction of cells with marker")

    best = subset.iloc[0]
    fig.suptitle(
        f"Traceable isoform overview: {args.transcript_id}",
        x=0.055,
        ha="left",
        fontsize=22,
        fontweight="bold",
    )
    best_cancer = (
        "NA"
        if pd.isna(best["clone_cancer_fraction"])
        else f"{best['clone_cancer_fraction']:.1%}"
    )
    fig.text(
        0.055,
        0.955,
        (
            f"{args.sample_label}; total positive cells={int(subset['n_isoform_pos_cells'].max())}; "
            f"showing {len(subset)} clones. {selection_note}"
        ),
        fontsize=12,
        color="#50595E",
    )
    fig.text(
        0.055,
        0.932,
        (
            f"Top clone={best['top_clone']} | OR={best['enrichment_OR']:.2f} | "
            f"FDR={best['FDR']:.2g} | PAAD fraction={best_cancer}."
        ),
        fontsize=12,
        color="#50595E",
    )

    os.makedirs(os.path.dirname(args.output), exist_ok=True)
    fig.tight_layout(rect=[0.03, 0.04, 0.995, 0.91])
    fig.savefig(args.output, dpi=220, bbox_inches="tight", facecolor=fig.get_facecolor())
    plt.close(fig)
    write_status(
        args,
        selection_status,
        selection_note,
        n_rows=tested_rows,
        n_selected=len(subset),
    )


if __name__ == "__main__":
    main()
