#!/usr/bin/env python3

import argparse
import csv
import os
from collections import Counter, defaultdict

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt


CELL_TYPE_COLORS = {
    "PAAD": "#D1495B",
    "T_cell": "#2F6B9A",
    "T cell": "#2F6B9A",
    "Myeloid_cell": "#E69F00",
    "Myeloid cell": "#E69F00",
    "Fibroblast": "#59A14F",
    "B_cell": "#8E6C8A",
    "B cell": "#8E6C8A",
    "Endothelial_cell": "#4E9BB9",
    "Endothelial cell": "#4E9BB9",
    "Endocrine_cell": "#CC79A7",
    "Endocrine cell": "#CC79A7",
    "Plasma_cell": "#B07AA1",
    "Plasma cell": "#B07AA1",
    "Proliferative_cell": "#F28E2B",
    "Proliferative cell": "#F28E2B",
    "Epithelial_cell": "#009E73",
    "Epithelial cell": "#009E73",
    "Other": "#9C9C9C",
    "unknown": "#C7C7C7",
}
FALLBACK_COLORS = [
    "#76B7B2", "#EDC948", "#FF9DA7", "#9C755F", "#BAB0AC",
    "#A0CBE8", "#FFBE7D", "#8CD17D",
]


def color_for_cell_type(cell_type):
    if cell_type in CELL_TYPE_COLORS:
        return CELL_TYPE_COLORS[cell_type]
    normalized = str(cell_type).strip().replace(" ", "_")
    if normalized in CELL_TYPE_COLORS:
        return CELL_TYPE_COLORS[normalized]
    return FALLBACK_COLORS[
        sum(ord(char) for char in str(cell_type)) % len(FALLBACK_COLORS)
    ]


def read_clone_status(path):
    status = {}
    with open(path, newline="", encoding="utf-8") as handle:
        for row in csv.DictReader(handle, delimiter="\t"):
            status[row["clone_id"]] = row
    return status


def parse_set(value):
    return {item.strip() for item in str(value or "").split(",") if item.strip()}


def is_cancer(row, cancer_cell_types):
    cell_type = row.get("cell_type", "")
    if cell_type in cancer_cell_types:
        return True
    return str(row.get("is_cancer_cell", "")).lower() in {"yes", "true", "1", "cancer", "malignant", "tumor"}


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--cell-annotation", required=True)
    parser.add_argument("--clone-summary", required=True)
    parser.add_argument("--output-prefix", required=True)
    parser.add_argument("--include-unresolved", default="false")
    parser.add_argument("--max-celltypes", type=int, default=10)
    parser.add_argument("--cancer-cell-types", default="PAAD")
    args = parser.parse_args()

    include_unresolved = str(args.include_unresolved).lower() in {"true", "1", "yes"}
    cancer_cell_types = parse_set(args.cancer_cell_types)
    clone_status = read_clone_status(args.clone_summary)

    clone_type_counts = defaultdict(Counter)
    clone_cancer = Counter()
    clone_n = Counter()
    with open(args.cell_annotation, newline="", encoding="utf-8") as handle:
        for row in csv.DictReader(handle, delimiter="\t"):
            clone_id = row["clone_id"]
            variant_status = clone_status.get(clone_id, {}).get("variant_clone_status", "")
            if not include_unresolved and variant_status != "variant_defined":
                continue
            cell_type = row.get("cell_type", "unknown") or "unknown"
            clone_type_counts[clone_id][cell_type] += 1
            clone_n[clone_id] += 1
            if is_cancer(row, cancer_cell_types):
                clone_cancer[clone_id] += 1

    clones = sorted(clone_n, key=lambda clone: (-clone_n[clone], clone))
    type_totals = Counter()
    for clone_id in clones:
        type_totals.update(clone_type_counts[clone_id])
    major_types = [cell_type for cell_type, _ in type_totals.most_common(args.max_celltypes)]
    use_other = len(type_totals) > len(major_types)
    plot_types = major_types + (["Other"] if use_other else [])

    summary_path = f"{args.output_prefix}.CloneCelltypeSummary.tsv"
    os.makedirs(os.path.dirname(summary_path), exist_ok=True)
    with open(summary_path, "w", newline="", encoding="utf-8") as handle:
        writer = csv.writer(handle, delimiter="\t")
        writer.writerow(["clone_id", "n_cells", "n_cancer_cells", "cancer_fraction", "cancer_cell_types", "top_cell_type"] + plot_types)
        for clone_id in clones:
            n_cells = clone_n[clone_id]
            top_cell_type = clone_type_counts[clone_id].most_common(1)[0][0] if n_cells else "unknown"
            values = []
            for cell_type in plot_types:
                if cell_type == "Other":
                    count = sum(
                        count for current_type, count in clone_type_counts[clone_id].items()
                        if current_type not in major_types
                    )
                else:
                    count = clone_type_counts[clone_id][cell_type]
                values.append(count)
            writer.writerow([
                clone_id,
                n_cells,
                clone_cancer[clone_id],
                f"{clone_cancer[clone_id] / n_cells:.6g}" if n_cells else "0",
                ",".join(sorted(cancer_cell_types)),
                top_cell_type,
                *values,
            ])

    if not clones:
        raise SystemExit("no clones to plot")

    plt.rcParams.update({
        "font.size": 12,
        "axes.titlesize": 16,
        "axes.labelsize": 13,
        "xtick.labelsize": 11,
        "ytick.labelsize": 11,
        "legend.fontsize": 11,
    })
    fig_height = max(8, 0.52 * len(clones) + 3.2)
    fig, ax = plt.subplots(figsize=(15, fig_height))
    y_positions = list(range(len(clones)))
    left = [0.0] * len(clones)

    for idx, cell_type in enumerate(plot_types):
        fractions = []
        for clone_id in clones:
            n_cells = clone_n[clone_id]
            if cell_type == "Other":
                count = sum(
                    count for current_type, count in clone_type_counts[clone_id].items()
                    if current_type not in major_types
                )
            else:
                count = clone_type_counts[clone_id][cell_type]
            fractions.append(count / n_cells if n_cells else 0.0)
        ax.barh(
            y_positions,
            fractions,
            left=left,
            height=0.72,
            color=color_for_cell_type(cell_type),
            edgecolor="white",
            linewidth=0.3,
            label=cell_type,
        )
        left = [a + b for a, b in zip(left, fractions)]

    labels = []
    for clone_id in clones:
        marker = clone_status.get(clone_id, {}).get("top_marker_variants", "")
        marker_label = marker.split(";")[0] if marker else ""
        labels.append(f"{clone_id} | {marker_label}")

    ax.set_yticks(y_positions)
    ax.set_yticklabels(labels, fontsize=11)
    ax.invert_yaxis()
    ax.set_xlim(0, 1.18)
    ax.set_xlabel("Cell type fraction within clone")
    ax.set_title(f"Cell type composition of {len(clones)} variant-defined clones")
    ax.grid(axis="x", color="#dddddd", linewidth=0.6)

    for y, clone_id in zip(y_positions, clones):
        n_cells = clone_n[clone_id]
        cancer_fraction = clone_cancer[clone_id] / n_cells if n_cells else 0.0
        ax.text(
            1.01,
            y,
            f"n={n_cells}, PAAD/cancer={cancer_fraction:.1%}",
            va="center",
            ha="left",
            fontsize=10.5,
        )

    ax.legend(
        loc="upper center",
        bbox_to_anchor=(0.5, -0.065),
        ncol=5,
        frameon=False,
        fontsize=10.5,
    )
    fig.tight_layout()
    png_path = f"{args.output_prefix}.CloneCelltypeComposition.png"
    fig.savefig(png_path, dpi=220)
    plt.close(fig)

    print(summary_path)
    print(png_path)


if __name__ == "__main__":
    main()
