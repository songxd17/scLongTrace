#!/usr/bin/env python3

import argparse

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--clone-summary", required=True)
    parser.add_argument("--output", required=True)
    parser.add_argument("--sample-label", required=True)
    args = parser.parse_args()

    data = pd.read_csv(args.clone_summary, sep="\t")
    plt.rcParams.update({
        "font.size": 12,
        "axes.titlesize": 15,
        "axes.labelsize": 13,
        "xtick.labelsize": 11,
        "ytick.labelsize": 11,
    })
    data["n_cells"] = pd.to_numeric(data["n_cells"], errors="coerce").fillna(0).astype(int)
    variant = data[data["clone_status"] == "variant_defined"].copy()
    variant = variant.sort_values("n_cells", ascending=True)

    category_order = ["clone_unresolved_small", "clone_unresolved", "clone_ref"]
    background = data[data["clone_id"].isin(category_order)].copy()
    background["display"] = background["clone_id"].map(
        {
            "clone_unresolved_small": "Unresolved small signatures",
            "clone_unresolved": "Unresolved non-top markers",
            "clone_ref": "Reference/no mutation",
        }
    )
    variant_total = int(variant["n_cells"].sum())
    overview = pd.concat(
        [
            background[["display", "n_cells"]],
            pd.DataFrame({"display": ["Variant-defined clones"], "n_cells": [variant_total]}),
        ],
        ignore_index=True,
    ).sort_values("n_cells")

    fig, axes = plt.subplots(
        1,
        2,
        figsize=(16, 7.8),
        gridspec_kw={"width_ratios": [0.9, 1.35]},
    )
    fig.patch.set_facecolor("#FAFAF8")
    for ax in axes:
        ax.set_facecolor("#FAFAF8")
        ax.spines[["top", "right"]].set_visible(False)
        ax.grid(axis="x", color="#D9DDD9", linewidth=0.7)
        ax.set_axisbelow(True)

    overview_colors = [
        "#A8B0B4" if label != "Variant-defined clones" else "#D4513F"
        for label in overview["display"]
    ]
    y = np.arange(len(overview))
    axes[0].barh(y, overview["n_cells"], color=overview_colors)
    axes[0].set_yticks(y)
    axes[0].set_yticklabels(overview["display"], fontsize=11)
    axes[0].set_xscale("log")
    axes[0].set_xlabel("Cells (log scale)")
    axes[0].set_title("A  Overall clone assignment", loc="left", fontweight="bold")
    for yi, count in enumerate(overview["n_cells"]):
        axes[0].text(count * 1.08, yi, f"{count:,}", va="center", fontsize=11)

    labels = []
    for row in variant.itertuples():
        marker = str(row.top_marker_variants or "").split(";")[0]
        labels.append(f"{row.clone_id.replace('clone_', '')} | {marker}")
    colors = ["#2A9D8F" if count > 10 else "#D4513F" for count in variant["n_cells"]]
    y2 = np.arange(len(variant))
    axes[1].barh(y2, variant["n_cells"], color=colors)
    axes[1].set_yticks(y2)
    axes[1].set_yticklabels(labels, fontsize=10.5)
    axes[1].set_xlabel("Cells")
    axes[1].set_title(
        f"B  Variant-defined clones (n={len(variant)})",
        loc="left",
        fontweight="bold",
    )
    axes[1].set_xlim(0, max(variant["n_cells"]) * 1.22)
    for yi, count in enumerate(variant["n_cells"]):
        axes[1].text(count + 0.35, yi, str(count), va="center", fontsize=11)

    total_cells = int(data["n_cells"].sum())
    fig.suptitle(
        f"Clone-size overview: {args.sample_label}",
        x=0.055,
        ha="left",
        fontsize=20,
        fontweight="bold",
    )
    fig.text(
        0.055,
        0.925,
        (
            f"{total_cells:,} cells total; {variant_total:,} cells "
            f"({variant_total / total_cells:.2%}) assigned to stable variant-defined clones."
        ),
        fontsize=12,
        color="#50595E",
    )
    fig.text(
        0.055,
        0.02,
        "Clone labels in panel B show clone ID followed by the first defining marker variant.",
        fontsize=11,
        color="#596267",
    )
    fig.tight_layout(rect=[0.035, 0.055, 0.99, 0.90])
    fig.savefig(args.output, dpi=220, bbox_inches="tight", facecolor=fig.get_facecolor())


if __name__ == "__main__":
    main()
