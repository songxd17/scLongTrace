#!/usr/bin/env python3

import argparse
import math

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd


def short_clone(value):
    return str(value).replace("clone_", "")


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--traceable", required=True)
    parser.add_argument("--output", required=True)
    parser.add_argument("--sample-label", required=True)
    parser.add_argument("--top-per-clone", type=int, default=2)
    args = parser.parse_args()

    data = pd.read_csv(args.traceable, sep="\t")
    for column in ["enrichment_OR", "p_value", "FDR", "n_isoform_pos_cells"]:
        data[column] = pd.to_numeric(data[column], errors="coerce")
    data["log2_OR"] = np.log2(data["enrichment_OR"].replace(0, np.nan))
    data["nominal"] = data["p_value"] < 0.05
    data["significant"] = data["FDR"] < 0.05

    clone_counts = (
        data.groupby("top_clone", as_index=False)
        .agg(
            total_candidates=("transcript_id", "size"),
            nominal_candidates=("nominal", "sum"),
            fdr_candidates=("significant", "sum"),
        )
        .sort_values("total_candidates")
    )
    clone_counts["other_candidates"] = (
        clone_counts["total_candidates"] - clone_counts["nominal_candidates"]
    )

    ranked = data[
        np.isfinite(data["log2_OR"]) & np.isfinite(data["p_value"])
    ].sort_values(["top_clone", "p_value", "enrichment_OR"], ascending=[True, True, False])
    selected = ranked.groupby("top_clone", group_keys=False).head(args.top_per_clone).copy()
    selected = selected.sort_values(["log2_OR", "p_value"])
    selected["label"] = (
        selected["transcript_id"].astype(str)
        + " | "
        + selected["top_marker_variants"].fillna("").astype(str).str.split(";").str[0]
    )

    clones = sorted(data["top_clone"].dropna().unique())
    palette = [
        "#276FBF", "#D1495B", "#2A9D8F", "#F4A261", "#6A4C93",
        "#5F6F52", "#C06C3B", "#3D5A80", "#B56576", "#577590",
    ]
    clone_colors = {clone: palette[i % len(palette)] for i, clone in enumerate(clones)}

    fig, axes = plt.subplots(
        1,
        2,
        figsize=(17, 9),
        gridspec_kw={"width_ratios": [0.85, 1.45]},
    )
    fig.patch.set_facecolor("#FAFAF8")
    for ax in axes:
        ax.set_facecolor("#FAFAF8")
        ax.spines[["top", "right"]].set_visible(False)
        ax.grid(axis="x", color="#D9DDD9", linewidth=0.7)
        ax.set_axisbelow(True)

    y = np.arange(len(clone_counts))
    axes[0].barh(
        y,
        clone_counts["other_candidates"],
        color="#A9B1B5",
        label="p >= 0.05",
    )
    axes[0].barh(
        y,
        clone_counts["nominal_candidates"],
        left=clone_counts["other_candidates"],
        color="#E76F51",
        label="Nominal p < 0.05",
    )
    axes[0].set_yticks(y)
    axes[0].set_yticklabels([short_clone(x) for x in clone_counts["top_clone"]])
    axes[0].set_xlabel("Isoform-clone candidate associations")
    axes[0].set_title("A  Candidate associations by clone", loc="left", fontweight="bold")
    axes[0].legend(frameon=False, loc="lower right")
    for yi, row in enumerate(clone_counts.itertuples()):
        axes[0].text(
            row.total_candidates + max(clone_counts["total_candidates"]) * 0.015,
            yi,
            str(row.total_candidates),
            va="center",
            fontsize=8,
        )

    y2 = np.arange(len(selected))
    sizes = np.clip(np.sqrt(selected["n_isoform_pos_cells"].fillna(1)) * 10, 35, 160)
    colors = [clone_colors[x] for x in selected["top_clone"]]
    axes[1].scatter(
        selected["log2_OR"],
        y2,
        s=sizes,
        c=colors,
        edgecolors="white",
        linewidths=0.6,
        alpha=0.9,
    )
    axes[1].axvline(0, color="#687076", linewidth=0.9)
    axes[1].set_yticks(y2)
    axes[1].set_yticklabels(selected["label"], fontsize=8)
    axes[1].set_xlabel("Clone enrichment, log2(odds ratio)")
    axes[1].set_title(
        f"B  Top {args.top_per_clone} nominal candidates per clone",
        loc="left",
        fontweight="bold",
    )

    legend_handles = [
        plt.Line2D(
            [0], [0], marker="o", color="none", markerfacecolor=clone_colors[clone],
            markeredgecolor="white", markersize=8, label=short_clone(clone)
        )
        for clone in clones
    ]
    axes[1].legend(
        handles=legend_handles,
        title="Variant-defined clone",
        frameon=False,
        fontsize=7.5,
        title_fontsize=8,
        loc="lower right",
        ncol=2,
    )

    n_significant = int(data["significant"].sum())
    min_fdr = data["FDR"].min()
    fig.suptitle(
        f"Novel isoform-clone associations: {args.sample_label}",
        x=0.055,
        ha="left",
        fontsize=16,
        fontweight="bold",
    )
    fig.text(
        0.055,
        0.935,
        (
            f"{len(data):,} candidate associations; "
            f"{data['transcript_id'].nunique():,} unique isoforms; "
            f"FDR < 0.05: {n_significant}; minimum FDR: {min_fdr:.3g}."
        ),
        fontsize=10,
        color="#50595E",
    )
    if n_significant > 0:
        footer = (
            "Point size represents the total number of isoform-positive cells. "
            "Panel B shows the strongest nominal clone-enriched candidates for each clone."
        )
    else:
        footer = (
            "Point size represents the total number of isoform-positive cells. "
            "Panel B is exploratory because none of the candidates passes FDR < 0.05."
        )
    fig.text(0.055, 0.02, footer, fontsize=9, color="#596267")
    fig.tight_layout(rect=[0.035, 0.055, 0.99, 0.91])
    fig.savefig(args.output, dpi=220, bbox_inches="tight", facecolor=fig.get_facecolor())


if __name__ == "__main__":
    main()
