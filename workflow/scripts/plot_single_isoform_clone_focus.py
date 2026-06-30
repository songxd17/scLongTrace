#!/usr/bin/env python3

import argparse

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
    parser.add_argument("--transcript-id", required=True)
    parser.add_argument("--output", required=True)
    parser.add_argument("--sample-label", required=True)
    args = parser.parse_args()

    data = pd.read_csv(args.traceable, sep="\t")
    subset = data.loc[data["transcript_id"] == args.transcript_id].copy()
    if subset.empty:
        raise SystemExit(f"Transcript not found: {args.transcript_id}")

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

    subset["outside_clone"] = subset["n_isoform_pos_cells"] - subset["n_isoform_pos_in_clone"]
    subset["log2_OR"] = np.log2(subset["enrichment_OR"].replace(0, np.nan))
    subset["neglog10_FDR"] = -np.log10(subset["FDR"].clip(lower=1e-300))
    subset["cancer_flag"] = np.where(
        subset["clone_status"].eq("cancer_enriched"),
        "cancer_enriched",
        "non_cancer_or_mixed",
    )
    subset = subset.sort_values(
        ["FDR", "p_value", "enrichment_OR", "n_isoform_pos_in_clone"],
        ascending=[True, True, False, False],
    ).reset_index(drop=True)
    subset["label"] = [
        f"{short_clone(clone)} | PAAD={frac:.1%}"
        for clone, frac in zip(subset["top_clone"], subset["clone_cancer_fraction"].fillna(0.0))
    ]

    fig, axes = plt.subplots(
        1,
        2,
        figsize=(16, max(6.5, 0.52 * len(subset) + 2.2)),
        gridspec_kw={"width_ratios": [1.05, 1.15]},
    )
    fig.patch.set_facecolor("#FAFAF8")
    for ax in axes:
        ax.set_facecolor("#FAFAF8")
        ax.spines[["top", "right"]].set_visible(False)
        ax.grid(axis="x", color="#D9DDD9", linewidth=0.7)
        ax.set_axisbelow(True)

    y = np.arange(len(subset))
    bar_colors = np.where(
        subset["cancer_flag"].eq("cancer_enriched"),
        "#D1495B",
        "#6C8EAD",
    )
    axes[0].barh(y, subset["outside_clone"], color="#D5DADF", label="Positive cells outside clone")
    axes[0].barh(
        y,
        subset["n_isoform_pos_in_clone"],
        left=subset["outside_clone"],
        color=bar_colors,
        label="Positive cells in clone",
    )
    axes[0].set_yticks(y)
    axes[0].set_yticklabels(subset["label"])
    axes[0].invert_yaxis()
    axes[0].set_xlabel("GOLM1-BambuTx30588 positive cells")
    axes[0].set_title("A  Distribution of positive cells across clones", loc="left", fontweight="bold")
    for yi, row in enumerate(subset.itertuples()):
        axes[0].text(
            row.n_isoform_pos_cells + max(subset["n_isoform_pos_cells"]) * 0.012,
            yi,
            f"{int(row.n_isoform_pos_in_clone)}/{int(row.n_isoform_pos_cells)}",
            va="center",
            fontsize=8.5,
            color="#394046",
        )
    axes[0].legend(frameon=False, loc="lower right")

    sizes = np.clip(np.sqrt(subset["n_isoform_pos_in_clone"].fillna(0)) * 18, 35, 260)
    scatter = axes[1].scatter(
        subset["log2_OR"],
        y,
        s=sizes,
        c=subset["clone_cancer_fraction"].fillna(0.0),
        cmap="YlOrRd",
        vmin=0,
        vmax=1,
        edgecolors="white",
        linewidths=0.8,
        alpha=0.95,
    )
    axes[1].axvline(0, color="#687076", linewidth=0.9)
    axes[1].set_yticks(y)
    axes[1].set_yticklabels([""] * len(subset))
    axes[1].invert_yaxis()
    axes[1].set_xlabel("Clone enrichment, log2(odds ratio)")
    axes[1].set_title("B  Enrichment strength by clone", loc="left", fontweight="bold")
    for yi, row in enumerate(subset.itertuples()):
        axes[1].text(
            row.log2_OR + 0.12,
            yi,
            f"FDR={row.FDR:.2g}",
            va="center",
            fontsize=8.5,
            color="#394046",
        )

    cbar = fig.colorbar(scatter, ax=axes[1], fraction=0.045, pad=0.03)
    cbar.set_label("Clone PAAD fraction")

    n_total = int(subset["n_isoform_pos_cells"].max())
    best = subset.iloc[0]
    fig.suptitle(
        f"Isoform focus: {args.transcript_id}",
        x=0.055,
        ha="left",
        fontsize=18,
        fontweight="bold",
    )
    fig.text(
        0.055,
        0.935,
        (
            f"{args.sample_label}; total positive cells={n_total}; "
            f"top clone={best['top_clone']} ({best['clone_status']}); "
            f"best OR={best['enrichment_OR']:.2f}, best FDR={best['FDR']:.2g}."
        ),
        fontsize=10,
        color="#50595E",
    )
    fig.text(
        0.055,
        0.02,
        (
            "Bar labels show positive cells inside the clone over total positive cells. "
            "Point size reflects clone-internal positive-cell count."
        ),
        fontsize=9,
        color="#596267",
    )
    fig.tight_layout(rect=[0.03, 0.055, 0.99, 0.91])
    fig.savefig(args.output, dpi=220, bbox_inches="tight", facecolor=fig.get_facecolor())


if __name__ == "__main__":
    main()
