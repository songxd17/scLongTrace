#!/usr/bin/env python3

import argparse
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy.stats import fisher_exact


def bh_adjust(p_values):
    values = np.asarray(p_values, dtype=float)
    order = np.argsort(values)
    ranked = values[order]
    adjusted = ranked * len(values) / np.arange(1, len(values) + 1)
    adjusted = np.minimum.accumulate(adjusted[::-1])[::-1]
    result = np.empty_like(adjusted)
    result[order] = np.minimum(adjusted, 1.0)
    return result


def parse_bool(series):
    return series.astype(str).str.lower().isin({"true", "yes", "1"})


def choose_diverse_top(data, n=20, max_per_gene=2):
    selected = []
    gene_counts = {}
    for row in data.sort_values("n_positive_cells", ascending=False).itertuples():
        gene = row.gene_id
        if gene_counts.get(gene, 0) >= max_per_gene:
            continue
        selected.append(row.Index)
        gene_counts[gene] = gene_counts.get(gene, 0) + 1
        if len(selected) == n:
            break
    return data.loc[selected].copy()


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--positive-cells", required=True)
    parser.add_argument("--cell-annotation", required=True)
    parser.add_argument("--output", required=True)
    parser.add_argument("--summary-output", required=True)
    parser.add_argument("--sample-label", required=True)
    parser.add_argument("--chunksize", type=int, default=500_000)
    args = parser.parse_args()

    transcript_parts = []
    usecols = [
        "cell_id",
        "transcript_id",
        "gene_id",
        "expr_value",
        "cell_type",
        "is_cancer_cell",
        "is_novel",
    ]

    for chunk in pd.read_csv(
        args.positive_cells,
        sep="\t",
        usecols=usecols,
        chunksize=args.chunksize,
        low_memory=False,
    ):
        chunk = chunk[parse_bool(chunk["is_novel"])].copy()
        if chunk.empty:
            continue
        chunk["is_paad_cancer"] = (
            chunk["cell_type"].astype(str).eq("PAAD")
            | parse_bool(chunk["is_cancer_cell"])
        )
        chunk["expr_value"] = pd.to_numeric(chunk["expr_value"], errors="coerce")
        chunk = chunk.drop_duplicates(["cell_id", "transcript_id"])

        grouped = chunk.groupby(["transcript_id", "gene_id"], dropna=False).agg(
            n_positive_cells=("cell_id", "size"),
            n_paad_positive=("is_paad_cancer", "sum"),
            signal_sum=("expr_value", "sum"),
            signal_count=("expr_value", "count"),
        )
        transcript_parts.append(grouped.reset_index())

    if not transcript_parts:
        raise RuntimeError("No novel isoform-positive records were found")

    summary = pd.concat(transcript_parts, ignore_index=True)
    summary = summary.groupby(["transcript_id", "gene_id"], dropna=False).agg(
        n_positive_cells=("n_positive_cells", "sum"),
        n_paad_positive=("n_paad_positive", "sum"),
        signal_sum=("signal_sum", "sum"),
        signal_count=("signal_count", "sum"),
    ).reset_index()
    summary["mean_signal"] = summary["signal_sum"] / summary["signal_count"]
    summary = summary.drop(columns=["signal_sum", "signal_count"])

    cells = pd.read_csv(
        args.cell_annotation,
        sep="\t",
        usecols=["cell_id", "cell_type", "is_cancer_cell"],
        low_memory=False,
    ).drop_duplicates("cell_id")
    cells["is_paad_cancer"] = (
        cells["cell_type"].astype(str).eq("PAAD")
        | parse_bool(cells["is_cancer_cell"])
    )
    n_total = len(cells)
    n_paad = int(cells["is_paad_cancer"].sum())
    n_other = n_total - n_paad
    summary["n_other_positive"] = (
        summary["n_positive_cells"] - summary["n_paad_positive"]
    )
    summary["paad_fraction"] = (
        summary["n_paad_positive"] / summary["n_positive_cells"]
    )
    summary["prevalence"] = summary["n_positive_cells"] / n_total

    odds_ratios = []
    p_values = []
    for row in summary.itertuples(index=False):
        table = [
            [row.n_paad_positive, n_paad - row.n_paad_positive],
            [row.n_other_positive, n_other - row.n_other_positive],
        ]
        odds_ratio, p_value = fisher_exact(table, alternative="greater")
        odds_ratios.append(odds_ratio)
        p_values.append(p_value)

    summary["cancer_enrichment_OR"] = odds_ratios
    summary["p_value"] = p_values
    summary["FDR"] = bh_adjust(p_values)
    summary["log2_OR"] = np.log2(summary["cancer_enrichment_OR"].replace(0, np.nan))
    summary["minus_log10_FDR"] = -np.log10(summary["FDR"].clip(lower=1e-300))
    summary = summary.sort_values(
        ["FDR", "n_positive_cells"], ascending=[True, False]
    )
    summary.to_csv(args.summary_output, sep="\t", index=False)

    display = choose_diverse_top(summary, n=20, max_per_gene=2)
    display = display.sort_values("n_positive_cells", ascending=True)

    fig, axes = plt.subplots(
        1,
        2,
        figsize=(17, 10),
        gridspec_kw={"width_ratios": [1.15, 1]},
    )
    fig.patch.set_facecolor("#FAFAF8")
    for ax in axes:
        ax.set_facecolor("#FAFAF8")
        ax.spines[["top", "right"]].set_visible(False)
        ax.grid(axis="x", color="#D9DDD9", linewidth=0.7, alpha=0.7)
        ax.set_axisbelow(True)

    y = np.arange(len(display))
    axes[0].barh(
        y,
        display["n_other_positive"],
        color="#A7B0B5",
        label="Other cell types",
    )
    axes[0].barh(
        y,
        display["n_paad_positive"],
        left=display["n_other_positive"],
        color="#D4513F",
        label="PAAD/cancer",
    )
    axes[0].set_yticks(y)
    axes[0].set_yticklabels(display["transcript_id"], fontsize=8.5)
    axes[0].set_xlabel("Isoform-positive cells")
    axes[0].set_title(
        "A  Most prevalent novel isoforms",
        loc="left",
        fontsize=13,
        fontweight="bold",
    )
    axes[0].legend(frameon=False, loc="lower right")

    tested = summary[
        (summary["n_positive_cells"] >= 10)
        & np.isfinite(summary["log2_OR"])
        & np.isfinite(summary["minus_log10_FDR"])
    ].copy()
    candidates = tested[
        (tested["FDR"] < 0.05)
        & (tested["cancer_enrichment_OR"] > 1)
        & (tested["n_positive_cells"] >= 20)
    ].copy()
    candidates = candidates.sort_values(
        ["log2_OR", "n_positive_cells"], ascending=[False, False]
    )
    candidates = choose_diverse_top(candidates, n=20, max_per_gene=2)
    candidates = candidates.sort_values("log2_OR", ascending=True)
    color_values = candidates["minus_log10_FDR"].clip(upper=50)
    points = axes[1].scatter(
        candidates["log2_OR"],
        np.arange(len(candidates)),
        s=np.clip(np.sqrt(candidates["n_positive_cells"]) * 8, 35, 180),
        c=color_values,
        cmap="YlOrRd",
        alpha=0.85,
        edgecolors="white",
        linewidths=0.5,
    )
    axes[1].axvline(0, color="#7D8589", linewidth=0.8)
    axes[1].set_yticks(np.arange(len(candidates)))
    axes[1].set_yticklabels(candidates["transcript_id"], fontsize=8.5)
    axes[1].set_xlabel("PAAD/cancer enrichment, log2(odds ratio)")
    axes[1].set_title(
        "B  Top PAAD/cancer-associated novel isoforms",
        loc="left",
        fontsize=13,
        fontweight="bold",
    )
    colorbar = fig.colorbar(points, ax=axes[1], fraction=0.045, pad=0.03)
    colorbar.set_label("-log10(FDR), capped at 50")

    fig.suptitle(
        f"Old scLongTrace isoform output: {args.sample_label}",
        x=0.06,
        ha="left",
        fontsize=16,
        fontweight="bold",
    )
    fig.text(
        0.06,
        0.94,
        (
            f"{n_total:,} cells; {n_paad:,} PAAD/cancer cells ({n_paad / n_total:.1%}). "
            "Exploratory cell-type association; old clone output contained only clone_ref."
        ),
        fontsize=10,
        color="#4F585C",
    )
    fig.text(
        0.06,
        0.015,
        (
            "Display limits each gene to two isoforms. Panel B requires FDR < 0.05 "
            "and at least 20 isoform-positive cells; point size represents positive-cell count."
        ),
        fontsize=9,
        color="#596267",
    )
    fig.tight_layout(rect=[0.04, 0.05, 0.99, 0.92])
    fig.savefig(args.output, dpi=220, bbox_inches="tight", facecolor=fig.get_facecolor())


if __name__ == "__main__":
    main()
