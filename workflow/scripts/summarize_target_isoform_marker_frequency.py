#!/usr/bin/env python3

import argparse
import bisect
import csv
import glob
import os
import re
from collections import Counter, defaultdict

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt


def to_float(value, default=float("nan")):
    try:
        return float(value)
    except (TypeError, ValueError):
        return default


def split_variants(value):
    missing = {"", "na", "nan", "none", "."}
    return {
        item.strip()
        for item in str(value or "").split(";")
        if item.strip().lower() not in missing and item.count(":") >= 2
    }


def parse_variant(variant_id):
    chrom, position, _change = variant_id.split(":", 2)
    return chrom.removeprefix("chr"), int(position)


def annotate_variants(variant_ids, gene_gtf):
    sites_by_chrom = defaultdict(list)
    for variant_id in variant_ids:
        chrom, position = parse_variant(variant_id)
        sites_by_chrom[chrom].append((position, variant_id))
    for chrom in sites_by_chrom:
        sites_by_chrom[chrom].sort()

    positions_by_chrom = {
        chrom: [position for position, _variant in sites]
        for chrom, sites in sites_by_chrom.items()
    }
    genes_by_variant = defaultdict(set)

    with open(gene_gtf, encoding="utf-8") as handle:
        for row in csv.reader(handle, delimiter="\t"):
            if len(row) < 9 or row[2] != "gene":
                continue
            chrom = row[0].removeprefix("chr")
            if chrom not in sites_by_chrom:
                continue
            try:
                start = int(row[3])
                end = int(row[4])
            except ValueError:
                continue
            match = re.search(r'gene_name "([^"]+)"', row[8])
            if not match:
                continue
            gene_name = match.group(1)
            positions = positions_by_chrom[chrom]
            left = bisect.bisect_left(positions, start)
            right = bisect.bisect_right(positions, end)
            for _position, variant_id in sites_by_chrom[chrom][left:right]:
                genes_by_variant[variant_id].add(gene_name)

    return {
        variant_id: sorted(genes_by_variant.get(variant_id, {"intergenic"}))
        for variant_id in variant_ids
    }


def write_tsv(path, fieldnames, rows):
    os.makedirs(os.path.dirname(path), exist_ok=True)
    with open(path, "w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=fieldnames, delimiter="\t")
        writer.writeheader()
        writer.writerows(rows)


def plot_frequency(
    rows,
    label_column,
    output,
    title,
    xlabel,
    color,
    top_n,
    annotation_noun,
):
    selected = rows[:top_n]
    if not selected:
        fig, ax = plt.subplots(figsize=(14, 8))
        ax.axis("off")
        ax.text(0.5, 0.55, "No significant marker records", ha="center", fontsize=22)
        ax.text(0.5, 0.45, title, ha="center", fontsize=15)
    else:
        selected = list(reversed(selected))
        labels = [row[label_column] for row in selected]
        counts = [row["n_clone_occurrences"] for row in selected]
        sample_counts = [row["n_samples"] for row in selected]
        height = max(9, 0.48 * len(selected) + 2.8)
        fig, ax = plt.subplots(figsize=(17, height))
        bars = ax.barh(labels, counts, color=color, edgecolor="white", linewidth=0.5)
        ax.set_xlabel(xlabel, fontsize=14)
        ax.set_title(title, loc="left", fontsize=19, fontweight="bold")
        ax.tick_params(axis="x", labelsize=12)
        ax.tick_params(axis="y", labelsize=11)
        ax.grid(axis="x", color="#D9DDDF", linewidth=0.8)
        ax.set_axisbelow(True)
        ax.spines[["top", "right"]].set_visible(False)
        offset = max(counts) * 0.015 if counts else 0.1
        for bar, count, n_samples in zip(bars, counts, sample_counts):
            ax.text(
                count + offset,
                bar.get_y() + bar.get_height() / 2,
                f"{count} {annotation_noun}, {n_samples} sample(s)",
                va="center",
                fontsize=11,
                color="#374046",
            )
        ax.set_xlim(0, max(counts) * 1.34)
    fig.tight_layout()
    fig.savefig(output, dpi=240, bbox_inches="tight", facecolor="white")
    plt.close(fig)


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--enrichment-dir", required=True)
    parser.add_argument("--transcript-id", default="GOLM1-BambuTx30588")
    parser.add_argument("--gene-gtf", required=True)
    parser.add_argument("--output-dir", required=True)
    parser.add_argument("--fdr-max", type=float, default=0.05)
    parser.add_argument("--min-positive-cells-in-clone", type=int, default=1)
    parser.add_argument("--top-variants", type=int, default=30)
    parser.add_argument("--top-genes", type=int, default=25)
    args = parser.parse_args()

    pattern = os.path.join(args.enrichment_dir, "*.TraceableNovelIsoforms.tsv")
    significant_clones = []
    variant_occurrences = Counter()
    variant_samples = defaultdict(set)
    variant_clones = defaultdict(set)
    seen_clone_keys = set()
    all_sample_ids = set()

    for path in sorted(glob.glob(pattern)):
        if os.path.basename(path).startswith("cohort."):
            continue
        file_sample_id = os.path.basename(path).removesuffix(
            ".TraceableNovelIsoforms.tsv"
        )
        all_sample_ids.add(file_sample_id)
        with open(path, newline="", encoding="utf-8") as handle:
            for row in csv.DictReader(handle, delimiter="\t"):
                if row.get("transcript_id") != args.transcript_id:
                    continue
                fdr = to_float(row.get("FDR"))
                positives = int(to_float(row.get("n_isoform_pos_in_clone"), 0))
                if fdr > args.fdr_max or positives < args.min_positive_cells_in_clone:
                    continue
                sample_id = row.get("sample_id", "")
                all_sample_ids.add(sample_id)
                clone_id = row.get("top_clone", "")
                clone_key = f"{sample_id}|{clone_id}"
                if clone_key in seen_clone_keys:
                    continue
                seen_clone_keys.add(clone_key)
                markers = split_variants(row.get("top_marker_variants", ""))
                significant_clones.append({
                    "sample_id": sample_id,
                    "clone_id": clone_id,
                    "n_isoform_pos_in_clone": positives,
                    "FDR": fdr,
                    "clone_cancer_fraction": row.get("clone_cancer_fraction", ""),
                    "marker_count": len(markers),
                    "marker_variants": ";".join(sorted(markers)),
                })
                for variant_id in markers:
                    variant_occurrences[variant_id] += 1
                    variant_samples[variant_id].add(sample_id)
                    variant_clones[variant_id].add(clone_key)

    variant_gene_map = annotate_variants(variant_occurrences, args.gene_gtf)
    variant_rows = []
    for variant_id, count in variant_occurrences.items():
        genes = variant_gene_map[variant_id]
        variant_rows.append({
            "variant_id": variant_id,
            "gene": ",".join(genes),
            "variant_gene_label": f"{variant_id} ({','.join(genes)})",
            "n_clone_occurrences": count,
            "n_samples": len(variant_samples[variant_id]),
            "n_unique_clones": len(variant_clones[variant_id]),
            "samples": ";".join(sorted(variant_samples[variant_id])),
            "sample_clone_ids": ";".join(sorted(variant_clones[variant_id])),
        })
    variant_rows.sort(
        key=lambda row: (
            -row["n_clone_occurrences"],
            -row["n_samples"],
            row["variant_id"],
        )
    )

    gene_occurrences = Counter()
    gene_samples = defaultdict(set)
    gene_clones = defaultdict(set)
    gene_variants = defaultdict(set)
    for variant_id in variant_occurrences:
        for gene in variant_gene_map[variant_id]:
            gene_occurrences[gene] += variant_occurrences[variant_id]
            gene_samples[gene].update(variant_samples[variant_id])
            gene_clones[gene].update(variant_clones[variant_id])
            gene_variants[gene].add(variant_id)

    gene_rows = []
    for gene, count in gene_occurrences.items():
        gene_rows.append({
            "gene": gene,
            "n_clone_occurrences": count,
            "n_samples": len(gene_samples[gene]),
            "n_unique_clones": len(gene_clones[gene]),
            "n_unique_variants": len(gene_variants[gene]),
            "variants": ";".join(sorted(gene_variants[gene])),
            "samples": ";".join(sorted(gene_samples[gene])),
        })
    gene_rows.sort(
        key=lambda row: (
            -row["n_clone_occurrences"],
            -row["n_samples"],
            row["gene"],
        )
    )

    os.makedirs(args.output_dir, exist_ok=True)
    prefix = os.path.join(args.output_dir, args.transcript_id)
    clone_path = f"{prefix}.SignificantClones.tsv"
    sample_path = f"{prefix}.SignificantCloneMarkerSummaryBySample.tsv"
    variant_path = f"{prefix}.MarkerVariantFrequency.tsv"
    gene_path = f"{prefix}.MarkerGeneFrequency.tsv"
    variant_plot = f"{prefix}.MarkerVariantFrequency.barplot.png"
    gene_plot = f"{prefix}.MarkerGeneFrequency.barplot.png"

    significant_clones.sort(key=lambda row: (row["sample_id"], row["FDR"], row["clone_id"]))
    clones_by_sample = defaultdict(set)
    variants_by_sample = defaultdict(set)
    marker_occurrences_by_sample = Counter()
    for row in significant_clones:
        sample_id = row["sample_id"]
        clones_by_sample[sample_id].add(row["clone_id"])
        markers = split_variants(row["marker_variants"])
        variants_by_sample[sample_id].update(markers)
        marker_occurrences_by_sample[sample_id] += len(markers)

    sample_rows = []
    for sample_id in sorted(all_sample_ids):
        sample_rows.append({
            "sample_id": sample_id,
            "n_significant_golm1_clones": len(clones_by_sample[sample_id]),
            "n_unique_marker_variants": len(variants_by_sample[sample_id]),
            "n_marker_clone_occurrences": marker_occurrences_by_sample[sample_id],
            "significant_clone_ids": ";".join(sorted(clones_by_sample[sample_id])),
            "marker_variants": ";".join(sorted(variants_by_sample[sample_id])),
        })

    write_tsv(
        clone_path,
        [
            "sample_id", "clone_id", "n_isoform_pos_in_clone", "FDR",
            "clone_cancer_fraction", "marker_count", "marker_variants",
        ],
        significant_clones,
    )
    write_tsv(
        sample_path,
        [
            "sample_id", "n_significant_golm1_clones",
            "n_unique_marker_variants", "n_marker_clone_occurrences",
            "significant_clone_ids", "marker_variants",
        ],
        sample_rows,
    )
    write_tsv(
        variant_path,
        [
            "variant_id", "gene", "variant_gene_label", "n_clone_occurrences",
            "n_samples", "n_unique_clones", "samples", "sample_clone_ids",
        ],
        variant_rows,
    )
    write_tsv(
        gene_path,
        [
            "gene", "n_clone_occurrences", "n_samples", "n_unique_clones",
            "n_unique_variants", "variants", "samples",
        ],
        gene_rows,
    )

    plot_frequency(
        variant_rows,
        "variant_gene_label",
        variant_plot,
        f"{args.transcript_id}: marker variants in FDR-significant clones",
        "Number of significant isoform-positive clones",
        "#2A9D8F",
        args.top_variants,
        "clone(s)",
    )
    plot_frequency(
        gene_rows,
        "gene",
        gene_plot,
        f"{args.transcript_id}: genes containing clone marker variants",
        "Marker occurrences across significant isoform-positive clones",
        "#D1495B",
        args.top_genes,
        "marker occurrence(s)",
    )

    print(f"significant_clones={len(significant_clones)}")
    print(f"samples={len({row['sample_id'] for row in significant_clones})}")
    print(f"unique_marker_variants={len(variant_rows)}")
    print(f"marker_genes={len(gene_rows)}")
    print(variant_plot)
    print(gene_plot)


if __name__ == "__main__":
    main()
