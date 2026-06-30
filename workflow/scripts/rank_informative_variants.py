#!/usr/bin/env python3

import argparse
import csv
import gzip
import math
import os
import sys
from collections import Counter, defaultdict


def open_text(path):
    if path.endswith(".gz"):
        return gzip.open(path, "rt")
    return open(path, "r", encoding="utf-8")


def to_int(value, default=0):
    try:
        return int(float(value))
    except (TypeError, ValueError):
        return default


def to_float(value, default=0.0):
    try:
        return float(value)
    except (TypeError, ValueError):
        return default


def truthy(value):
    return str(value).strip().lower() in {
        "1", "true", "t", "yes", "y", "cancer", "malignant", "tumor"
    }


def parse_set(value):
    return {item.strip() for item in str(value or "").split(",") if item.strip()}


def read_all_cells(path):
    with open_text(path) as handle:
        return [line.strip() for line in handle if line.strip()]


def read_summary(path, sample_id):
    with open(path, newline="", encoding="utf-8") as handle:
        for row in csv.DictReader(handle, delimiter="\t"):
            if row.get("ID_MAS") == sample_id:
                return row
    raise SystemExit(f"sample not found in summary: {sample_id}")


def selected_vcf_rows(path, selected_variants):
    selected_set = set(selected_variants)
    row_to_variant = {}
    with open_text(path) as handle:
        row_index = 0
        for line in handle:
            if line.startswith("#"):
                continue
            parts = line.rstrip("\n").split("\t")
            if len(parts) < 5:
                continue
            chrom, pos, _record_id, ref, alts = parts[:5]
            variant_id = f"{chrom}:{pos}:{ref}>{alts.split(',')[0]}"
            if variant_id in selected_set:
                row_to_variant[row_index] = variant_id
            row_index += 1
    return row_to_variant


def coverage_adjusted_counts(
    summary,
    eligible_variants,
    all_cells,
    annotations,
    paad_cells,
    variant_cell_long,
    min_cell_depth,
):
    mutated_annotated = defaultdict(set)
    with open_text(variant_cell_long) as handle:
        for row in csv.DictReader(handle, delimiter="\t"):
            variant_id = row.get("variant_id")
            cell_id = row.get("cell_id")
            if (
                variant_id in eligible_variants
                and cell_id in annotations
                and row.get("binary") == "1"
            ):
                mutated_annotated[variant_id].add(cell_id)

    row_to_variant = selected_vcf_rows(
        summary["MAS_base_vcf"],
        eligible_variants,
    )
    paad_covered = Counter()
    non_paad_covered = Counter()
    paad_mutated_covered = Counter()
    non_paad_mutated_covered = Counter()

    with open_text(summary["MAS_DP_mtx"]) as handle:
        dimensions_seen = False
        for line in handle:
            if line.startswith("%"):
                continue
            if not dimensions_seen:
                dimensions_seen = True
                continue
            parts = line.strip().split()
            if len(parts) < 3:
                continue
            row_index = int(parts[0]) - 1
            if row_index not in row_to_variant:
                continue
            depth = int(float(parts[2]))
            if depth < min_cell_depth:
                continue
            cell_index = int(parts[1]) - 1
            if cell_index >= len(all_cells):
                continue
            cell_id = all_cells[cell_index]
            if cell_id not in annotations:
                continue
            variant_id = row_to_variant[row_index]
            is_mutated = cell_id in mutated_annotated[variant_id]
            if cell_id in paad_cells:
                paad_covered[variant_id] += 1
                if is_mutated:
                    paad_mutated_covered[variant_id] += 1
            else:
                non_paad_covered[variant_id] += 1
                if is_mutated:
                    non_paad_mutated_covered[variant_id] += 1

    return (
        paad_covered,
        non_paad_covered,
        paad_mutated_covered,
        non_paad_mutated_covered,
    )


def read_annotations(path, sample_id, cancer_cell_types):
    annotations = {}
    with open(path, newline="", encoding="utf-8") as handle:
        for row in csv.DictReader(handle, delimiter="\t"):
            if row.get("sample_id") != sample_id:
                continue
            cell_id = row.get("cell_id")
            if not cell_id:
                continue
            cell_type = row.get("cell_type", "unknown")
            annotations[cell_id] = (
                cell_type in cancer_cell_types
                or truthy(row.get("is_cancer_cell", ""))
            )
    return annotations


def read_high_confidence(path):
    rows = {}
    with open(path, newline="", encoding="utf-8") as handle:
        for row in csv.DictReader(handle, delimiter="\t"):
            if row.get("somatic_status") == "PASS":
                rows[row["variant_id"]] = row
    return rows


def odds_ratio(a, b, c, d):
    return ((a + 0.5) * (d + 0.5)) / ((b + 0.5) * (c + 0.5))


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--variant-cell-long", required=True)
    parser.add_argument("--high-confidence-variants", required=True)
    parser.add_argument("--sample-summary", required=True)
    parser.add_argument("--all-cells", required=True)
    parser.add_argument("--cell-type-annotation", required=True)
    parser.add_argument("--sample-id", required=True)
    parser.add_argument("--output", required=True)
    parser.add_argument("--cancer-cell-types", default="PAAD")
    parser.add_argument("--max-variants", type=int, default=200)
    parser.add_argument("--paad-marker-fraction", type=float, default=0.6)
    parser.add_argument("--min-mutated-cells", type=int, default=5)
    parser.add_argument("--max-mutated-fraction", type=float, default=0.25)
    parser.add_argument("--min-total-alt-count", type=int, default=5)
    parser.add_argument("--min-cells-alt-ge2", type=int, default=1)
    parser.add_argument("--min-paad-mutated-cells", type=int, default=2)
    parser.add_argument("--min-paad-enrichment", type=float, default=1.5)
    parser.add_argument("--min-cell-depth", type=int, default=3)
    parser.add_argument("--min-paad-covered-cells", type=int, default=20)
    parser.add_argument("--min-non-paad-covered-cells", type=int, default=20)
    parser.add_argument("--min-covered-cells", type=int, default=20)
    parser.add_argument("--min-covered-mutated-cells", type=int, default=2)
    parser.add_argument("--max-covered-mutation-rate", type=float, default=0.7)
    parser.add_argument("--max-non-paad-mutation-rate", type=float, default=0.5)
    parser.add_argument("--min-paad-rate-difference", type=float, default=0.05)
    parser.add_argument("--paad-hard-filter", default="false")
    parser.add_argument("--paad-weight", type=float, default=1.5)
    args = parser.parse_args()

    if not 0 <= args.paad_marker_fraction <= 1:
        raise SystemExit("--paad-marker-fraction must be between 0 and 1")
    if args.max_variants < 1:
        raise SystemExit("--max-variants must be positive")

    cancer_cell_types = parse_set(args.cancer_cell_types)
    all_cells = read_all_cells(args.all_cells)
    all_cell_set = set(all_cells)
    annotations = read_annotations(
        args.cell_type_annotation,
        args.sample_id,
        cancer_cell_types,
    )
    if not annotations:
        print(
            f"[scLongTrace] no cell-type annotations for {args.sample_id}; "
            "using all cells for coverage-based variant ranking",
            file=sys.stderr,
        )
        annotations = {cell_id: False for cell_id in all_cells}
    paad_cells = {cell for cell, is_cancer in annotations.items() if is_cancer}
    non_paad_annotated = set(annotations) - paad_cells
    highconf = read_high_confidence(args.high_confidence_variants)

    mutated_cells = Counter()
    annotated_mutated = Counter()
    paad_mutated = Counter()
    non_paad_mutated = Counter()
    alt_ge2_cells = Counter()
    observed_alt_sum = Counter()

    with open_text(args.variant_cell_long) as handle:
        for row in csv.DictReader(handle, delimiter="\t"):
            variant_id = row.get("variant_id")
            if variant_id not in highconf or row.get("binary") != "1":
                continue
            cell_id = row.get("cell_id")
            alt = to_int(row.get("alt"))
            mutated_cells[variant_id] += 1
            observed_alt_sum[variant_id] += alt
            if alt >= 2:
                alt_ge2_cells[variant_id] += 1
            if cell_id in annotations:
                annotated_mutated[variant_id] += 1
            if cell_id in paad_cells:
                paad_mutated[variant_id] += 1
            elif cell_id in non_paad_annotated:
                non_paad_mutated[variant_id] += 1

    n_all_cells = len(all_cells)
    n_paad_cells = len(paad_cells)
    n_non_paad_cells = len(non_paad_annotated)
    preliminary_filters = {}
    eligible_variants = set()
    for variant_id, highconf_row in highconf.items():
        n_mutated = mutated_cells[variant_id]
        mutation_fraction = n_mutated / n_all_cells if n_all_cells else 0.0
        total_alt = max(
            observed_alt_sum[variant_id],
            to_int(highconf_row.get("total_alt_count")),
        )
        filters = []
        if n_mutated < args.min_mutated_cells:
            filters.append("low_mutated_cell_count")
        if mutation_fraction > args.max_mutated_fraction:
            filters.append("high_mutated_cell_fraction")
        if total_alt < args.min_total_alt_count:
            filters.append("low_total_alt_count")
        if alt_ge2_cells[variant_id] < args.min_cells_alt_ge2:
            filters.append("weak_per_cell_alt_support")
        preliminary_filters[variant_id] = filters
        if not filters:
            eligible_variants.add(variant_id)

    summary = read_summary(args.sample_summary, args.sample_id)
    (
        paad_covered,
        non_paad_covered,
        paad_mutated_covered,
        non_paad_mutated_covered,
    ) = coverage_adjusted_counts(
        summary,
        eligible_variants,
        all_cells,
        annotations,
        paad_cells,
        args.variant_cell_long,
        args.min_cell_depth,
    )
    ranked_rows = []

    for variant_id, highconf_row in highconf.items():
        n_mutated = mutated_cells[variant_id]
        mutation_fraction = n_mutated / n_all_cells if n_all_cells else 0.0
        total_alt = max(
            observed_alt_sum[variant_id],
            to_int(highconf_row.get("total_alt_count")),
        )
        n_paad_mutated = paad_mutated_covered[variant_id]
        n_other_mutated = non_paad_mutated_covered[variant_id]
        n_paad_covered = paad_covered[variant_id]
        n_other_covered = non_paad_covered[variant_id]
        paad_not_mutated = max(0, n_paad_covered - n_paad_mutated)
        other_not_mutated = max(0, n_other_covered - n_other_mutated)
        paad_or = odds_ratio(
            n_paad_mutated,
            paad_not_mutated,
            n_other_mutated,
            other_not_mutated,
        )
        paad_log2_or = math.log2(paad_or) if paad_or > 0 else 0.0
        tissue_supported = (
            to_int(highconf_row.get("tissue_alt_count")) > 0
            or to_float(highconf_row.get("tissue_vaf")) > 0
        )

        filters = list(preliminary_filters[variant_id])
        covered_total = n_paad_covered + n_other_covered
        mutated_covered_total = n_paad_mutated + n_other_mutated
        covered_mutation_rate = (
            mutated_covered_total / covered_total if covered_total else 0.0
        )
        paad_mutation_rate = (
            n_paad_mutated / n_paad_covered if n_paad_covered else 0.0
        )
        non_paad_mutation_rate = (
            n_other_mutated / n_other_covered if n_other_covered else 0.0
        )
        paad_rate_difference = paad_mutation_rate - non_paad_mutation_rate
        if (
            covered_total >= args.min_paad_covered_cells + args.min_non_paad_covered_cells
            and covered_mutation_rate > args.max_covered_mutation_rate
        ):
            filters.append("high_covered_cell_mutation_rate")
        if covered_total < args.min_covered_cells:
            filters.append("low_covered_cell_count")
        if mutated_covered_total < args.min_covered_mutated_cells:
            filters.append("low_covered_mutated_cell_count")

        global_score = (
            math.log1p(n_mutated)
            + 0.5 * math.log1p(total_alt)
            + 0.5 * math.log1p(alt_ge2_cells[variant_id])
            + 0.5 * math.log1p(covered_total)
            + (1.5 if tissue_supported else 0.0)
        )
        coverage_reliability = min(
            1.0,
            min(n_paad_covered, n_other_covered)
            / max(1, min(args.min_paad_covered_cells, args.min_non_paad_covered_cells)),
        )
        paad_component = (
            math.log1p(n_paad_mutated)
            + coverage_reliability * (
                0.5 * max(0.0, paad_log2_or)
                + 5.0 * max(0.0, paad_rate_difference)
            )
        )
        paad_score = global_score + args.paad_weight * paad_component
        strong_paad_signal = (
            not filters
            and n_paad_mutated >= args.min_paad_mutated_cells
            and n_paad_covered >= args.min_paad_covered_cells
            and n_other_covered >= args.min_non_paad_covered_cells
            and paad_or >= args.min_paad_enrichment
            and non_paad_mutation_rate <= args.max_non_paad_mutation_rate
            and paad_rate_difference >= args.min_paad_rate_difference
        )

        ranked_rows.append({
            "sample_id": args.sample_id,
            "variant_id": variant_id,
            "mutated_cell_count": n_mutated,
            "mutated_cell_fraction": mutation_fraction,
            "annotated_mutated_cell_count": annotated_mutated[variant_id],
            "paad_mutated_cell_count": n_paad_mutated,
            "non_paad_mutated_cell_count": n_other_mutated,
            "paad_covered_cell_count": n_paad_covered,
            "non_paad_covered_cell_count": n_other_covered,
            "covered_mutation_rate": covered_mutation_rate,
            "covered_mutated_cell_count": mutated_covered_total,
            "paad_mutation_rate": paad_mutation_rate,
            "non_paad_mutation_rate": non_paad_mutation_rate,
            "paad_rate_difference": paad_rate_difference,
            "paad_enrichment_OR": paad_or,
            "paad_log2_OR": paad_log2_or,
            "cells_alt_ge2": alt_ge2_cells[variant_id],
            "observed_alt_sum": observed_alt_sum[variant_id],
            "total_alt_count": total_alt,
            "tissue_supported": int(tissue_supported),
            "global_score": global_score,
            "paad_score": paad_score,
            "paad_eligible": int(strong_paad_signal),
            "eligibility_filter": "PASS" if not filters else ";".join(filters),
            "selected": 0,
            "selection_class": "",
            "selection_rank": "",
        })

    eligible = [row for row in ranked_rows if row["eligibility_filter"] == "PASS"]
    paad_hard_filter = truthy(args.paad_hard_filter)
    paad_candidates = sorted(
        (
            row for row in eligible
            if not paad_hard_filter or row["paad_eligible"]
        ),
        key=lambda row: (
            row["paad_score"],
            row["tissue_supported"],
            row["cells_alt_ge2"],
            row["mutated_cell_count"],
            row["variant_id"],
        ),
        reverse=True,
    )
    paad_target = min(
        len(paad_candidates),
        round(args.max_variants * args.paad_marker_fraction),
    )
    selected = paad_candidates[:paad_target]
    selected_ids = {row["variant_id"] for row in selected}

    global_candidates = sorted(
        (row for row in eligible if row["variant_id"] not in selected_ids),
        key=lambda row: (
            row["global_score"],
            row["tissue_supported"],
            row["cells_alt_ge2"],
            row["mutated_cell_count"],
            row["variant_id"],
        ),
        reverse=True,
    )
    selected.extend(global_candidates[: max(0, args.max_variants - len(selected))])

    for rank, row in enumerate(selected, start=1):
        row["selected"] = 1
        row["selection_class"] = (
            "paad_ranked" if row["variant_id"] in selected_ids else "global_fill"
        )
        row["selection_rank"] = rank

    ranked_rows.sort(
        key=lambda row: (
            -row["selected"],
            to_int(row["selection_rank"], 10**9),
            -row["paad_score"],
            row["variant_id"],
        )
    )
    fields = [
        "sample_id", "variant_id", "selected", "selection_rank",
        "selection_class", "eligibility_filter", "mutated_cell_count",
        "mutated_cell_fraction", "annotated_mutated_cell_count",
        "paad_mutated_cell_count", "non_paad_mutated_cell_count",
        "paad_covered_cell_count", "non_paad_covered_cell_count",
        "covered_mutated_cell_count", "covered_mutation_rate", "paad_mutation_rate",
        "non_paad_mutation_rate", "paad_rate_difference",
        "paad_enrichment_OR", "paad_log2_OR", "cells_alt_ge2",
        "observed_alt_sum", "total_alt_count", "tissue_supported",
        "global_score", "paad_score", "paad_eligible",
    ]
    os.makedirs(os.path.dirname(args.output), exist_ok=True)
    with open(args.output, "w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields, delimiter="\t")
        writer.writeheader()
        for row in ranked_rows:
            formatted = dict(row)
            for field in (
                "mutated_cell_fraction", "paad_enrichment_OR",
                "paad_log2_OR", "covered_mutation_rate",
                "paad_mutation_rate", "non_paad_mutation_rate",
                "paad_rate_difference", "global_score", "paad_score",
            ):
                formatted[field] = f"{row[field]:.6g}"
            writer.writerow(formatted)


if __name__ == "__main__":
    main()
