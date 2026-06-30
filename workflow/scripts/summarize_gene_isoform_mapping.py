#!/usr/bin/env python3

import argparse
import csv
from collections import Counter, defaultdict


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--input", required=True)
    parser.add_argument("--gene", required=True)
    args = parser.parse_args()

    cells = defaultdict(set)
    paad_cells = defaultdict(set)
    clone_counts = defaultdict(Counter)
    signals = defaultdict(list)

    with open(args.input, newline="", encoding="utf-8") as handle:
        for row in csv.DictReader(handle, delimiter="\t"):
            if row.get("gene_id") != args.gene:
                continue
            transcript = row["transcript_id"]
            cell = row["cell_id"]
            cells[transcript].add(cell)
            if row.get("cell_type") == "PAAD" or row.get("is_cancer_cell", "").lower() in {"yes", "true", "1"}:
                paad_cells[transcript].add(cell)
            clone_counts[transcript][row.get("clone_id", "")] += 1
            try:
                signals[transcript].append(float(row.get("expr_value", "")))
            except ValueError:
                pass

    writer = csv.writer(__import__("sys").stdout, delimiter="\t", lineterminator="\n")
    writer.writerow(
        [
            "transcript_id",
            "n_positive_cells",
            "n_paad_cells",
            "paad_fraction",
            "mean_signal",
            "clone_counts",
        ]
    )
    for transcript in sorted(cells):
        n_cells = len(cells[transcript])
        n_paad = len(paad_cells[transcript])
        values = signals[transcript]
        writer.writerow(
            [
                transcript,
                n_cells,
                n_paad,
                f"{n_paad / n_cells:.6g}" if n_cells else "0",
                f"{sum(values) / len(values):.6g}" if values else "",
                ";".join(f"{clone}:{count}" for clone, count in clone_counts[transcript].most_common()),
            ]
        )


if __name__ == "__main__":
    main()
