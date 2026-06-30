#!/usr/bin/env python3

import argparse
import csv
from collections import Counter


def yes(value):
    return str(value or "").strip().lower() == "yes"


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--input", required=True)
    parser.add_argument("--output", required=True)
    args = parser.parse_args()

    with open(args.input, newline="", encoding="utf-8-sig") as inp:
        reader = csv.DictReader(inp, delimiter="\t")
        rows = [
            row
            for row in reader
            if yes(row.get("MAS_result_exists"))
            and (
                yes(row.get("effective_blood_WGS_exists"))
                or yes(row.get("tissue_WGS_exists"))
            )
        ]
        fieldnames = reader.fieldnames

    with open(args.output, "w", newline="", encoding="utf-8") as out:
        writer = csv.DictWriter(out, fieldnames=fieldnames, delimiter="\t")
        writer.writeheader()
        writer.writerows(rows)

    batches = Counter(row.get("MAS_batch", "") for row in rows)
    pairings = Counter(row.get("effective_pairing_class", "") for row in rows)
    print(f"selected_samples={len(rows)}")
    print("batches=" + ",".join(f"{key}:{value}" for key, value in sorted(batches.items())))
    print("pairings=" + ",".join(f"{key}:{value}" for key, value in sorted(pairings.items())))


if __name__ == "__main__":
    main()
