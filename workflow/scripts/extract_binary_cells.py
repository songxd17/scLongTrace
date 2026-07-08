#!/usr/bin/env python3

import argparse
import csv
import os


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--binary-matrix", required=True)
    parser.add_argument("--output", required=True)
    args = parser.parse_args()

    with open(args.binary_matrix, newline="", encoding="utf-8") as handle:
        cells = next(csv.reader(handle, delimiter="\t"))[1:]
    os.makedirs(os.path.dirname(args.output), exist_ok=True)
    with open(args.output, "w", newline="", encoding="utf-8") as handle:
        writer = csv.writer(handle, delimiter="\t")
        writer.writerow(["cell_index", "cell_id"])
        for index, cell in enumerate(cells):
            writer.writerow([index, cell])


if __name__ == "__main__":
    main()
