#!/usr/bin/env python3

import csv
import runpy
import sys
import tempfile
import unittest
from pathlib import Path
from unittest import mock


ROOT = Path(__file__).resolve().parents[1]
FIXTURE = ROOT / "tests" / "fixtures" / "sciterna"
SCRIPTS = ROOT / "workflow" / "scripts"


def run_script(path, arguments):
    with mock.patch.object(sys, "argv", [str(path), *arguments]):
        runpy.run_path(str(path), run_name="__main__")


class SCITERNAAdapterTest(unittest.TestCase):
    def test_prepare_and_convert(self):
        with tempfile.TemporaryDirectory(dir=ROOT) as tmp_name:
            tmp = Path(tmp_name)
            input_dir = tmp / "input"
            output_dir = tmp / "standardized"

            run_script(
                SCRIPTS / "prepare_sciterna_input.py",
                [
                    "--variant-cell-long",
                    str(FIXTURE / "VariantCellLong.tsv"),
                    "--ranked-variants",
                    str(FIXTURE / "InformativeVariants.tsv"),
                    "--all-cells",
                    str(FIXTURE / "cells.txt"),
                    "--ref-output",
                    str(input_dir / "ref.csv"),
                    "--alt-output",
                    str(input_dir / "alt.csv"),
                    "--cell-map-output",
                    str(input_dir / "Cells.tsv"),
                    "--variant-map-output",
                    str(input_dir / "Variants.tsv"),
                    "--min-observed-variants",
                    "1",
                    "--max-cells",
                    "10",
                ],
            )

            with open(input_dir / "ref.csv", newline="", encoding="utf-8") as handle:
                ref_rows = list(csv.reader(handle))
            self.assertEqual(ref_rows[0], ["Cell", "chr1:10:A>G", "chr2:20:C>T"])
            self.assertEqual(ref_rows[1], ["cell_B", "8", "7"])

            run_script(
                SCRIPTS / "convert_sciterna_output.py",
                [
                    "--raw-dir",
                    str(FIXTURE / "raw"),
                    "--cell-map",
                    str(input_dir / "Cells.tsv"),
                    "--variant-map",
                    str(input_dir / "Variants.tsv"),
                    "--sample-id",
                    "sample_A",
                    "--edges-output",
                    str(output_dir / "edges.tsv"),
                    "--newick-output",
                    str(output_dir / "tree.nwk"),
                    "--mutation-output",
                    str(output_dir / "mutations.tsv"),
                    "--summary-output",
                    str(output_dir / "summary.tsv"),
                ],
            )

            newick = (output_dir / "tree.nwk").read_text(encoding="utf-8")
            self.assertEqual(
                newick,
                "('cell_A',('cell_B','cell_C')node_3)node_4;\n",
            )
            with open(
                output_dir / "mutations.tsv",
                newline="",
                encoding="utf-8",
            ) as handle:
                mutations = list(csv.DictReader(handle, delimiter="\t"))
            self.assertEqual(
                [row["variant_id"] for row in mutations],
                ["chr1:10:A>G", "chr2:20:C>T"],
            )
            self.assertEqual(
                [row["mutation_node"] for row in mutations],
                ["3", "4"],
            )


if __name__ == "__main__":
    unittest.main()
