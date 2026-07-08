import csv
import importlib.util
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path


ROOT = Path(__file__).resolve().parents[1]
SCRIPTS = ROOT / "workflow" / "scripts"


def load_script(name):
    spec = importlib.util.spec_from_file_location(name, SCRIPTS / f"{name}.py")
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


class AdvancedCloneAdapterTests(unittest.TestCase):
    def test_scgclust_assignment_parser_handles_wrapped_array(self):
        module = load_script("run_scgclust")
        text = (
            "training\nBest cluster silhouette: [0 1 1\n"
            " 2 0] best cluster v_measure: 0.3\n"
        )
        self.assertEqual(module.parse_assignments(text), [0, 1, 1, 2, 0])

    def test_prepare_snv_cnv_inputs_aligns_cells_and_transposes(self):
        with tempfile.TemporaryDirectory() as directory:
            directory = Path(directory)
            binary = directory / "binary.tsv"
            cnv = directory / "cnv.tsv"
            binary.write_text(
                "variant_id\tcell_a\tcell_b\tcell_c\n"
                "v1\t1\t3\t0\n"
                "v2\t0\t1\t1\n",
                encoding="utf-8",
            )
            cnv.write_text(
                "cell_id\tseg1\tseg2\n"
                "cell_c\t1\t2\n"
                "cell_a\t2\t0\n"
                "cell_b\t1\t1\n",
                encoding="utf-8",
            )
            cells = directory / "cells.tsv"
            snv = directory / "snv.tsv"
            cosine = directory / "cosine.tsv"
            labels = directory / "labels.tsv"
            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPTS / "prepare_snv_cnv_inputs.py"),
                    "--binary-matrix", str(binary),
                    "--cnv-profile", str(cnv),
                    "--cells-output", str(cells),
                    "--snv-output", str(snv),
                    "--cnv-output", str(cosine),
                    "--labels-output", str(labels),
                ],
                check=True,
            )
            self.assertEqual(
                snv.read_text(encoding="utf-8").splitlines(),
                ["1\t0", "0\t1", "0\t1"],
            )
            with cells.open(encoding="utf-8") as handle:
                retained_cells = [
                    row["cell_id"]
                    for row in csv.DictReader(handle, delimiter="\t")
                ]
            self.assertEqual(retained_cells, ["cell_a", "cell_b", "cell_c"])

    def test_prepare_phylex_inputs_intersects_variants(self):
        with tempfile.TemporaryDirectory() as directory:
            directory = Path(directory)
            alt = directory / "alt.tsv"
            dp = directory / "dp.tsv"
            bulk = directory / "bulk.tsv"
            alt.write_text(
                "variant_id\tcell_a\tcell_b\nv1\t2\tNA\nv2\t1\t0\n",
                encoding="utf-8",
            )
            dp.write_text(
                "variant_id\tcell_a\tcell_b\nv1\t5\tNA\nv2\t4\t3\n",
                encoding="utf-8",
            )
            bulk.write_text(
                "ID\tb\td\tmajor_cn\tminor_cn\n"
                "v2\t10\t30\t1\t1\n"
                "v3\t5\t20\t1\t1\n",
                encoding="utf-8",
            )
            bulk_out = directory / "prepared_bulk.tsv"
            sc_out = directory / "sc.tsv"
            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPTS / "prepare_phylex_inputs.py"),
                    "--alt-matrix", str(alt),
                    "--dp-matrix", str(dp),
                    "--bulk-input", str(bulk),
                    "--bulk-output", str(bulk_out),
                    "--sc-output", str(sc_out),
                ],
                check=True,
            )
            self.assertIn("v2\t10\t30\t1\t1", bulk_out.read_text())
            self.assertNotIn("v3\t", bulk_out.read_text())
            self.assertEqual(
                sc_out.read_text(encoding="utf-8").splitlines(),
                ["ID\tCell\ta\td", "v2\tcell_a\t3\t4", "v2\tcell_b\t3\t3"],
            )


if __name__ == "__main__":
    unittest.main()
