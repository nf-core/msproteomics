"""Tests for bin/msstats_plfq.R: the MSstats contrast matrix (parse_contrasts), run with Rscript without MSstats."""

import csv
import io
import shutil
import subprocess
import unittest
from pathlib import Path

SCRIPT = Path(__file__).resolve().parents[2] / "bin" / "msstats_plfq.R"

# Evaluates only the script's function definitions (the script itself loads MSstats and reads its input
# at top level), then prints parse_contrasts' matrix as CSV with its row names.
DRIVER = r"""
a <- commandArgs(trailingOnly = TRUE)
for (e in parse(a[1])) {
    if (is.call(e) && identical(e[[1]], as.name("<-")) && is.call(e[[3]]) && identical(e[[3]][[1]], as.name("function"))) {
        eval(e, globalenv())
    }
}
lvls <- strsplit(a[3], ",")[[1]]
control_str <- a[4]
# capture.output keeps parse_contrasts' own prints out of the CSV on stdout
invisible(capture.output(x <- parse_contrasts(l = length(lvls), contrast_str = a[2], lvls = lvls)))
write.csv(x)
"""


@unittest.skipUnless(shutil.which("Rscript"), "Rscript not installed")
class TestParseContrasts(unittest.TestCase):
    def contrasts(self, contrast_str, levels, control):
        out = subprocess.run(
            ["Rscript", "--vanilla", "-e", DRIVER, str(SCRIPT), contrast_str, ",".join(levels), control],
            capture_output=True,
            text=True,
        )
        self.assertEqual(out.returncode, 0, out.stderr)
        rows = list(csv.reader(io.StringIO(out.stdout)))
        self.assertEqual(rows[0][1:], levels)
        return {row[0]: [int(v) for v in row[1:]] for row in rows[1:]}

    def test_pairwise_without_reference_is_every_pair(self):
        self.assertEqual(
            self.contrasts("pairwise", ["A", "B", "C"], ""),
            {"A-B": [1, -1, 0], "A-C": [1, 0, -1], "B-C": [0, 1, -1]},
        )

    def test_reference_condition_compares_every_other_condition_with_it(self):
        # --ref_condition B: each other condition minus B (this stopped with "object 'i' not found")
        self.assertEqual(
            self.contrasts("pairwise", ["A", "B", "C"], "B"),
            {"A-B": [1, -1, 0], "C-B": [0, -1, 1]},
        )

    def test_reference_condition_first_level(self):
        self.assertEqual(
            self.contrasts("pairwise", ["ctrl", "t1", "t2"], "ctrl"),
            {"t1-ctrl": [-1, 1, 0], "t2-ctrl": [-1, 0, 1]},
        )

    def test_explicit_contrasts(self):
        self.assertEqual(self.contrasts("B-A;C-A", ["A", "B", "C"], ""), {"B-A": [-1, 1, 0], "C-A": [-1, 0, 1]})
