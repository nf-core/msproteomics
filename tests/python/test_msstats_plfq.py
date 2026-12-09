"""Tests for bin/msstats_plfq.R: the input read (read_msstats_input) and the MSstats contrast matrix
(parse_contrasts), run with Rscript without MSstats."""

import csv
import io
import os
import shutil
import subprocess
import tempfile
import unittest
from pathlib import Path

SCRIPT = Path(__file__).resolve().parents[2] / "bin" / "msstats_plfq.R"

# Skipped without Rscript, except in CI (CI set, as in GitHub Actions), where they run and fail without it
requires_rscript = unittest.skipUnless(shutil.which("Rscript") or os.environ.get("CI"), "Rscript not installed")

# Evaluates only the script's function definitions (the script itself loads MSstats and reads its input
# at top level).
LOAD_FUNCTIONS = r"""
a <- commandArgs(trailingOnly = TRUE)
for (e in parse(a[1])) {
    if (is.call(e) && identical(e[[1]], as.name("<-")) && is.call(e[[3]]) && identical(e[[3]][[1]], as.name("function"))) {
        eval(e, globalenv())
    }
}
"""

# Prints parse_contrasts' matrix as CSV with its row names.
DRIVER = LOAD_FUNCTIONS + r"""
lvls <- strsplit(a[3], ",")[[1]]
control_str <- a[4]
# capture.output keeps parse_contrasts' own prints out of the CSV on stdout
invisible(capture.output(x <- parse_contrasts(l = length(lvls), contrast_str = a[2], lvls = lvls)))
write.csv(x)
"""

# Reads an MSstats input CSV with read_msstats_input and prints parse_contrasts' pairwise matrix of its
# Condition levels, the script's steps from its input to the contrasts.
READ_DRIVER = LOAD_FUNCTIONS + r"""
lvls <- levels(as.factor(read_msstats_input(a[2])$Condition))
control_str <- a[3]
invisible(capture.output(x <- parse_contrasts(l = length(lvls), contrast_str = "pairwise", lvls = lvls)))
write.csv(x)
"""

# Header of the MSSTATS input (QUANTMSUTILS_DIANN2MZTAB's msstats_in.csv)
MSSTATS_IN_HEADER = (
    "ProteinName,PeptideSequence,PrecursorCharge,Intensity,Run,FragmentIon,ProductCharge,IsotopeLabelType,"
    "Condition,BioReplicate,Fraction"
)


@requires_rscript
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


@requires_rscript
class TestReadInput(unittest.TestCase):
    """read_msstats_input keeps the Condition names, so --ref_condition finds its level."""

    def contrasts(self, conditions, control):
        with tempfile.TemporaryDirectory() as tmp:
            table = Path(tmp) / "msstats_in.csv"
            lines = [MSSTATS_IN_HEADER] + [
                f"P1,PEPTIDEK,2,1000.0,run{i},NA,0,L,{condition},{i},1" for i, condition in enumerate(conditions, 1)
            ]
            table.write_text("\n".join(lines) + "\n")
            out = subprocess.run(
                ["Rscript", "--vanilla", "-e", READ_DRIVER, str(SCRIPT), str(table), control],
                capture_output=True,
                text=True,
            )
        self.assertEqual(out.returncode, 0, out.stderr)
        rows = list(csv.reader(io.StringIO(out.stdout)))
        return rows[0][1:], {row[0]: [int(v) for v in row[1:]] for row in rows[1:]}

    def test_conditions_t_and_f_keep_their_names(self):
        self.assertEqual(self.contrasts(["T", "T", "F", "F"], "T"), (["F", "T"], {"F-T": [1, -1]}))

    def test_zero_padded_conditions_keep_their_names(self):
        self.assertEqual(self.contrasts(["01", "01", "02", "02"], "01"), (["01", "02"], {"02-01": [-1, 1]}))
