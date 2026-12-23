"""Tests for bin/msstats_plfq.R: the input read (read_msstats_input), the MSstats contrast matrix
(parse_contrasts), the dataProcess options (dataprocess_options) and the protein-level table (write_protein_level),
run with Rscript without MSstats; and whole runs of the script, which need the MSstats package (TestScriptRun)."""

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

# Prints dataprocess_options() of the script arguments given after the script path, one name=value line each.
OPTIONS_DRIVER = LOAD_FUNCTIONS + r"""
o <- dataprocess_options(a[-1])
cat(paste0(names(o), "=", vapply(o, as.character, ""), collapse = "\n"), "\n")
"""

# Writes a two-row ProteinLevelData-like table with write_protein_level under the prefix a[2].
PROTEIN_LEVEL_DRIVER = LOAD_FUNCTIONS + r"""
d <- data.frame(RUN = factor(c(1, 2)), Protein = c("P1", "P1"), LogIntensities = c(20.5, NA),
                originalRUN = c("ctrl_1", "trt_1"), GROUP = c("ctrl", "trt"), SUBJECT = c("1", "2"),
                NumMeasuredFeature = c(3L, 0L), NumImputedFeature = c(0L, 0L))
cat(write_protein_level(d, a[2]))
"""

# Header of the MSSTATS input (QUANTMSUTILS_DIANN2MZTAB's msstats_in.csv)
MSSTATS_IN_HEADER = (
    "ProteinName,PeptideSequence,PrecursorCharge,Intensity,Run,FragmentIon,ProductCharge,IsotopeLabelType,"
    "Condition,BioReplicate,Fraction"
)


@requires_rscript
class TestParseContrasts(unittest.TestCase):
    def run_contrasts(self, contrast_str, levels, control):
        return subprocess.run(
            ["Rscript", "--vanilla", "-e", DRIVER, str(SCRIPT), contrast_str, ",".join(levels), control],
            capture_output=True,
            text=True,
        )

    def contrasts(self, contrast_str, levels, control):
        out = self.run_contrasts(contrast_str, levels, control)
        self.assertEqual(out.returncode, 0, out.stderr)
        rows = list(csv.reader(io.StringIO(out.stdout)))
        self.assertEqual(rows[0][1:], levels)
        return {row[0]: [float(v) for v in row[1:]] for row in rows[1:]}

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

    def test_explicit_contrast_keeps_literal_punctuation(self):
        self.assertEqual(self.contrasts("O'Brien-$WT", ["$WT", "O'Brien"], ""), {"O'Brien-$WT": [-1, 1]})

    def test_explicit_contrasts_numeric_conditions(self):
        # R read "2-1" as the number 1, a row of 1s that compares nothing
        self.assertEqual(
            self.contrasts("2-1;3-1", ["1", "2", "3"], ""), {"2-1": [-1, 1, 0], "3-1": [-1, 0, 1]}
        )

    def test_numeric_condition_names_and_scalar_weights(self):
        self.assertEqual(
            self.contrasts("(2+3)/2-1;2*2-1;3*0.5-1", ["1", "2", "3"], ""),
            {"(2+3)/2-1": [-1, 0.5, 0.5], "2*2-1": [-1, 2, 0], "3*0.5-1": [-1, 0, 0.5]},
        )
        self.assertEqual(
            self.contrasts("1e-2*2-1;E-2", ["1", "2", "E"], ""),
            {"1e-2*2-1": [-1, 0.01, 0], "E-2": [0, -1, 1]},
        )
        self.assertEqual(
            self.contrasts("(B+C) / 2-A;(B-C)*2", ["A", "B", "C", "2"], ""),
            {"(B+C) / 2-A": [-1, 0.5, 0.5, 0], "(B-C)*2": [0, 2, -2, 0]},
        )

    def test_explicit_contrasts_reject_unknown_labels_and_invalid_weights(self):
        for contrast in ("4-1", "TRUE-1", "(2-1)/0", "(2-1)/(1/0)", "(2-1)/1e309", "A*B", "A/B"):
            with self.subTest(contrast=contrast):
                out = self.run_contrasts(contrast, ["1", "2", "3", "A", "B"], "")
                self.assertNotEqual(out.returncode, 0)
                self.assertIn("conditions: 1, 2, 3, A, B", out.stderr)

    def test_explicit_contrasts_reject_malformed_expressions(self):
        for contrast in ("A-B;", "A-B;;B-A", "A-B\nB-A", "A-B # ignored", "A-(", "abs(A-B)"):
            with self.subTest(contrast=contrast):
                out = self.run_contrasts(contrast, ["A", "B"], "")
                self.assertNotEqual(out.returncode, 0)
        out = self.run_contrasts("A-B", ["A", "", "B"], "")
        self.assertNotEqual(out.returncode, 0)
        self.assertIn("Condition names must be nonempty", out.stderr)

    def test_explicit_contrasts_logical_conditions(self):
        # R read "TRUE-FALSE" as TRUE - FALSE = 1
        self.assertEqual(self.contrasts("TRUE-FALSE", ["FALSE", "TRUE", "x"], ""), {"TRUE-FALSE": [-1, 1, 0]})

    def test_explicit_contrasts_conditions_that_are_not_r_names(self):
        # "10uM-0uM" stopped with a parse error; conditions containing '-' match longest name first
        self.assertEqual(
            self.contrasts("10uM-0uM;(10uM+1uM)/2-0uM", ["0uM", "1uM", "10uM"], ""),
            {"10uM-0uM": [-1, 0, 1], "(10uM+1uM)/2-0uM": [-1, 0.5, 0.5]},
        )
        self.assertEqual(self.contrasts("WT-1 - KO-1", ["KO-1", "WT-1", "WT"], ""), {"WT-1 - KO-1": [-1, 1, 0]})

    def test_explicit_contrast_naming_no_condition_stops(self):
        out = self.run_contrasts("A-pi", ["A", "B"], "")
        self.assertNotEqual(out.returncode, 0)
        self.assertIn("'pi', not a condition of the input", out.stderr)
        out = self.run_contrasts("1", ["A", "B"], "")
        self.assertNotEqual(out.returncode, 0)
        self.assertIn("names no condition of the input", out.stderr)


@requires_rscript
class TestRunNames(unittest.TestCase):
    def test_restore_original_runs_after_reordering_and_filtering(self):
        code = LOAD_FUNCTIONS + r"""
original <- c("a.1", "A+B", "01", "1", "run#2", "x[1]", "x 2%", "y/z")
lookup <- original_run_names(c(original, original[1]))
stopifnot(identical(restore_run_names(c("01", "a1", "1", "a1", "AB"), lookup),
                    c("01", "a.1", "1", "a.1", "A+B")))
stopifnot(inherits(try(restore_run_names("unknown", lookup), silent = TRUE), "try-error"))
stopifnot(inherits(try(original_run_names("..."), silent = TRUE), "try-error"))
if (requireNamespace("MSstatsConvert", quietly = TRUE)) {
    standardize <- getFromNamespace(".standardizeColnames", "MSstatsConvert")
    stopifnot(identical(restore_run_names(standardize(original), lookup), original))
}
"""
        result = subprocess.run(["Rscript", "--vanilla", "-e", code, str(SCRIPT)], capture_output=True, text=True)
        self.assertEqual(result.returncode, 0, result.stderr)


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


@requires_rscript
class TestDataprocessOptions(unittest.TestCase):
    """dataprocess_options reads arguments 10-12 (normalization, MBimpute, n_top_feature); MSstats' defaults
    when they are missing, so the summaries of a run without them do not change."""

    def options(self, *extra):
        args = ["in.csv", "pairwise", "", "true", "true", "top3", "TMP", "out", "0.05", *extra]
        return subprocess.run(
            ["Rscript", "--vanilla", "-e", OPTIONS_DRIVER, str(SCRIPT), *args], capture_output=True, text=True
        )

    def parsed(self, *extra):
        out = self.options(*extra)
        self.assertEqual(out.returncode, 0, out.stderr)
        return dict(line.strip().split("=", 1) for line in out.stdout.strip().splitlines())

    def test_defaults_are_msstats_defaults(self):
        expected = {"normalization": "equalizeMedians", "MBimpute": "TRUE", "n_top_feature": "3"}
        self.assertEqual(self.parsed(), expected)
        self.assertEqual(self.parsed("", "", ""), expected)

    def test_given_values(self):
        self.assertEqual(
            self.parsed("none", "false", "5"), {"normalization": "FALSE", "MBimpute": "FALSE", "n_top_feature": "5"}
        )
        self.assertEqual(self.parsed("equalizeMedians", "TRUE", "1")["MBimpute"], "TRUE")

    def test_invalid_values_stop(self):
        cases = {
            ("quantile", "true", "3"): "normalization 'quantile' is not one of equalizeMedians, none",
            ("globalStandards", "true", "3"): "normalization 'globalStandards' is not one of",
            ("equalizeMedians", "yes", "3"): "MBimpute 'yes' is not true or false",
            ("equalizeMedians", "true", "0"): "n_top_feature '0' is not a positive integer",
            ("equalizeMedians", "true", "2.5"): "n_top_feature '2.5' is not a positive integer",
        }
        for extra, message in cases.items():
            with self.subTest(extra=extra):
                out = self.options(*extra)
                self.assertNotEqual(out.returncode, 0)
                self.assertIn(message, out.stderr)


@requires_rscript
class TestWriteProteinLevel(unittest.TestCase):
    def test_tab_separated_with_header_and_na(self):
        with tempfile.TemporaryDirectory() as tmp:
            prefix = str(Path(tmp) / "exp")
            out = subprocess.run(
                ["Rscript", "--vanilla", "-e", PROTEIN_LEVEL_DRIVER, str(SCRIPT), prefix],
                capture_output=True,
                text=True,
            )
            self.assertEqual(out.returncode, 0, out.stderr)
            self.assertEqual(out.stdout, prefix + "_protein_level.csv")
            rows = list(csv.DictReader(open(prefix + "_protein_level.csv"), delimiter="\t"))
        self.assertEqual([r["originalRUN"] for r in rows], ["ctrl_1", "trt_1"])
        self.assertEqual([r["LogIntensities"] for r in rows], ["20.5", "NA"])
        self.assertEqual(rows[0]["GROUP"], "ctrl")


def has_msstats():
    if not shutil.which("Rscript"):
        return False
    probe = subprocess.run(
        ["Rscript", "--vanilla", "-e", 'quit(status = !requireNamespace("MSstats", quietly = TRUE))'],
        capture_output=True,
    )
    return probe.returncode == 0


def msstats_input(path, conditions, runs_per_condition=3, proteins=12, peptides=4, seed=11):
    """An MSstats input with log-normal intensities, a 2-fold change in the first 3 proteins of the last
    condition and about 8% missing values."""
    import random

    rng = random.Random(seed)
    lines = [MSSTATS_IN_HEADER]
    runs = [(c, r) for c in conditions for r in range(1, runs_per_condition + 1)]
    for p in range(1, proteins + 1):
        base = rng.uniform(18, 26)
        for k in range(peptides):
            offset = rng.gauss(0, 1)
            for i, (condition, rep) in enumerate(runs):
                if rng.random() < 0.08:
                    continue
                effect = 1.0 if (p <= 3 and condition == conditions[-1]) else 0.0
                intensity = round(2 ** (base + offset + effect + rng.gauss(0, 0.3)))
                lines.append(
                    f"P{p:03d},PEP{p:03d}K{k},2,{intensity},{condition}_{rep},NA,0,L,{condition},{i + 1},1"
                )
    Path(path).write_text("\n".join(lines) + "\n")


@unittest.skipUnless(has_msstats(), "MSstats not installed")
class TestScriptRun(unittest.TestCase):
    """The whole script with MSstats: the protein-level table, a one-condition design and the options."""

    def run_script(self, tmp, conditions, *extra, feature_subset="top3"):
        table = Path(tmp) / "exp.csv"
        msstats_input(table, conditions)
        args = [str(table), "pairwise", "", "true", "true", feature_subset, "TMP", str(Path(tmp) / "exp"), "0.05"]
        out = subprocess.run(["Rscript", str(SCRIPT), *args, *extra], capture_output=True, text=True, cwd=tmp)
        self.assertEqual(out.returncode, 0, out.stdout + out.stderr)
        return out

    def table(self, path):
        return list(csv.DictReader(open(path), delimiter="\t"))

    def test_protein_level_table_and_unchanged_comparisons(self):
        with tempfile.TemporaryDirectory() as default, tempfile.TemporaryDirectory() as explicit:
            self.run_script(default, ["ctrl", "trt"])
            self.run_script(explicit, ["ctrl", "trt"], "equalizeMedians", "true", "3")
            protein = self.table(Path(default) / "exp_protein_level.csv")
            self.assertEqual(len(protein), 12 * 6)
            self.assertEqual({r["GROUP"] for r in protein}, {"ctrl", "trt"})
            for column in ("LogIntensities", "SUBJECT", "NumMeasuredFeature", "NumImputedFeature"):
                self.assertIn(column, protein[0])
            # the defaults are MSstats' own: giving them changes nothing
            self.assertEqual(
                (Path(default) / "exp_comparisons.csv").read_text(),
                (Path(explicit) / "exp_comparisons.csv").read_text(),
            )
            comparisons = {r["Protein"]: r for r in self.table(Path(default) / "exp_comparisons.csv")}
            # ctrl-trt for the 3 proteins with a 2-fold increase in trt
            for protein_name in ("P001", "P002", "P003"):
                self.assertLess(float(comparisons[protein_name]["log2FC"]), -0.5)

    def test_one_condition_writes_protein_level_and_no_comparisons(self):
        with tempfile.TemporaryDirectory() as tmp:
            out = self.run_script(tmp, ["ctrl"])
            self.assertIn("Only 1 condition found", out.stdout)
            self.assertEqual(len(self.table(Path(tmp) / "exp_protein_level.csv")), 12 * 3)
            self.assertEqual((Path(tmp) / "exp_comparisons.csv").read_text().strip(), '""')

    def test_options_reach_dataprocess(self):
        with tempfile.TemporaryDirectory() as tmp:
            self.run_script(tmp, ["ctrl", "trt"], "none", "false", "2", feature_subset="topN")
            protein = self.table(Path(tmp) / "exp_protein_level.csv")
        self.assertEqual({r["NumImputedFeature"] for r in protein}, {"0"})
        self.assertLessEqual(max(int(r["NumMeasuredFeature"]) for r in protein), 2)
