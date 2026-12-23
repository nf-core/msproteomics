"""Test the DIA-NN design, report and MSstatsConvert boundary in R."""

import os
import shutil
import subprocess
import unittest
from pathlib import Path

SCRIPT = Path(__file__).resolve().parents[2] / "bin" / "msstats_diann.R"

SETUP = r"""
source(commandArgs(trailingOnly = TRUE)[1])
design <- tempfile()
report <- tempfile()
write_design <- function(files, samples) {
    writeLines(c("Fraction_Group\tFraction\tSpectra_Filepath\tLabel\tSample", files, "",
                 "Sample\tMSstats_Condition\tMSstats_BioReplicate", samples), design)
}
files <- c("1\t1\t001.mzML\t1\t1", "1\t1\t002.mzML\t1\t2")
samples <- c("2\t01\t007", "1\t1\t008")
write_design(files, samples)
raw <- data.frame(Run = c("002", "001", "decoy"), Protein.Names = "P_YEAST",
                  Modified.Sequence = "PEPTIDE", Stripped.Sequence = "PEPTIDE", Precursor.Charge = 2,
                  Fragment.Quant.Corrected = "101;200;", Fragment.Info = "y3;y5;", Q.Value = 0.001,
                  Lib.Q.Value = 0.002, Lib.PG.Q.Value = 0.003, Global.Q.Value = 0.004,
                  Global.PG.Q.Value = 0.005, Decoy = c(0, 0, 1), Precursor.Quantity = 999)
write_report <- function(x) write.table(x, report, sep = "\t", quote = FALSE, row.names = FALSE)
write_report(raw)
"""

# Exercise the converter interface without requiring a Bioconductor installation.
# Use the actual fread when available, otherwise emulate its column selection in base R.
MOCK = r"""
have_fread <- requireNamespace("data.table", quietly = TRUE)
fake_convert <- function(input, annotation, MBR, quantificationColumn,
                         removeProtein_with1Feature, removeFewMeasurements) {
    stopifnot(identical(MBR, expected_mbr), quantificationColumn == "FragmentQuantCorrected",
              !removeProtein_with1Feature, removeFewMeasurements,
              identical(input$Run, c("002", "001")), identical(annotation$Run, c("001", "002")),
              nrow(input) == 2, all(input$Fragment.Quant.Corrected == "101;200;"),
              all(input$Fragment.Info == "y3;y5;"), all(input$Protein.Names == "P_YEAST"),
              !"Precursor.Quantity" %in% names(input), !"Decoy" %in% names(input),
              ("Lib.PG.Q.Value" %in% names(input)) == MBR, ("Global.PG.Q.Value" %in% names(input)) != MBR)
    annotation[match(input$Run, annotation$Run), ]
}
fake_fread <- function(file, select, colClasses, ...) {
    stopifnot("Run" %in% colClasses$character)
    read.delim(file, colClasses = "character")[select]
}
`::` <- function(pkg, name) {
    pkg <- as.character(substitute(pkg))
    name <- as.character(substitute(name))
    if (pkg == "MSstatsConvert" && name == "DIANNtoMSstatsFormat") return(fake_convert)
    if (!have_fread && pkg == "data.table" && name == "fread") return(fake_fread)
    getExportedValue(pkg, name)
}
expected_mbr <- TRUE
"""


@unittest.skipUnless(shutil.which("Rscript") or os.environ.get("CI"), "Rscript not installed")
class TestDIANN(unittest.TestCase):
    def run_r(self, code, error=None):
        out = subprocess.run(
            ["Rscript", "--vanilla", "-e", SETUP + code, str(SCRIPT)],
            capture_output=True,
            text=True,
        )
        if out.returncode == 77:
            self.skipTest("MSstatsConvert and its DIA-NN example are required")
        if error:
            self.assertNotEqual(out.returncode, 0)
            self.assertIn(error, out.stderr)
        else:
            self.assertEqual(out.returncode, 0, out.stderr)

    def test_match_run_to_sample_and_preserve_identifiers(self):
        self.run_r(
            MOCK
            + r"""
x <- convert_diann(report, design, FALSE, TRUE)
stopifnot(identical(x$Run, c("002", "001")), identical(x$Condition, c("01", "1")),
          identical(x$BioReplicate, c("007", "008")))
expected_mbr <- FALSE
y <- convert_diann(report, design, FALSE, TRUE, mbr = FALSE)
stopifnot(identical(x, y))
"""
        )

    def test_single_run_and_repeated_subject(self):
        self.run_r(
            r"""
write_design(files[1], samples[2])
x <- read_diann_design(design)
stopifnot(nrow(x) == 1, x$Run == "001", x$BioReplicate == "008")
write_design(files, sub("007", "008", samples))
stopifnot(identical(read_diann_design(design)$BioReplicate, c("008", "008")))
"""
        )

    def test_native_script_passes_design_and_arguments(self):
        self.run_r(
            MOCK
            + r"""
main <- file.path(dirname(commandArgs(trailingOnly = TRUE)[1]), "msstats_plfq.R")
helper <- commandArgs(trailingOnly = TRUE)[1]
setwd(tempdir())
invisible(file.copy(helper, "msstats_diann.R"))
invisible(file.copy(design, "experimental_design.tsv"))
require <- function(...) TRUE
expected_mbr <- FALSE
commandArgs <- function(trailingOnly) {
    c(report, "pairwise", "", "false", "true", "all", "TMP", "native", "0.05",
      "none", "false", "5", "--input-format=diann", "--diann-mbr=false")
}
dataProcess <- function(quant, censoredInt, featureSubset, summaryMethod, normalization, MBimpute, n_top_feature) {
    stopifnot(identical(quant$Run, c("002", "001")), identical(quant$Condition, c("01", "1")),
              !normalization, !MBimpute, n_top_feature == 5L, featureSubset == "all")
    quit(status = 0)
}
source(main)
stop("Native route did not reach dataProcess")
"""
        )

    def test_native_name_collision_fails_before_conversion(self):
        self.run_r(
            MOCK
            + r"""
main <- file.path(dirname(commandArgs(trailingOnly = TRUE)[1]), "msstats_plfq.R")
helper <- commandArgs(trailingOnly = TRUE)[1]
setwd(tempdir())
invisible(file.copy(helper, "msstats_diann.R"))
write_design(c("1\t1\ta.1.mzML\t1\t1", "1\t1\ta1.mzML\t1\t2"), samples)
invisible(file.copy(design, "experimental_design.tsv"))
require <- function(...) TRUE
commandArgs <- function(trailingOnly) {
    c(report, "pairwise", "", "false", "true", "all", "TMP", "native", "0.05", "--input-format=diann")
}
source(main)
""",
            "would merge distinct runs: a.1, a1",
        )

    def test_invalid_design(self):
        for setup, error in [
            ('write_design(files, samples[1])', "absent from the sample table"),
            ('write_design(files, c(samples, samples[1]))', "Duplicate Sample"),
            ('write_design(rep(files[1], 2), samples)', "Duplicate DIA-NN Run"),
            ('write_design(files, sub("007", " ", samples))', "MSstats_BioReplicate"),
            ('write_design(files, sub("01", " ", samples))', "MSstats_Condition"),
            (r'write_design(c(files[1], "1\t2\t002.mzML\t1\t2"), samples)', "--diann_msstats_input quantms"),
        ]:
            with self.subTest(setup=setup):
                self.run_r(setup + "\nread_diann_design(design)", error)

    def test_invalid_report(self):
        for setup, error in [
            ('raw$Run[1] <- "unknown"', "absent from the experimental design: unknown"),
            ("raw <- raw[1, ]", "absent from the DIA-NN report: 001"),
            ("raw$Fragment.Quant.Corrected <- NULL", "missing required columns: Fragment.Quant.Corrected"),
            ("raw$Lib.PG.Q.Value <- NULL", "missing required columns: Lib.PG.Q.Value"),
            ("raw$Decoy <- 1", "no target rows"),
        ]:
            with self.subTest(setup=setup):
                self.run_r(MOCK + setup + "\nwrite_report(raw)\nconvert_diann(report, design, FALSE, TRUE)", error)

    def test_official_msstatsconvert_example(self):
        self.run_r(
            r"""
path <- system.file("tinytest/raw_data/DIANN", package = "MSstatsConvert")
if (!nzchar(path)) quit(status = 77)
a <- read.csv(file.path(path, "annotation.csv"), colClasses = "character")
input <- data.table::fread(file.path(path, "diann_input.tsv"), data.table = FALSE)
write_report(input)
write_design(paste(1, 1, paste0(a$Run, ".mzML"), 1, seq_len(nrow(a)), sep = "\t"),
             paste(seq_len(nrow(a)), a$Condition, a$BioReplicate, sep = "\t"))
setwd(tempdir())
result <- convert_diann(report, design, TRUE, TRUE, mbr = FALSE)
expected <- MSstatsConvert::DIANNtoMSstatsFormat(input, a, MBR = FALSE)
stopifnot(nrow(result) > 0, setequal(names(result), names(expected)),
          all(vapply(names(result), function(k) identical(as.character(result[[k]]), as.character(expected[[k]])), TRUE)))
"""
        )
