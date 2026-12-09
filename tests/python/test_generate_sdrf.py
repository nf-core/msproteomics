"""Tests for bin/generate_sdrf.py: the bookkeeping SDRF uses FragPipe's organism guess."""

import csv
import importlib.util
import sys
import tempfile
import unittest
from pathlib import Path

BIN = Path(__file__).resolve().parents[2] / "bin"
sys.path.insert(0, str(BIN))
_spec = importlib.util.spec_from_file_location("generate_sdrf", BIN / "generate_sdrf.py")
gs = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(gs)
FIXTURES = Path(__file__).resolve().parents[1] / "fixtures" / "iproteomes"


class TestOrganism(unittest.TestCase):
    def organism_column(self, organism: str, database: Path) -> list[str]:
        with tempfile.TemporaryDirectory() as tmp:
            sheet = Path(tmp) / "s.csv"
            sheet.write_text("sample,spectra,condition\nA,a.mzML,c1\nB,b.mzML,c2\n")
            out = Path(tmp) / "out.sdrf.tsv"
            gs.generate_sdrf(str(sheet), {"organism": organism}, str(out), str(database))
            with open(out, newline="") as fh:
                return [r["characteristics[organism]"] for r in csv.DictReader(fh, delimiter="\t")]

    def test_given_organism_is_written_as_is(self):
        self.assertEqual(self.organism_column("Mus musculus", FIXTURES / "organisms.fasta"), ["Mus musculus"] * 2)

    def test_empty_organism_takes_the_most_frequent_os_of_the_database(self):
        self.assertEqual(self.organism_column("", FIXTURES / "organisms.fasta"), ["Saccharomyces cerevisiae"] * 2)

    def test_database_without_os_gives_not_available(self):
        self.assertEqual(self.organism_column("", FIXTURES / "test.fasta"), ["not available"] * 2)

    def test_guess_is_the_fragpipe_sdrf_implementation(self):
        self.assertIs(gs.fragpipe_sdrf.guess_organism, sys.modules["fragpipe_sdrf"].guess_organism)


if __name__ == "__main__":
    unittest.main()


class TestFraction(unittest.TestCase):
    """comment[fraction identifier] is the samplesheet fraction, 1 when blank or absent (parseSamplesheet)."""

    def fractions(self, samplesheet):
        with tempfile.TemporaryDirectory() as tmp:
            sheet = Path(tmp) / "s.csv"
            sheet.write_text(samplesheet)
            out = Path(tmp) / "out.sdrf.tsv"
            gs.generate_sdrf(str(sheet), {"organism": "Homo sapiens"}, str(out), str(FIXTURES / "test.fasta"))
            with open(out, newline="") as fh:
                return [r["comment[fraction identifier]"] for r in csv.DictReader(fh, delimiter="\t")]

    def test_blank_fraction_cell_is_fraction_1(self):
        self.assertEqual(self.fractions("sample,spectra,fraction\nA,a.mzML,\nB,b.mzML,2\n"), ["1", "2"])

    def test_no_fraction_column_is_fraction_1(self):
        self.assertEqual(self.fractions("sample,spectra\nA,a.mzML\n"), ["1"])


class TestDataFile(unittest.TestCase):
    """comment[data file] is the decompressed run file (what DIA-NN / FragPipe and qpx name the run)."""

    # assets/schema_input.json spectra pattern: format and optional archive suffix
    FORMATS = ["raw", "RAW", "mzML", "mzXML", "mgf", "mzBIN", "d", "dia"]
    ARCHIVES = ["", ".gz", ".tar", ".tar.gz", ".zip"]

    def columns(self, spectra: str) -> dict:
        with tempfile.TemporaryDirectory() as tmp:
            sheet = Path(tmp) / "s.csv"
            sheet.write_text(f"sample,spectra,condition\nA,{spectra},c1\n")
            out = Path(tmp) / "out.sdrf.tsv"
            gs.generate_sdrf(str(sheet), {"organism": "Homo sapiens"}, str(out), str(FIXTURES / "test.fasta"))
            with open(out, newline="") as fh:
                return next(csv.DictReader(fh, delimiter="\t"))

    def test_every_schema_combination_names_the_decompressed_file(self):
        import qpx_export_lib

        for fmt in self.FORMATS:
            for archive in self.ARCHIVES:
                with self.subTest(fmt=fmt, archive=archive):
                    row = self.columns(f"s3://bucket/run/sample.{fmt}{archive}")
                    self.assertEqual(row["comment[data file]"], f"sample.{fmt}")
                    self.assertEqual(row["comment[file uri]"], f"s3://bucket/run/sample.{fmt}{archive}")
                    # the qpx export's run of the SDRF row is the run the search engine reports
                    expected = "sample" if fmt.lower() in ("raw", "mzml", "mzxml", "mgf", "d", "dia") else f"sample.{fmt}"
                    self.assertEqual(qpx_export_lib.run_file_stem(row["comment[data file]"]), expected)


class TestModifications(unittest.TestCase):
    """--fixed_mods / --variable_mods are comma-separated: one comment[modification parameters] column each."""

    def mod_columns(self, fixed_mods, variable_mods):
        with tempfile.TemporaryDirectory() as tmp:
            sheet = Path(tmp) / "s.csv"
            sheet.write_text("sample,spectra\nA,a.mzML\n")
            out = Path(tmp) / "out.sdrf.tsv"
            params = {"organism": "Homo sapiens", "fixed_mods": fixed_mods, "variable_mods": variable_mods}
            gs.generate_sdrf(str(sheet), params, str(out), str(FIXTURES / "test.fasta"))
            with open(out, newline="") as fh:
                header, row = list(csv.reader(fh, delimiter="\t"))
            self.assertEqual(len(header), len(row))
            return [cell for name, cell in zip(header, row) if name == "comment[modification parameters]"]

    def test_comma_separated_mods_get_one_column_each(self):
        # conf/variants/diaphos.config
        self.assertEqual(
            self.mod_columns("Carbamidomethyl (C)", "Oxidation (M),Phospho (S),Phospho (T),Phospho (Y)"),
            [
                "NT=Carbamidomethyl (C);MT=fixed",
                "NT=Oxidation (M);MT=variable",
                "NT=Phospho (S);MT=variable",
                "NT=Phospho (T);MT=variable",
                "NT=Phospho (Y);MT=variable",
            ],
        )

    def test_one_mod_each_keeps_one_fixed_and_one_variable_column(self):
        self.assertEqual(
            self.mod_columns("Carbamidomethyl (C)", "Oxidation (M)"),
            ["NT=Carbamidomethyl (C);MT=fixed", "NT=Oxidation (M);MT=variable"],
        )

    def test_no_mods_leave_the_fixed_and_variable_columns_empty(self):
        # the pipeline default: no --fixed_mods, --variable_mods 'Oxidation (M)'
        self.assertEqual(self.mod_columns("", "Oxidation (M)"), ["", "NT=Oxidation (M);MT=variable"])
        self.assertEqual(self.mod_columns("", ""), ["", ""])
        self.assertEqual(self.mod_columns(None, " , "), ["", ""])


class TestReplicate(unittest.TestCase):
    """characteristics[biological replicate]: the samplesheet bioreplicate, else one number per sample."""

    def replicates(self, samplesheet):
        with tempfile.TemporaryDirectory() as tmp:
            sheet = Path(tmp) / "s.csv"
            sheet.write_text(samplesheet)
            out = Path(tmp) / "out.sdrf.tsv"
            gs.generate_sdrf(str(sheet), {"organism": "Homo sapiens"}, str(out), str(FIXTURES / "test.fasta"))
            with open(out, newline="") as fh:
                return [r["characteristics[biological replicate]"] for r in csv.DictReader(fh, delimiter="\t")]

    def test_fractions_of_one_sample_share_its_replicate(self):
        sheet = "sample,spectra,condition,fraction\nA,a1.mzML,ctrl,1\nA,a2.mzML,ctrl,2\nB,b1.mzML,ctrl,1\nB,b2.mzML,ctrl,2\n"
        self.assertEqual(self.replicates(sheet), ["1", "1", "2", "2"])

    def test_one_row_per_sample_counts_samples_within_each_condition(self):
        sheet = "sample,spectra,condition\nA,a.mzML,ctrl\nB,b.mzML,ctrl\nC,c.mzML,trt\n"
        self.assertEqual(self.replicates(sheet), ["1", "2", "1"])

    def test_no_condition_or_bioreplicate_column_counts_samples(self):
        self.assertEqual(self.replicates("sample,spectra\nA,a.mzML\nB,b.mzML\n"), ["1", "2"])

    def test_given_bioreplicate_is_written_as_an_integer(self):
        sheet = "sample,spectra,condition,bioreplicate\nA,a.mzML,ctrl,3\nB,b.mzML,trt,01\n"
        self.assertEqual(self.replicates(sheet), ["3", "1"])

    def test_blank_samples_are_numbered_after_the_largest_given_value_of_their_condition(self):
        sheet = (
            "sample,spectra,condition,bioreplicate\n"
            "A,a.mzML,ctrl,2\nB,b.mzML,ctrl,\nC,c.mzML,ctrl,\nD,d.mzML,trt,\n"
        )
        self.assertEqual(self.replicates(sheet), ["2", "3", "4", "1"])

    def test_zero_is_a_given_value(self):
        sheet = "sample,spectra,condition,bioreplicate\nA,a.mzML,ctrl,0\nB,b.mzML,ctrl,\n"
        self.assertEqual(self.replicates(sheet), ["0", "1"])

    def test_blank_row_takes_the_value_its_sample_gives(self):
        sheet = (
            "sample,spectra,condition,fraction,bioreplicate\n"
            "A,a1.mzML,ctrl,1,5\nA,a2.mzML,ctrl,2,\nB,b1.mzML,ctrl,1,\n"
        )
        self.assertEqual(self.replicates(sheet), ["5", "5", "6"])

    def test_blank_condition_row_counts_in_its_sample_condition(self):
        sheet = "sample,spectra,condition,fraction\nX,x.mzML,ctrl,1\nA,a1.mzML,ctrl,1\nA,a2.mzML,,2\n"
        self.assertEqual(self.replicates(sheet), ["1", "2", "2"])

    def test_rows_of_one_sample_keep_their_own_given_values(self):
        # FragPipe bioreplicate is per LC-MS file
        sheet = "sample,spectra,condition,bioreplicate\nA,a1.mzML,ctrl,1\nA,a2.mzML,ctrl,2\n"
        self.assertEqual(self.replicates(sheet), ["1", "2"])
