"""Tests for nextflow_schema.json: --fixed_mods / --variable_mods are comma-separated lists; the MSstats options take
the values MSstats accepts."""

import json
import re
import unittest
from pathlib import Path

SCHEMA = Path(__file__).resolve().parents[2] / "nextflow_schema.json"


def parameter(name):
    """The schema entry of a pipeline parameter."""
    for group in json.loads(SCHEMA.read_text())["$defs"].values():
        if name in group.get("properties", {}):
            return group["properties"][name]
    raise KeyError(name)


class TestModificationParameters(unittest.TestCase):
    ACCEPTED = [
        "",
        "Oxidation (M)",
        "Acetyl (Protein N-term)",
        "Oxidation (M),Phospho (S),Phospho (T),Phospho (Y)",  # conf/variants/diaphos.config
    ]

    def test_comma_lists_are_accepted_and_semicolon_lists_rejected(self):
        for name in ("fixed_mods", "variable_mods"):
            pattern = parameter(name)["pattern"]
            for value in self.ACCEPTED:
                with self.subTest(name=name, value=value):
                    self.assertIsNotNone(re.search(pattern, value))
            with self.subTest(name=name, value="Oxidation (M);Phospho (S)"):
                self.assertIsNone(re.search(pattern, "Oxidation (M);Phospho (S)"))

    def test_defaults_pass_the_pattern(self):
        self.assertIsNotNone(re.search(parameter("variable_mods")["pattern"], parameter("variable_mods")["default"]))


class TestMsstatsParameters(unittest.TestCase):
    """MSSTATS passes these to MSstats dataProcess, which accepts only these values (MSstats 4.14,
    the bioconductor-msstats container: checkmate::assertChoice in R/utils_checks.R and R/utils_feature_selection.R).
    Validation stops a run with any other value at launch instead of in MSSTATS, after DIA-NN."""

    def test_summary_method_is_tmp_or_linear(self):
        entry = parameter("msstatslfq_quant_summary_method")
        self.assertEqual(entry["enum"], ["TMP", "linear"])
        self.assertIn(entry["default"], entry["enum"])
        self.assertNotIn("MedianPolish", entry["description"])

    def test_feature_subset_is_one_msstats_accepts(self):
        entry = parameter("msstatslfq_feature_subset_protein")
        self.assertEqual(entry["enum"], ["all", "top3", "topN", "highQuality"])
        self.assertNotIn("default", entry)  # chosen per input format in the workflows

    def test_diann_msstats_input(self):
        entry = parameter("diann_msstats_input")
        self.assertEqual(entry["enum"], ["diann", "quantms"])
        self.assertEqual(entry["default"], "diann")
        self.assertIs(parameter("diann_msstats_mbr")["default"], True)
        self.assertNotIn("default", parameter("msstats_remove_one_feat_prot"))

    def test_dataprocess_options_match_msstats_plfq(self):
        # bin/msstats_plfq.R dataprocess_options accepts these; quantile is left out (preprocessCore pthread failure)
        normalization = parameter("msstatslfq_normalization")
        self.assertEqual(normalization["enum"], ["equalizeMedians", "none"])
        self.assertEqual(normalization["default"], "equalizeMedians")
        self.assertIs(parameter("msstatslfq_mbimpute")["default"], True)
        n_top = parameter("msstatslfq_n_top_feature")
        self.assertEqual((n_top["type"], n_top["default"], n_top["minimum"]), ("integer", 3, 1))


if __name__ == "__main__":
    unittest.main()
