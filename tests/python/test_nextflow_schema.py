"""Tests for nextflow_schema.json: --fixed_mods / --variable_mods are comma-separated lists."""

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


if __name__ == "__main__":
    unittest.main()
