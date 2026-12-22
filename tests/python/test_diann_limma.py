"""DIA-NN protein groups and metadata supplied to nf-core limma/differential."""

import importlib.util
from io import StringIO
from pathlib import Path

import pytest

SCRIPT = Path(__file__).resolve().parents[2] / "bin" / "diann_limma.py"
spec = importlib.util.spec_from_file_location("diann_limma", SCRIPT)
adapter = importlib.util.module_from_spec(spec)
spec.loader.exec_module(adapter)


def transform(matrix, paired=False, first_id="001"):
    runs = [
        {
            "id": first_id if i == 0 else f"LC-{i}",
            "run": f"{i}.mzML",
            "sample": f"S{i}",
            "subject": i % 3 if paired else i,
            "condition": "01" if i < 3 else "1",
        }
        for i in range(6)
    ]
    comparison = {"id": "comparison_001", "paired": paired, "target": "01", "reference": "1"}
    design, values = StringIO(), StringIO()
    adapter.prepare(StringIO(matrix), runs, comparison, design, values)
    return design.getvalue(), values.getvalue()


HEADER = "Protein.Group\tGenes\t/f/3.mzML\t0\t1.mzML\t2\t4\tC:\\data\\5.mzML\n"


def test_native_matrix_alignment_missing_values_and_condition_identity():
    sheet, values = transform(HEADER + "P;a\tG\t16\t2\t4\t\t32\t0\nP2\tG\t2\t4\t0\t-2\t8\t16\n")
    assert sheet.splitlines()[1] == "001\t1\t0\t01\tS0\t0.mzML"
    assert sheet.splitlines()[4] == "LC-3\t0\t3\t1\tS3\t3.mzML"
    assert values.splitlines()[0] == "probe_id\t001\tLC-1\tLC-2\tLC-3\tLC-4\tLC-5"
    assert values.splitlines()[1:] == ["P;a\t1.0\t2.0\tNA\t4.0\t5.0\tNA"]


def test_paired_analysis_keeps_only_complete_observations():
    _, values = transform(HEADER + "P1\tG\t16\t2\t4\tNaN\t32\t64\nP2\tG\t0\t2\t4\tNA\t32\t64\n", True)
    assert values.splitlines()[1:] == ["P1\t1.0\t2.0\tNA\t4.0\t5.0\tNA"]


@pytest.mark.parametrize("bad", ["missing", "5", "5.mzML"])
def test_unmatched_or_duplicate_matrix_run_fails(bad):
    with pytest.raises(ValueError, match="run column"):
        transform(HEADER.replace("1.mzML", bad))


def test_no_testable_protein_fails():
    with pytest.raises(ValueError, match="no protein groups"):
        transform(HEADER + "P1\tG\t0\t2\t0\t0\t8\t8\n")


@pytest.mark.parametrize("invalid", ["NA", "probe_id", "", "LC-1"])
def test_ambiguous_or_reserved_stem_is_not_replaced_with_an_alias(invalid):
    with pytest.raises(ValueError, match="spectra file stems"):
        transform(HEADER, first_id=invalid)
