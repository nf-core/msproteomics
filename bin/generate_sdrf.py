#!/usr/bin/env python3
"""
Generate SDRF-proteomics TSV from a simple CSV samplesheet and experiment-level parameters.

Takes a minimal CSV samplesheet (sample, spectra, condition) plus a JSON string of
experiment-level parameters and produces a standards-compliant SDRF file.

SDRF-Proteomics specification:
  https://github.com/bigbio/proteomics-sample-metadata/blob/master/sdrf-proteomics/README.adoc
Quick start guide:
  https://github.com/bigbio/proteomics-sample-metadata/blob/master/sdrf-proteomics/quickstart.adoc
"""

import argparse
import csv
import json
import os
import re
import sys
from collections import defaultdict
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import fragpipe_sdrf  # noqa: E402  (one organism guess shared with the FragPipe sdrf.tsv writer)

# Archive suffixes DECOMPRESS unpacks (modules/local/decompress: X.d.tar.gz -> X.d, X.raw.gz -> X.raw):
# comment[data file] names the run file the search engines report, comment[file uri] the input as given
ARCHIVE_SUFFIX = re.compile(r"\.(tar\.gz|tar|gz|zip)$")


# ---------------------------------------------------------------------------
# Ontology lookup tables
# ---------------------------------------------------------------------------

ENZYME_ONTOLOGY = {
    "Trypsin": "NT=Trypsin;AC=MS:1001251",
    "Trypsin/P": "NT=Trypsin/P;AC=MS:1001313",
    "Lys-C": "NT=Lys-C;AC=MS:1001309",
    "Lys-C/P": "NT=Lys-C/P;AC=MS:1001310",
    "Arg-C": "NT=Arg-C;AC=MS:1001303",
    "Asp-N": "NT=Asp-N;AC=MS:1001304",
    "Glu-C": "NT=Glu-C;AC=MS:1001917",
    "Chymotrypsin": "NT=Chymotrypsin;AC=MS:1001306",
    "CNBr": "NT=CNBr;AC=MS:1001307",
    "nonspecific": "NT=unspecific cleavage;AC=MS:1001956",
}

DISSOCIATION_ONTOLOGY = {
    "HCD": "NT=HCD;AC=MS:1000422",
    "CID": "NT=CID;AC=MS:1000133",
    "ETD": "NT=ETD;AC=MS:1000598",
    "EThcD": "NT=EThcD;AC=MS:1002631",
}

ACQUISITION_METHOD = {
    "DIA": "NT=Data-independent acquisition;AC=MS:1003215",
    "DDA": "NT=Data-dependent acquisition;AC=MS:1003214",
}

# SDRF column order
SDRF_COLUMNS = [
    "source name",
    "characteristics[organism]",
    "characteristics[organism part]",
    "characteristics[disease]",
    "characteristics[cell type]",
    "characteristics[biological replicate]",
    "assay name",
    "technology type",
    "comment[label]",
    "comment[data file]",
    "comment[file uri]",
    "comment[technical replicate]",
    "comment[fraction identifier]",
    "comment[cleavage agent details]",
    "comment[instrument]",
    "comment[modification parameters]",  # one column per fixed, then per variable modification (MOD_COLUMN)
    "comment[proteomics data acquisition method]",
    "comment[dissociation method]",
    "comment[precursor mass tolerance]",
    "comment[fragment mass tolerance]",
]
MOD_COLUMN = SDRF_COLUMNS.index("comment[modification parameters]")


def map_enzyme(enzyme_name):
    """Map enzyme name to MS ontology string."""
    if enzyme_name in ENZYME_ONTOLOGY:
        return ENZYME_ONTOLOGY[enzyme_name]
    return f"NT={enzyme_name};AC=MS:1001045"


def map_dissociation(method):
    """Map dissociation method to MS ontology string."""
    if method in DISSOCIATION_ONTOLOGY:
        return DISSOCIATION_ONTOLOGY[method]
    return f"NT={method};AC=MS:1000044"


def map_acquisition(method):
    """Map acquisition method to MS ontology string."""
    if method in ACQUISITION_METHOD:
        return ACQUISITION_METHOD[method]
    return f"NT={method}"


def format_modifications(mod_string, mod_type):
    """
    Format --fixed_mods / --variable_mods as SDRF comment[modification parameters] cells.

    SDRF gives each modification its own comment[modification parameters] column, and ';'
    separates the key=value pairs of one modification, so each modification is one cell.

    Args:
        mod_string: Comma-separated modification names (the parameters' format, e.g.
            'Oxidation (M),Phospho (S)'), or empty string / None.
        mod_type: 'fixed' or 'variable'.

    Returns:
        List of cells, one per modification; [""] (one empty column) if no mods.
    """
    mods = [m.strip() for m in (mod_string or "").split(",") if m.strip()]
    return [f"NT={m};MT={mod_type}" for m in mods] or [""]


def given_bioreplicate(row):
    """The row's samplesheet bioreplicate as an integer string, or None when the cell is blank or absent."""
    cell = (row.get("bioreplicate") or "").strip()
    if not cell:
        return None
    try:
        return str(int(cell))
    except ValueError:
        print(f"ERROR: bioreplicate must be an integer, got '{cell}' (sample {row['sample']})", file=sys.stderr)
        sys.exit(1)


def assign_replicates(rows):
    """
    Set each row's biological replicate (row["_replicate"]).

    A row with a samplesheet bioreplicate keeps it. A blank row takes the bioreplicate its sample's
    other rows give when they give one value; otherwise the sample gets one number for all its blank
    rows (its fractions), counted within its condition after the largest bioreplicate given there.
    A blank condition cell is the condition the sample's other rows give, when they give one.
    """
    sample_conditions = defaultdict(set)
    for row in rows:
        if row.get("condition"):
            sample_conditions[row["sample"]].add(row["condition"])

    def condition_of(row):
        given = sample_conditions[row["sample"]]
        return row.get("condition") or (next(iter(given)) if len(given) == 1 else "")

    sample_values = defaultdict(set)
    counters = {}
    for row in rows:
        value = given_bioreplicate(row)
        if value is not None:
            sample_values[row["sample"]].add(value)
            condition = condition_of(row)
            counters[condition] = max(counters.get(condition, 0), int(value))
    numbers = {}
    for row in rows:
        value = given_bioreplicate(row)
        if value is None and len(sample_values[row["sample"]]) == 1:
            value = next(iter(sample_values[row["sample"]]))
        if value is None:
            condition = condition_of(row)
            if (condition, row["sample"]) not in numbers:
                counters[condition] = counters.get(condition, 0) + 1
                numbers[(condition, row["sample"])] = str(counters[condition])
            value = numbers[(condition, row["sample"])]
        row["_replicate"] = value


def generate_sdrf(input_csv, params, output_path, database):
    """
    Generate SDRF file from CSV samplesheet and experiment parameters.

    Args:
        input_csv: Path to input CSV samplesheet.
        params: Dict of experiment-level parameters.
        output_path: Path to write output SDRF TSV.
    """
    # Read input CSV
    with open(input_csv, newline="") as f:
        reader = csv.DictReader(f)
        rows = list(reader)

    if not rows:
        print("ERROR: Empty samplesheet", file=sys.stderr)
        sys.exit(1)

    # Validate required columns
    required = {"sample", "spectra"}
    header_set = set(rows[0].keys())
    missing = required - header_set
    if missing:
        print(f"ERROR: Missing required columns: {missing}", file=sys.stderr)
        sys.exit(1)

    # Biological replicate of each row (samplesheet bioreplicate, else one number per sample)
    assign_replicates(rows)

    # Extract experiment params
    # --organism / iProteome organism, else FragPipe's guess from the searched FASTA's OS= headers
    organism = params["organism"] or fragpipe_sdrf.guess_organism(fragpipe_sdrf.read_protein_headers(database))
    enzyme = params.get("enzyme", "Trypsin/P")
    fixed_mods = params.get("fixed_mods", "")
    variable_mods = params.get("variable_mods", "")
    instrument = params.get("instrument", "")
    acquisition = params.get("acquisition_method", "DDA")
    precursor_tol = params.get("precursor_mass_tolerance", "20 ppm")
    fragment_tol = params.get("fragment_mass_tolerance", "20 ppm")
    dissociation = params.get("dissociation_method", "HCD")

    # Format modifications: one column each, at least one fixed and one variable column
    mod_cells = format_modifications(fixed_mods, "fixed") + format_modifications(variable_mods, "variable")
    header = SDRF_COLUMNS[:MOD_COLUMN] + ["comment[modification parameters]"] * len(mod_cells) + SDRF_COLUMNS[MOD_COLUMN + 1:]

    # Write SDRF
    with open(output_path, "w", newline="") as f:
        writer = csv.writer(f, delimiter="\t")
        writer.writerow(header)

        for row in rows:
            sample = row["sample"]
            filepath = row["spectra"]
            label = row.get("label", "")
            # a blank cell is fraction 1, as in parseSamplesheet (the row's meta.fraction)
            fraction = (row.get("fraction") or "").strip() or "1"
            replicate = row.get("_replicate", "1")

            # Determine label
            if label:
                label_str = f"NT={label}"
            else:
                label_str = "NT=label free sample;AC=MS:1002038"

            sdrf_row = [
                sample,                                         # source name
                organism,                                       # characteristics[organism]
                "not available",                                # characteristics[organism part]
                "not available",                                # characteristics[disease]
                "not applicable",                               # characteristics[cell type]
                replicate,                                      # characteristics[biological replicate]
                sample,                                         # assay name
                "proteomic profiling by mass spectrometry",     # technology type
                label_str,                                      # comment[label]
                ARCHIVE_SUFFIX.sub("", os.path.basename(filepath)),  # comment[data file]
                filepath,                                       # comment[file uri]
                "1",                                            # comment[technical replicate]
                fraction,                                       # comment[fraction identifier]
                map_enzyme(enzyme),                             # comment[cleavage agent details]
                instrument or "NT=mass spectrometer;AC=MS:1000031",  # comment[instrument]
                *mod_cells,                                     # comment[modification parameters] (each)
                map_acquisition(acquisition),                   # comment[proteomics data acquisition method]
                map_dissociation(dissociation),                 # comment[dissociation method]
                precursor_tol,                                  # comment[precursor mass tolerance]
                fragment_tol,                                   # comment[fragment mass tolerance]
            ]
            writer.writerow(sdrf_row)

    print(f"Generated SDRF with {len(rows)} samples: {output_path}")


def main():
    parser = argparse.ArgumentParser(
        description="Generate SDRF-proteomics TSV from CSV samplesheet and experiment parameters."
    )
    parser.add_argument(
        "--input", required=True, help="Path to input CSV samplesheet"
    )
    parser.add_argument(
        "--params", required=True, help="JSON string of experiment-level parameters"
    )
    parser.add_argument(
        "--output", required=True, help="Path to output SDRF TSV file"
    )
    parser.add_argument(
        "--database", required=True, help="Searched protein FASTA (organism guess when params organism is empty)"
    )
    args = parser.parse_args()

    params = json.loads(args.params)
    generate_sdrf(args.input, params, args.output, args.database)


if __name__ == "__main__":
    main()
