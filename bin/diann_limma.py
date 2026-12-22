#!/usr/bin/env python3
"""Align a final DIA-NN pg_matrix to prepared runs for one limma comparison."""

import csv
import json
import math
import sys
from pathlib import Path

ANNOTATIONS = {"Protein.Group", "Protein.Ids", "Protein.Names", "Genes", "First.Protein.Description"}


def columns(header, runs):
    """Match only an exact prepared filename or its stem, including Windows paths."""
    if header.count("Protein.Group") != 1:
        raise ValueError("expected one Protein.Group column")
    lookup = {}
    for i, name in enumerate(header):
        if name in ANNOTATIONS:
            continue
        basename = name.strip().replace("\\", "/").split("/")[-1]
        matches = [r["run"] for r in runs if basename in (r["run"], Path(r["run"]).stem)]
        if len(matches) != 1 or matches[0] in lookup:
            raise ValueError(f"unmatched, duplicated or ambiguous DIA-NN run column: {name!r}")
        lookup[matches[0]] = i
    missing = [r["run"] for r in runs if r["run"] not in lookup]
    if missing or len(runs) != len(lookup):
        raise ValueError(f"missing or repeated prepared run names: {missing}")
    return lookup


def log_intensity(cell):
    if cell.strip().lower() in {"", "na", "nan"}:
        return None
    value = float(cell)
    return math.log2(value) if math.isfinite(value) and value > 0 else None


def prepare(source, runs, comparison, design, matrix):
    reader = csv.reader(source, delimiter="\t")
    header = next(reader, [])
    lookup = columns(header, runs)
    conditions = [comparison["reference"], comparison["target"]]
    selected = [r for r in runs if r["condition"] in conditions]
    sheet = csv.writer(design, delimiter="\t", lineterminator="\n")
    sheet.writerow(["experiment_accession", "treatment", "subject", "condition", "sample", "run"])
    # Keep the samplesheet run ID even when preparation changed the filename.
    # The upstream R reader uses probe_id for row names and interprets NA as missing.
    names = [r["id"] for r in selected]
    if len(set(names)) != len(names) or any(not name or name in {"probe_id", "NA"} for name in names):
        raise ValueError("limma requires unique nonempty spectra file stems other than 'probe_id' and 'NA'")
    for r in selected:
        sheet.writerow([r["id"], conditions.index(r["condition"]), r["subject"], r["condition"], r["sample"], r["run"]])

    writer = csv.writer(matrix, delimiter="\t", lineterminator="\n")
    writer.writerow(["probe_id", *names])
    group_index = header.index("Protein.Group")
    seen = set()
    retained = 0
    for row in reader:
        if len(row) != len(header):
            raise ValueError(f"unexpected column count on line {reader.line_num}")
        group = row[group_index].strip()
        if not group or group in seen:
            raise ValueError(f"empty or duplicated Protein.Group on line {reader.line_num}: {group!r}")
        seen.add(group)
        values = [log_intensity(row[lookup[r["run"]]]) for r in selected]
        observed = [
            {r["subject"] for r, value in zip(selected, values) if r["condition"] == condition and value is not None}
            for condition in conditions
        ]
        if comparison["paired"]:
            complete = observed[0] & observed[1]
            if len(complete) < 2:
                continue
            values = [v if r["subject"] in complete else None for r, v in zip(selected, values)]
        elif any(len(group_ids) < 2 for group_ids in observed):
            continue
        writer.writerow([group, *("NA" if v is None else v for v in values)])
        retained += 1
    if not retained:
        raise ValueError("no protein groups with at least two observed subjects per condition or two complete pairs")
    print(f"Retained {retained} of {len(seen)} protein groups for {comparison['id']}")


if __name__ == "__main__":
    spec = json.load(sys.stdin)
    prefix = spec["comparison"]["id"]
    try:
        with (
            open(sys.argv[1], encoding="utf-8-sig", newline="") as source,
            open(f"{prefix}.design.tsv", "w", newline="") as design,
            open(f"{prefix}.log2.tsv", "w", newline="") as matrix,
        ):
            prepare(source, spec["runs"], spec["comparison"], design, matrix)
    except ValueError as error:
        sys.exit(f"--diann_limma: {error}")
