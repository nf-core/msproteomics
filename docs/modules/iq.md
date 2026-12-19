# IQ

Protein quantification using the iq R package with MaxLFQ algorithm.

## Description

IQ runs the `iq` R package to perform MaxLFQ protein quantification from DIA-NN report output.
The R template `templates/iq.r` removes the rows of every protein group with a member accession that matches a nonempty contaminant pattern.
It splits `Protein.Group` on `;` and matches the pattern, a regular expression, against each accession, so `^contaminant_` selects accessions that start with the prefix and a group that shares one member with a contaminant is removed as well (as `is_contaminant` in `bin/qpx_export_lib.py`).
DIA-NN keeps the FASTA accession with its prefix in `Protein.Group` (`contaminant_P20700`, `contaminant_sp|P08238|HS90B_HUMAN`), while `Genes` holds the `GN=` gene name or the first word of the description, so the pattern is not matched there.
The task log reports how many rows and protein groups the pattern removes.
It applies the precursor and protein-group thresholds to both run and library q-values.
If no row passes these thresholds, IQ writes a header-only `maxlfq.tsv`.

## Inputs

| Channel             | Type | Description                                                          |
| ------------------- | ---- | -------------------------------------------------------------------- |
| report_path         | path | DIA-NN main report TSV file (`report.tsv`)                           |
| q                   | val  | Precursor-level FDR threshold (q-value cutoff)                       |
| pgq                 | val  | Protein group-level FDR threshold (q-value cutoff)                   |
| contaminant_pattern | val  | Regex matched against each `Protein.Group` accession (`''` for none) |

## Outputs

| Channel                     | Type | Description                                                         |
| --------------------------- | ---- | ------------------------------------------------------------------- |
| contaminants_removed_report | path | `contaminants_removed_*.tsv` when a contaminant pattern is supplied |
| maxlfq                      | path | MaxLFQ protein quantification matrix (`maxlfq.tsv`)                 |
| versions                    | path | Software versions (`versions.yml`) for r-base and iq                |

## Parameters

| Parameter | Default | Description                                  |
| --------- | ------- | -------------------------------------------- |
| (none)    | -       | The workflow supplies all settings as inputs |

## Container

`community.wave.seqera.io/library/r-iq_r-readr:2434db545350cb42` (conda-forge r-iq 2.0.1, r-readr 2.2.0, r-base 4.5.3; `environment.yml`)

## Usage

Used in the DIA workflow (`workflows/diann.nf`, `--mode diann`) for MaxLFQ protein quantification from the DIA-NN report.

## References

- [iq R package GitHub](https://github.com/tvpham/iq)
