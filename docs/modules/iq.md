# IQ

Protein quantification using the iq R package with MaxLFQ algorithm.

## Description

IQ runs the `iq` R package to perform MaxLFQ protein quantification from DIA-NN report output.
DIA-NN reports protein accessions in `Protein.Group` and gene names in `Genes`.
IQ splits `Protein.Group` on `;` and checks each accession against the case-sensitive R regular expression `--contaminant_pattern`.
If any member matches, IQ excludes all rows of that group before MaxLFQ, including groups that also contain an unmarked protein.
For example, `^contaminant_` removes `O43491;contaminant_P99999`. The default `contaminant_` matches anywhere in an accession. An empty pattern disables this filter.
The task log reports how many rows and groups the filter removes.

This setting affects only IQ. The DIA-NN report and the MSstats input remain unchanged.
The QPX export independently flags groups with a member starting with `contaminant_`, `contam_` or `cont_` (case-insensitive) and retains them.

IQ applies the precursor and protein-group thresholds to both run and library q-values.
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

- [DIA-NN report columns](https://github.com/vdemichev/DiaNN#main-output-reference)
- [iq R package GitHub](https://github.com/tvpham/iq)
