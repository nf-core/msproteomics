# MSSTATSLFQ

Statistical analysis of label-free quantification data using MSstats.

## Description

MSSTATSLFQ performs statistical analysis of quantitative mass spectrometry-based proteomics experiments using the MSstats Bioconductor package.
It runs `msstats_plfq.R` with configurable contrast definitions, reference conditions, and quantification parameters to produce CSV results and optional PDF plots.
The DIA-NN and FragPipe workflows select the input converter before running the same downstream analysis.

## Inputs

| Channel                 | Type | Description                                           |
| ----------------------- | ---- | ----------------------------------------------------- |
| msstats_csv_input       | path | MSstats input: DIA `msstats_in.csv` or IonQuant's CSV |
| contrasts               | val  | Pairwise comparisons or an explicit list of contrasts |
| ref_condition           | val  | Reference condition, or an empty string if unset      |
| remove_one_feat_prot    | val  | Whether to remove proteins with one feature           |
| remove_few_measurements | val  | Whether to remove features with few measurements      |
| feature_subset_protein  | val  | Features used for protein quantification              |
| quant_summary_method    | val  | Protein summarization method                          |
| threshold               | val  | Adjusted p-value threshold                            |
| input_format            | val  | `openms` for DIA-NN or `fragpipe` for IonQuant        |

## Outputs

| Channel     | Type | Description                                                                           |
| ----------- | ---- | ------------------------------------------------------------------------------------- |
| pdf         | path | Optional MSstats plots (`*.pdf`)                                                      |
| msstats_csv | path | MSstats result CSV files (`*.csv`)                                                    |
| log         | path | Log file (`msstats.log`)                                                              |
| versions    | path | Software versions file (`versions.yml`) with r-base and bioconductor-msstats versions |

## Parameters

| Parameter                                | Default    | Description                                                        |
| ---------------------------------------- | ---------- | ------------------------------------------------------------------ |
| ext.args                                 | ''         | Passed as last positional argument to `msstats_plfq.R`             |
| params.contrasts                         | `pairwise` | Contrast definitions for statistical testing                       |
| params.ref_condition                     | -          | Reference condition for contrasts                                  |
| params.msstats_remove_one_feat_prot      | `true`     | Remove single-feature proteins                                     |
| params.msstatslfq_removeFewMeasurements  | `true`     | Remove features with few measurements                              |
| params.msstatslfq_feature_subset_protein | `top3`     | MSstats `featureSubset`: `all`, `top3`, `topN` or `highQuality`    |
| params.msstatslfq_quant_summary_method   | `TMP`      | MSstats `summaryMethod`: `TMP` (Tukey's median polish) or `linear` |
| params.msstats_threshold                 | `0.05`     | Significance threshold                                             |

With `topN`, the pipeline uses the MSstats default of three features (`n_top_feature = 3`), so `topN` and `top3` select the same features.
With `highQuality`, MSstats flags uninformative features and outliers. The pipeline keeps them in run-level summarization because it leaves `remove_uninformative_feature_outlier` at its default of `FALSE`.

## Container

`quay.io/biocontainers/bioconductor-msstats:4.14.0--r44he5774e6_0`

## Usage

In `--mode diann`, `workflows/diann.nf` calls this module as `MSSTATS` unless `--skip_post_msstats` is set.
The workflow supplies the CSV from `DIA_PROTEOMICS_ANALYSIS.out.msstats_in` and passes the seven pipeline parameters above as values.
In `--mode fragpipe`, enabling `--fragpipe_msstats` passes the label-free IonQuant table from either FragPipe execution mode to `MSSTATS`.
The module passes `--input-format=fragpipe` to `msstats_plfq.R` for IonQuant and uses [`MSstatsConvert::FragPipetoMSstatsFormat()`](https://fragpipe.nesvilab.org/docs/tutorial_msstats.html). It reads the supplied condition and biological replicate identifiers as text to preserve leading zeros.
For the DIA-NN table prepared by `diann2mztab`, the module passes `--input-format=openms` and uses `OpenMStoMSstatsFormat()`. Direct calls to the script that omit this option retain the OpenMS converter.

## References

- [MSstats GitHub](https://github.com/Vitek-Lab/MSstats)
- [MSstats Bioconductor](https://www.bioconductor.org/packages/release/bioc/html/MSstats.html)
- [MSstats Documentation](https://www.bioconductor.org/packages/release/bioc/manuals/MSstats/man/MSstats.pdf)
