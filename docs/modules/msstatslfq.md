# MSSTATSLFQ

Statistical analysis of label-free quantification data using MSstats.

## Description

MSSTATSLFQ performs statistical analysis of quantitative mass spectrometry-based proteomics experiments using the MSstats Bioconductor package.
It runs `msstats_plfq.R` with configurable contrast definitions, reference conditions, and quantification parameters to produce CSV results and optional PDF plots.
The DIA-NN and FragPipe workflows select the input converter before running the same downstream analysis.

## Inputs

| Channel                 | Type | Description                                                                        |
| ----------------------- | ---- | ---------------------------------------------------------------------------------- |
| msstats_csv_input       | path | DIA-NN report TSV, quantms precursor CSV or IonQuant CSV                           |
| contrasts               | val  | Pairwise comparisons or an explicit list of contrasts                              |
| ref_condition           | val  | Reference condition, or an empty string if unset                                   |
| remove_one_feat_prot    | val  | Whether to remove proteins with one feature                                        |
| remove_few_measurements | val  | Whether to remove features with few measurements                                   |
| feature_subset_protein  | val  | Features used for protein quantification                                           |
| quant_summary_method    | val  | Protein summarization method                                                       |
| threshold               | val  | Adjusted p-value threshold                                                         |
| normalization           | val  | `dataProcess` normalization: `equalizeMedians`/`none`                              |
| mbimpute                | val  | Whether `dataProcess` imputes missing intensities                                  |
| n_top_feature           | val  | Features per protein with featureSubset `topN`                                     |
| input_format            | val  | `diann`, `openms` or `fragpipe`                                                    |
| diann_support           | path | `experimental_design.tsv` and `msstats_diann.R` for native DIA-NN, otherwise empty |
| diann_mbr               | val  | Use library q-values in the native converter                                       |

## Outputs

| Channel     | Type | Description                                                                           |
| ----------- | ---- | ------------------------------------------------------------------------------------- |
| pdf         | path | Optional MSstats plots (`*.pdf`)                                                      |
| msstats_csv | path | `<input>_comparisons.csv` and, with at least 2 runs, `<input>_protein_level.csv`      |
| log         | path | Log file (`msstats.log`)                                                              |
| versions    | path | Software versions file (`versions.yml`) with r-base and bioconductor-msstats versions |

## Parameters

| Parameter                                | Default                             | Description                                                        |
| ---------------------------------------- | ----------------------------------- | ------------------------------------------------------------------ |
| ext.args                                 | ''                                  | Appended after the positional arguments of `msstats_plfq.R`        |
| params.contrasts                         | `pairwise`                          | Contrast definitions for statistical testing                       |
| params.ref_condition                     | -                                   | Reference condition for contrasts                                  |
| params.diann_msstats_input               | `diann`                             | Input route for DIA-NN, either `diann` or `quantms`                |
| params.diann_msstats_mbr                 | `true`                              | Library q-values for two-pass analysis                             |
| params.msstats_remove_one_feat_prot      | DIA-NN `true`, IonQuant `false`     | Remove single-feature proteins                                     |
| params.msstatslfq_removeFewMeasurements  | `true`                              | Remove features with few measurements                              |
| params.msstatslfq_feature_subset_protein | Native inputs `all`, quantms `top3` | MSstats `featureSubset` (`all`, `top3`, `topN` or `highQuality`)   |
| params.msstatslfq_quant_summary_method   | `TMP`                               | MSstats `summaryMethod`: `TMP` (Tukey's median polish) or `linear` |
| params.msstats_threshold                 | `0.05`                              | Significance threshold                                             |
| params.msstatslfq_normalization          | `equalizeMedians`                   | MSstats `normalization`: `equalizeMedians` or `none`               |
| params.msstatslfq_mbimpute               | `true`                              | MSstats `MBimpute`: impute missing feature intensities             |
| params.msstatslfq_n_top_feature          | `3`                                 | MSstats `n_top_feature`, used with featureSubset `topN`            |

With `topN`, MSstats summarizes the `--msstatslfq_n_top_feature` features with the highest mean log intensity (3 by default, the features `top3` selects).
`quantile` normalization is not offered: preprocessCore's threaded `normalize.quantiles` in the bioconda build stops with `return code from pthread_create() is 22`.
With `highQuality`, MSstats flags uninformative features and outliers. The pipeline keeps them in run-level summarization because it leaves `remove_uninformative_feature_outlier` at its default of `FALSE`.

## Container

`quay.io/biocontainers/bioconductor-msstats:4.14.0--r44he5774e6_0`

## Usage

In `--mode diann`, `workflows/diann.nf` calls this module as `MSSTATS` unless `--skip_post_msstats` is set.
The default input is the final DIA-NN 1.8.1 TSV plus the two-section experimental design. The [MSstatsConvert DIA-NN converter](https://github.com/bioc/MSstatsConvert/blob/RELEASE_3_20/R/converters_DIANNtoMSstatsFormat.R) expands `Fragment.Quant.Corrected`, identifies proteins by `Protein.Names` and associates the run with its condition and biological replicate. Only the columns needed for this conversion are read. The result prefix stays `experimental_design_msstats_in` for compatibility.

The native converter applies the package defaults for shared peptides, oxidized methionine and q-values. It requires `Q.Value` below 0.01. It also requires `Lib.Q.Value` and `Lib.PG.Q.Value` below 0.01 for the two-pass workflow. With `--diann_msstats_mbr false`, those two filters use `Global.Q.Value` and `Global.PG.Q.Value`. The option only changes MSstats input filtering. It does not configure the DIA-NN search.

The converter in MSstatsConvert 1.16 assigns one fraction to all rows. For multiple fractions, select `--diann_msstats_input quantms`. Missing run matches or missing fragment columns fail explicitly.

In `--mode fragpipe`, enabling `--fragpipe_msstats` passes the label-free IonQuant table from either FragPipe execution mode to `MSSTATS`.
The module passes `--input-format=fragpipe` to `msstats_plfq.R` for IonQuant and uses [`MSstatsConvert::FragPipetoMSstatsFormat()`](https://github.com/Nesvilab/FragPipe/blob/gh-pages/docs/tutorial_msstats.md). It reads the supplied condition and biological replicate identifiers as text to preserve leading zeros.
With `--diann_msstats_input quantms`, the module passes `--input-format=openms` and uses `OpenMStoMSstatsFormat()`. Direct calls to the script that omit this option retain the OpenMS converter.

## References

- [MSstats GitHub](https://github.com/Vitek-Lab/MSstats)
- [MSstats Bioconductor](https://www.bioconductor.org/packages/release/bioc/html/MSstats.html)
- [MSstats Documentation](https://www.bioconductor.org/packages/release/bioc/manuals/MSstats/man/MSstats.pdf)
