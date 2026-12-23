# nf-core/msproteomics: Changelog

The format is based on [Keep a Changelog](https://keepachangelog.com/en/1.0.0/)
and this project adheres to [Semantic Versioning](https://semver.org/spec/v2.0.0.html).

## v1.0.0dev - [2026-10-14]

### Added

- `MSSTATS` (`bin/msstats_plfq.R`) writes `<input>_protein_level.csv`: MSstats `dataProcess`'s run-level protein summaries (`ProteinLevelData`), tab-separated, one row per protein and run with the log2 abundance `groupComparison` tests (`LogIntensities`), the run's `GROUP` and `SUBJECT`, and its measured, missing and imputed feature counts. `docs/output.md` listed protein-level summaries among the MSstats outputs, but only `<input>_comparisons.csv` was written. A design with one condition and at least 2 runs now gets the summaries too (before, the script stopped before `dataProcess` and wrote an empty comparisons table).
- `--msstatslfq_normalization` (`equalizeMedians`, the default, or `none`), `--msstatslfq_mbimpute` (default `true`) and `--msstatslfq_n_top_feature` (default 3) set MSstats `dataProcess`'s `normalization`, `MBimpute` and `n_top_feature`. The defaults are MSstats' own, so the summaries and comparisons of a run that sets none of them do not change. Before, `topN` always selected 3 features, the same as `top3`. MSstats' `quantile` normalization is not offered: preprocessCore's threaded `normalize.quantiles` in the bioconda build stops with `return code from pthread_create() is 22`. Invalid values stop the run at parameter validation, and `msstats_plfq.R` checks them before it reads its input.

- `--fragpipe_msstats` runs MSstats group comparisons on label-free IonQuant output in pipeline and headless modes. Each spectra file needs an explicit `experiment` and `bioreplicate` in the samplesheet. Results go to `<outdir>/msstats`. Both modes accept `msstats.csv` or `MSstats.csv` in the results root and reject ambiguous input when both are present.
- `--diann_limma` enables optional independent or paired limma comparisons of DIA-NN protein group MaxLFQ intensities.
- `--msfragger_search joint` (FragPipe pipeline mode): one MSFRAGGER task for each MSFragger params set with all its LC-MS files in FragPipe's order, as FragPipe 24.0 calls MSFragger (`CmdMsfragger.java:539-631`); the outputs go back to each file, so the later steps do not change. The default `per_file` keeps one task for each file.
- `--msfragger_search joint` with a split database (`msfragger.misc.slice-db` > 1): as `msfragger_pep_split.py`, one `--split1` calibration of all files of a params set (`:502`), one set of optimized values for all of them (`:524-611`), one search of all files for each chunk (`:146-153`) and one `--generate_expect_functions` call over all their histograms (`:114`); the merged outputs go back to each file.
- `main.nf` follows the nf-core template: `PIPELINE_INITIALISATION` (nf-schema parameter and samplesheet validation, `--help`, `--version`), the `NFCORE_MSPROTEOMICS` named workflow, a pipeline-level `MULTIQC` with software versions from the `versions` topic, and `PIPELINE_COMPLETION` (summary and email); none of these ran before.
- `PMULTIQC` runs in the DIA workflow when `--enable_pmultiqc` is set (the default); the module existed but was never called.
- `PMULTIQC_FRAGPIPE`: a pmultiqc report of FragPipe results (its FragPipe plugin) in `--mode fragpipe`, both `--fragpipe_mode` values and the TMT label check, when `--enable_pmultiqc` is set.
- iProteomes: `--proteome <key>` selects a versioned reference proteome from `conf/iproteomes.config` (paths under `--iproteomes_base`) with its FASTA and, when the run's settings match, a hosted DIA-NN library and FragPipe decoy database.
- `--save_reference` publishes the DIA-NN library and FragPipe database built by the pipeline to `<outdir>/proteome/`.
- `--add_philosopher_decoy` and `--add_philosopher_contaminants` run FragPipe's database update (`philosopher database`) on `--database` before a FragPipe search.
- Samplesheet columns `experiment`, `bioreplicate` and `data_type` set FragPipe's experiment, bioreplicate and data type per LC-MS file.
- Both modes omit `comment[technical replicate]` from the samplesheet SDRF when `technical_replicate` is absent or entirely blank. If you supply any numbers, enter a positive integer on every row. The pipeline reports files with missing numbers before processing starts.
- The samplesheet `spectra` column accepts `.mzXML`, `.mgf` and `.mzBIN` files and `.gz`, `.tar`, `.tar.gz` and `.zip` archives (`DECOMPRESS` unpacks them in the DIA workflow).
- `--tmt_type TMT35`.
- FragPipe tools follow FragPipe 24.0's tool graph: `CHECKCENTROID`, `CHECKDBCONFIG`, iProphet (`PHILOSOPHERIPROPHET`), Abacus (`PHILOSOPHERABACUS`), matched-fragment export (`EXPORTMATCHEDFRAGMENTS`), write-sub-mzML second pass (`WRITESUBMZML`, `FRAGPIPESECONDPASS`), split-database calibration (`SORTFASTA`, `MSFRAGGERAPPLYCALIBRATION`), O-Pair scan pairing (`PAIRSCANS`), SAINTexpress input from IonQuant (`REPRINTTOSAINTINPUT`), FPOP coADAPTr (`FPOPCOADAPTR`) and DIA-NN quantification of a FragPipe spectral library (`DIANNFRAGPIPE`).
- New local subworkflows `fragpipe_philosopher_quant` and `fragpipe_matched_fragments`.
- `--mode fragpipe` publishes `fragpipe/fragpipe-files.fp-manifest`, `fragpipe/fragpipe.workflow` (`FRAGPIPESAVEWORKFLOW`) and, with `workflow.misc.save-sdrf=true`, `fragpipe/sdrf.tsv` (`FRAGPIPESDRF`).
- `--fragpipe_threads` sets the FragPipe thread count; `--metaproteomics_names_dmp` and `--metaproteomics_nodes_dmp` give the NCBI taxonomy files for FP-Meta.
- `test_full` profile (`conf/test_full.config`): the six-run PXD024427 FragPipe LFQ tutorial dataset.
- qpx export to `<outdir>/qpx/` (on by default, `--skip_qpx_export` turns it off): bigbio's `QPX_DIANN` ([bigbio/nf-modules](https://github.com/bigbio/nf-modules) `qpx/diann`, patched) with `QPXEXPORT` (DIA-NN final quantification), `QPXFRAGPIPE` (label-free IonQuant) and `TMTANNDATA` (TMT-Integrator) write `.h5mu`, `.h5ad` and, for DIA-NN and FragPipe LFQ, the QPX Parquet dataset with [qpx](https://github.com/bigbio/qpx) 1.1.5; the DIA-NN export follows DIA-NN's report and matrix q-value filters.
- **Behaviour change:** `--mode fragpipe` (both `--fragpipe_mode` values and `--tmt_mode labelcheck`) converts each Thermo `.raw` to mzML with the nf-core `THERMORAWFILEPARSER` before FragPipe runs; FragPipe never gets a `.raw`. Reason: Thermo RawFileReader (batmass-io under Mono) misreads a staged symlink ("No open raw file", 0 scans); one conversion gives every route the same mzML. A Bruker `.d` goes to MSFragger as given. New local subworkflow `FRAGPIPE_RAW_TO_MZML` (the one conversion path); the mzML is published to `<outdir>/mzml/`. The FragPipe run-folder manifest (`fragpipe/fragpipe-files.fp-manifest`), the headless manifest, `fragpipe.workflow` and `sdrf.tsv` now name the mzML files. Before, FragPipe read the `.raw` (FragPipe 24.0 input parity).
- `FRAGPIPEHEADLESS` emits `uncalibrated_mzml`: MSFragger's `<stem>_uncalibrated.mzML` of each `.raw` / `.d` input, which FragPipe headless writes next to the input in `raw_files/` (none for an mzML input).
- `DIA_PROTEOMICS_ANALYSIS` (local patch): a run with the Boolean `meta.library_run: false` (for example a single-cell DIA blank) is not used for DIA-NN preliminary analysis, random preanalysis sampling and empirical library assembly, but is still quantified (individual analysis and final quantification). Runs without the key are library runs, as before. If no run is a library run and no empirical library is given, the subworkflow stops with an error.

### Changed

- DIA-NN MSstats analysis now uses corrected fragment intensities via `DIANNtoMSstatsFormat()` and the experimental design. This can change quantitative results. Select `--diann_msstats_input quantms` for the previous precursor route or fractionated runs. Both paths retain the output prefix.
- Native DIA-NN and IonQuant inputs use all passing features by default. The quantms route keeps `top3`. The FragPipe converter retains single-feature proteins by default. Explicit MSstats feature options take precedence.
- **Behaviour change:** 47 processes have default cpus and memory in `conf/base.config`, from 2 CPUs and 14 GB to 32 CPUs and 238 GB, with memory doubled on the retry: the 45 FragPipe workflow processes (`--mode fragpipe`, both `--fragpipe_mode` values and `--tmt_mode labelcheck`) that ran in the msproteomics benchmark analyses, and `MULTIQC` and `GENERATESDRFFROMSAMPLESHEET` in every mode. The other FragPipe workflow processes (`EXPORTMATCHEDFRAGMENTS`, `FREEQUANT`, `MBG`, `PHILOSOPHERLABELQUANT`, `PHILOSOPHERREPORT`, `QPXFRAGPIPE`, `SAINTEXPRESS`, `TMTANNDATA`, `TMTINTEGRATOR_UNMOD`, `TMTLABELCHECKANALYZE`, `TMTLABELCHECKANALYZE_IONQUANT`, `WRITE_LABELQUANT_ANNOTATION`, `WRITE_LABELQUANT_EXPERIMENT_ANNOTATION` and `WRITE_MSSTATS_TMT_ANNOTATION`) and the file preparation processes keep the cpus and memory of their labels. Each size is a whole AWS r6id instance (memory is 93% of the instance memory, rounded down to a whole GB). A process that ran in the seven benchmark analyses measured (seven FragPipe workflows) gets the smallest one whose vCPUs are at least the largest `%cpu`/100 of its tasks and whose memory is at least 1.1 times their largest `peak_rss`. The DIA processes `DIATRACER`, `DIAUMPIRE`, `SPECLIBGEN`, `DIANNFRAGPIPE` and `WRITE_DIANN_EXPERIMENT_ANNOTATION` get their size by the same rule from their tasks in the three DIA analyses among the other benchmark analyses. Any other process that did not run in the seven gets the size of `FRAGPIPEHEADLESS` if it takes a thread count, else the smallest one (2 CPUs and 14 GB). `FRAGPIPEHEADLESS` asks for 32 CPUs and 238 GB, so headless FragPipe runs with `--threads 32` and `--ram 214`; `MSFRAGGER` and `MSFRAGGERCALIBRATE` ask for the same in both `--msfragger_search` modes, so a joint search keeps the `num_threads` and `-Xmx` of the headless run. Before, `FRAGPIPEHEADLESS` and the joint `MSFRAGGER`, `MSFRAGGERCALIBRATE`, `MSFRAGGERAPPLYCALIBRATION` and `MERGESPLITSEARCH` tasks asked for 90 CPUs and 760 GB; per-file `MSFRAGGER`, `MSFRAGGERCALIBRATE` and `MSFRAGGERAPPLYCALIBRATION` 32 CPUs and 240 GB; per-file `MERGESPLITSEARCH` 8 CPUs and 32 GB; `IONQUANT`, `IONQUANT_MS1` and `IONQUANT_ISOBARIC` 48 CPUs and 370 GB; `PMULTIQC_FRAGPIPE` 8 CPUs and 36 GB; `SPLITFASTA` 1 CPU and 4 GB; and the other processes the cpus and memory of their labels. `MSBOOSTER` asks for 16 CPUs (before, its numThreads); its numThreads is still the run's thread count. The other tools still take their thread count from `task.cpus`, so it changes with the cpus.
- **Behaviour change:** in `--mode diann`, each sample gets one `MSstats_BioReplicate` in the experimental design: the samplesheet `bioreplicate` given on any of its rows, else a number of its own after the largest given value (the sample's number when no sample gives one); before, a blank cell was 1 for every sample. Rows of one sample that give two different values stop the run with an error naming the sample (before, `QUANTMSUTILS_DIANN2MZTAB` failed on them), and a given 0 is kept (it was replaced like a blank). MSstats takes one `BioReplicate` as one subject, so the shared 1 made the samples of a condition one subject measured in every condition; `msstats_plfq.R`'s `missingInCondition` counts subjects, so it was 0 for a protein measured in any run of a condition (for example, 1 of 3 runs). With one run per sample, MSstats fits the same `ABUNDANCE ~ GROUP` model for both designs, so log2FC and p-values do not change. With several injections per sample, each sample is now a subject with technical replicates and MSstats adds a subject term, so standard errors, degrees of freedom and p-values change. Fractionated samples with a blank `bioreplicate` now get MSstats results; before, `MSSTATS` stopped on them. The design is built by the new `diannExperimentalDesign` function (was inline in `workflows/diann.nf`), so it has a function test.
- The DIA workflow names the mzML converted from a `.raw` file after the file (was the sample name), so DIA-NN's run names match the SDRF `comment[data file]` the qpx export checks.
- `PMULTIQC` is the `pmultiqc` module of bigbio/nf-modules (`modules/bigbio/pmultiqc`, as in quantms), pmultiqc 0.0.39 -> 0.0.48, instead of a local module; its options are hyphenated since 0.0.39 (`--quantms-plugin`, `--disable-table`, `--ignored-idxml`, `--contaminant-affix`, `--quantification-method`), and the module patch fixes its version query (`--pmultiqc-version`; `--pmultiqc_version` exits with `No such option`), sends `versions.yml` to the `versions` topic and fails the task when pmultiqc logs a plugin error, no plugin, or a plugin that found nothing to report (it exits 0 then, `pmultiqc/modules/core/core.py:107,113`, `fragpipe/fragpipe.py:135,155`, `diann/diann.py:102`).
- Tasks never write their inputs: FragPipe tasks copy only the staged inputs a tool misreads or writes through, and the docker tests mount inputs read-only (`docker.writableInputMounts = false` in `tests/nextflow.config`).
- nf-core template 3.5.2 -> 4.1.0.
- `manifest.nextflowVersion` `!>=25.04.0` -> `!>=25.10.4`.
- `--precursor_mass_tolerance` default 20 -> 5 ppm and `--fragment_mass_tolerance` default 20 -> 18 ppm.
  The DIA-NN workflow now passes these parameters and their units to `QUANTMSUTILS_DIANNCFG`; before, it passed `--diann_library_ms1_acc` (5) and `--diann_library_mass_acc` (18) with a fixed `ppm`, so the values DIA-NN gets by default are unchanged.
  They are Orbitrap values and equal `conf/instruments/thermo_ascend.config`; `conf/instruments/bruker_flex.config` sets 15 / 15.
- `--organism` has no default (was `Homo sapiens`): the SDRF organism comes from the `--proteome` entry, else it is guessed from the searched FASTA (UniProt `OS=` headers).
- `--fragpipe_workflow` has no default: `--mode fragpipe` without it stops with an error (breaking: it used `assets/LFQ-MBR.workflow`); `--tmt_mode labelcheck` is its own defined workflow, the shipped label check workflow of `--tmt_type`, and stops when `--fragpipe_workflow` is also given (before, `--fragpipe_workflow` overrode it).
  Pass `--fragpipe_workflow assets/LFQ-MBR.workflow` for the old behaviour.
- `--tmt_mode` is validated against `labelcheck` and `quant`.
- FragPipe tool parameters come only from the `.workflow` file, as FragPipe reads them; the split-database slice count is `msfragger.misc.slice-db` (was `--msfragger_num_slices`).
- FragPipe groups files by the samplesheet `experiment` and `bioreplicate` columns; `condition` no longer drives grouping and only fills the TMT annotation and MSstats condition fields.
- `.raw` files reach FragPipe tools as they are; `fragpipe_convert` no longer runs ThermoRawFileParser.
- Every FragPipe module runs in the image given by `--fragpipe_container` (no default); the hardcoded `fcyucn/fragpipe:24.0` and `:24.0-academic` images are gone.
- The `test` profile is a minimal FragPipe DDA LFQ run (two human SILAC mzML subsets, `assets/LFQ-MBR.workflow`) and needs `--fragpipe_container`; it was a DIA-NN run.
- `test_tmt` reads `tests/fixtures/samplesheets/test_tmt.csv` (with `experiment` / `bioreplicate`) and adds decoys and contaminants with `--add_philosopher_decoy` / `--add_philosopher_contaminants`.
- The DIA experimental design is built from the prepared spectra files and lists every sample with a numeric sample index and its `bioreplicate`.
- `outputDir = params.outdir` and `workflow.output.mode = params.publish_dir_mode` are set in `nextflow.config` (template 4.1.0); outputs are still published with `publishDir`.
- `env.LANG = 'C.UTF-8'`: FragPipe's Java tools run with UTF-8 as desktop FragPipe does (with the image's default ASCII encoding the matched-fragment ion order differed).
- The pipeline-wide `errorStrategy = 'retry'`, `maxRetries` and `maxErrors` are removed from `nextflow.config`; tasks retry only on the `conf/base.config` exit codes (130-145, 104, 175-177; 176 and 177 are new), and `DECOMPRESS` / `TDF2MZML` retry always.
- `process.resourceLimits` moved to `conf/base.config` (96 CPUs, 760 GB, 72 h), loaded before the profiles so test profiles can lower them.
- Local modules are renamed to nf-core 4.1.0 module names (alphanumeric directory, process = upper-cased directory):

  | Old                                                                 | New                                                           |
  | ------------------------------------------------------------------- | ------------------------------------------------------------- |
  | `fragpipe_headless` / `FRAGPIPE_HEADLESS`                           | `fragpipeheadless` / `FRAGPIPEHEADLESS`                       |
  | `generate_sdrf_from_samplesheet` / `GENERATE_SDRF_FROM_SAMPLESHEET` | `generatesdrffromsamplesheet` / `GENERATESDRFFROMSAMPLESHEET` |
  | `merge_split_search` / `MERGE_SPLIT_SEARCH`                         | `mergesplitsearch` / `MERGESPLITSEARCH`                       |
  | `msfragger_calibrate` / `MSFRAGGER_CALIBRATE`                       | `msfraggercalibrate` / `MSFRAGGERCALIBRATE`                   |
  | `msstats_lfq` / `MSSTATS_LFQ`                                       | `msstatslfq` / `MSSTATSLFQ`                                   |
  | `mzml_indexing` / `MZML_INDEXING`                                   | `mzmlindexing` / `MZMLINDEXING`                               |
  | `openms_peak_picker` / `OPENMS_PEAK_PICKER`                         | `openmspeakpicker` / `OPENMSPEAKPICKER`                       |
  | `parse_fragpipe_workflow` / `PARSE_FRAGPIPE_WORKFLOW`               | `parsefragpipeworkflow` / `PARSEFRAGPIPEWORKFLOW`             |
  | `philosopher/database` / `PHILOSOPHER_DATABASE`                     | `philosopherdatabase` / `PHILOSOPHERDATABASE`                 |
  | `philosopher/filter` / `PHILOSOPHER_FILTER`                         | `philosopherfilter` / `PHILOSOPHERFILTER`                     |
  | `philosopher/labelquant` / `PHILOSOPHER_LABELQUANT`                 | `philosopherlabelquant` / `PHILOSOPHERLABELQUANT`             |
  | `philosopher/report` / `PHILOSOPHER_REPORT`                         | `philosopherreport` / `PHILOSOPHERREPORT`                     |
  | `split_fasta` / `SPLIT_FASTA`                                       | `splitfasta` / `SPLITFASTA`                                   |
  | `tmtlabelcheck` / `TMT_LABELCHECK_ANALYZE`                          | `tmtlabelcheckanalyze` / `TMTLABELCHECKANALYZE`               |

- `bin/generate_sdrf.py` moved out of the `generate_sdrf_from_samplesheet` module's `resources/usr/bin/`.
- Patched nf-core components (`modules.json` `patch`):
  - `diann`: `predict_speclib` matches `*.predicted.speclib` (DIA-NN names it after the FASTA, not `--out-lib`); the stub writes the command line and a settings line in the log.
  - `thermorawfileparser`: the stub reports a fixed version instead of running the tool (new patch).
  - `dia_proteomics_analysis`: no `null` channel items (empty optional inputs are `[[]]`, presence is tested with `count()`); emits `pg_matrix` and `diann_log`.
  - `utils_nextflow_pipeline`: `groovy.json.JsonGenerator$Options` (new patch).
  - `utils_nfcore_pipeline`: patch removed (unpatched nf-core version).
- `.nf-core.yml` pins `diann` (DIA-NN 1.8.1) and `utils_nfschema_plugin` (nf-schema 2.5.1) for `nf-core modules update`.
- `validation.defaultIgnoreParams` is `["iproteomes"]` (was `["genomes", "databases"]`).
- `CONTRIBUTING.md` moved from `.github/` to `docs/`.

### Fixed

- Label-free FragPipe runs use the IonQuant converter `MSstatsConvert::FragPipetoMSstatsFormat()` and preserve biological replicate identifiers as text. DIA-NN retains the converter for its existing `diann2mztab` input.
- `IQ` (`--mode diann`) now matches `--contaminant_pattern` against each accession in DIA-NN's `Protein.Group`. Previously it checked `Genes` and could miss contaminant prefixes. IQ excludes a group from MaxLFQ if any member matches, preserves regex escapes such as `\|` for a literal pipe and reports removal counts. MSstats inputs and QPX flags are unchanged.
- `PHILOSOPHERPROTEINPROPHET` after upstream tasks (search, split-database merge, PeptideProphet) ran in a scratch directory (`process.scratch = true`, and by default every task on AWS Batch or Google Batch without Fusion): ProteinProphet reads protein lengths, descriptions and coverage from the last FASTA path the pepXMLs name (`search_database` from the search or the split-database merge, `database_refresh_timestamp` from PeptideProphet's refresh), an absolute path in the scratch directory of the task that wrote that path, removed when that task ended. It then ran without the database and still exited 0: `combined.prot.xml` had `prot_length` 0 and `confidence` nan for every protein, no `percent_coverage`, and the pepXML's protein descriptions (protein probabilities, groups and peptide assignments were the same with the bundled workflows' ProteinProphet options). The module now replaces each such pepXML at its FragPipe location by a copy that names the staged FASTA (`bin/pepxml_relocate_database.py`); a pepXML whose FASTA path still exists stays a link, so runs without scratch are unchanged. The task now fails when ProteinProphet reports that it cannot open the FASTA.
- The bookkeeping SDRF (`sdrf/samplesheet.sdrf.tsv`, `GENERATESDRFFROMSAMPLESHEET`) splits `--fixed_mods` / `--variable_mods` on commas, their documented separator, and writes one `comment[modification parameters]` column per modification. Before, it split on `;`, so a list such as `conf/variants/diaphos.config`'s `Oxidation (M),Phospho (S),Phospho (T),Phospho (Y)` became one malformed cell (`NT=Oxidation (M),Phospho (S),...;MT=variable`). Runs with at most one fixed and one variable modification write the same file as before. A `;` in either parameter stops the run at parameter validation (`nextflow_schema.json` pattern): the DIA-NN configuration (`QUANTMSUTILS_DIANNCFG`) splits on commas only, so only the first modification of a `;` list reached DIA-NN.
- In `--mode fragpipe`, `sdrf/samplesheet.sdrf.tsv` now records DIA or DDA per input file. Previously all files were marked DDA. The FragPipe LFQ qpx export carries this metadata into the observations.
- Both modes use the SDRF-Proteomics PRIDE terms for data-dependent acquisition (`PRIDE:0000627`) and data-independent acquisition (`PRIDE:0000450`) in `comment[proteomics data acquisition method]`.
- `--fragpipe_mode headless`, second pass of Write sub mzML: `FRAGPIPEHEADLESS` now stages the first-pass `<stem>_percolator.weights` of each `<stem>_sub.mzML` input (`meta.sub_mzml_weights`, found by `subMzmlWeights`) into the directory of that file in `raw_files/` (`raw_files/<group>/` for a named TMT group). FragPipe finds the weights by a walk of the directory of the `_sub.mzML` (CmdPercolator.java:185-201, CmdMsfragger.java:612-626). Before, the task staged only the LC-MS files, so FragPipe found no weights: Percolator ran without `--init-weights` and trained again, and MSFragger ran without `--no-ptm-score-in-pin`. More than one weights file for one input stops the run, as in FragPipe and in the modular mode (`percolatorInitWeights`).
- `--msstatslfq_quant_summary_method` accepts `TMP` or `linear` and `--msstatslfq_feature_subset_protein` `all`, `top3`, `topN` or `highQuality`, the values MSstats `dataProcess` accepts (MSstats 4.14, the `MSSTATS` container); any other value stops the run at parameter validation. Before, both were free text, and the schema described the summary method as `TMP or MedianPolish`: `MedianPolish` (or a typo) passed validation and `MSSTATS` failed on MSstats' argument check after DIA-NN had run.
- SAINTexpress is not run for a mode whose REPRINT table has no control IP (a bait name starting with `CONTROL`): SAINTexpress scores baits against control IPs, so it cannot score such data. `REPRINTTOSAINTINPUT` writes the reason to `downstream/saintexpress/saintexpress-<mode>/skipped_mode.txt` and to the log, and the run continues; a deliberate difference from FragPipe, which runs it anyway. Before, FragPipe's stock `glyco-N-LFQ` and `TMT10` workflows (`saintexpress.run-saint-express=true`) failed the run on data without controls: `SAINTexpress-int` aborted with exit 134 after `L is larger than the number of control IPs.` The gate applies to both modes: `SAINTexpress-spc` did not abort on such data, but it had no control IP to score against, so it is not run either.
- FragPipe mode no longer publishes Philosopher's `.meta` workspace (`ionquant/`, `opair/`, `mbg/`, `ptmshepherd/groups/`, `freequant/`, `labelquant/`): as FragPipe 24.0 does (FragpipeRun.java:2544-2583), the new `PHILOSOPHERWORKSPACECLEAN` runs `philosopher workspace --clean --nocheck` in each group dir after Filter's report, and the FreeQuant and LabelQuant workspaces are no longer published.
- `--diann_skip_preliminary_analysis` reads `--diann_empirical_assembly_lib` (it read `--diann_speclib`) and stops when the library or `--diann_empirical_assembly_log` is missing.
- `MSSTATS` (`bin/msstats_plfq.R`) with `--ref_condition` and the default `--contrasts pairwise` compares every other condition with the reference condition (`<condition>-<reference>`); before, the contrast matrix referred to an undefined variable and MSstats stopped with `object 'i' not found`. The script reads the input's `Condition` column as text (`read_msstats_input`), so conditions named `T` and `F` keep their names; before, `read.csv` read them as logical `FALSE` / `TRUE`, and `--ref_condition T` stopped `MSSTATS` with `Control condition not part of found levels`.
- Explicit MSstats `--contrasts` now recognize numeric, logical and nonstandard condition names such as `1`, `TRUE`, `10uM` and `WT-1`. Previously, R could interpret `2-1` as a constant and assign every condition the same coefficient. Numeric weights in expressions such as `(2+3)/2-1` are distinct from condition names. Invalid expressions now stop the MSstats step. The default pairwise comparisons are unchanged.
- `dia_proteomics_analysis`: a given empirical library now skips preliminary analysis and library assembly; the `join` on the FASTA-keyed channel never matched the experiment-keyed library, so they always ran.
- DIA experimental design: samples whose `condition` was empty or equal to the sample name were left out.
- `--mode diann`: a samplesheet `condition` given on any of a sample's rows applies to all of them. Before, a blank cell was the sample name row by row, so a sample with a condition on its first injection and a blank cell on the second got two lines in the experimental design's sample table, and `QUANTMSUTILS_DIANN2MZTAB` failed with a pandas `MergeError` (quantms-utils `diann2mztab.py` joins that table on `Run` with `validate="many_to_one"`). Rows of one sample that give two different `condition` or `bioreplicate` values stop the run when the samplesheet is read, before any file is converted (the `bioreplicate` check in `diannExperimentalDesign` ran after every file was converted). `--mode fragpipe` is unchanged.
- DIA-NN and FragPipe use the spectra filename stem for every per-file `meta.id`. This prevents repeated injections from overwriting each other's outputs. DIA-NN per-run filenames change when the former sample or sample/fraction ID differs from the file stem. Both modes reject different files with the same stem, even in separate directories.
- TMT label check HTML report (`tmt_qc.py`): the "Expected Efficiency Values" list shows the `--pass-threshold` / `--warn-threshold` values; it had a fixed 97 % / 90 %, so with the pipeline's 95 % / 85 % (`conf/modules.config` `ext.pass_threshold` / `ext.warn_threshold`) a sample at 96 % was PASS in the status but "Acceptable (WARNING)" in the list. The `tmt_qc.py analyze` defaults are 0.95 / 0.85 (were 0.97 / 0.90), as in the pipeline and `tmt_qc_ionquant.py`. New test `tests/python/test_tmt_qc_report.py`.
- `PMULTIQC` stub (`modules/bigbio/pmultiqc`, local patch): the stub puts `multiqc_data.json` in `multiqc_data`, the folder name of a real run (`multiqc` without `-n`; the stub folder was `multiqc_report_data`). Before, the folder was empty, and object storage (an S3 work dir, for example AWS Batch) keeps no empty folder, so every `-stub` run with `PMULTIQC` failed with "Missing output file(s) `*_data`". New stub test `tests/modules/pmultiqc.nf.test`.
- The bookkeeping SDRF (`sdrf/samplesheet.sdrf.tsv`, `GENERATESDRFFROMSAMPLESHEET`) writes fraction 1 for a blank samplesheet `fraction` cell, as `parseSamplesheet` sets `meta.fraction`; before, `comment[fraction identifier]` was empty.
- The samplesheet SDRF now records each experimental condition in `factor value[condition]`. DIA-NN shares a condition across runs of the same sample, defaulting to its name if all conditions are blank. FragPipe defaults each blank to the sample name. The DIA-NN and FragPipe LFQ qpx exports include the condition in `obs["factor_condition"]`.
- The bookkeeping SDRF writes the samplesheet `bioreplicate` as `characteristics[biological replicate]` and gives all rows of a sample without one (its fractions, or its TMT channel in each plex file) one number, counted within its condition after the largest `bioreplicate` given there; a blank row of a sample whose other rows give one value takes that value, and a blank `condition` cell counts as the condition the sample's other rows give. Before, `generate_sdrf.py` numbered rows within each condition and ignored `bioreplicate`, so the fractions of one sample were different biological replicates in the SDRF, which the qpx export reads (`QPX_DIANN`, `QPXEXPORT`, `QPXFRAGPIPE`). Samplesheets with one row per sample and no `bioreplicate` give the same SDRF as before.
- The example LFQ samplesheet (`docs/usage.md`, `assets/samplesheet.csv`) gives each of its four samples its own `bioreplicate` (1-4). With 1 and 2 in each condition, `--mode diann` analyzed the four independent samples as two pairs (MSstats' repeated-measures design, one subject in both conditions); FragPipe still gets one group per sample.
- The samplesheet SDRF now distinguishes fractions and repeated injections by file stem in `assay name`. All TMT channels from one file share one assay. Unambiguous single-file samples keep their original assay names.

### Removed

- `--export_mztab`: it only chose pmultiqc's quantms plugin, and without a plugin pmultiqc writes no report (0.0.39 stopped with `No pmultiqc plugin selected`); DIA mode now always runs the quantms plugin.
- `DIANNR` (DIA-NN R matrices); `IQ` gives the MaxLFQ tables.
- `SKYLINE` (FragPipe on Linux does not run Skyline).
- `MSFRAGGER_INDEX`: MSFragger builds its pepindex inside every search task, as FragPipe does.
- Unused modules and subworkflows: `FRAGPIPE` (all-in-one), `PHILOSOPHER_PIPELINE`, `MZML_STATISTICS` (the nf-core `QUANTMSUTILS_MZMLSTATISTICS` runs), `SAMPLESHEET_CHECK`, `SDRF_PARSING`, `PREPROCESS_EXPDESIGN`, `FASTQC`, `INPUT_CHECK`, `CREATE_INPUT_CHANNEL`; SDRF input was never wired, the CSV samplesheet stays the only input.
- `lib/WorkflowUtils.groovy`; its functions are Nextflow functions in `subworkflows/local/utils_nfcore_msproteomics_pipeline/`.
- `conf/reference_proteomes.config` and `conf/reference_proteomes_ignored.config` (UniProt download), replaced by iProteomes.
- `conf/igenomes.config` and `conf/igenomes_ignored.config` (`skip_features: igenomes`).
- `conf/tests/test.config`.
- Slack / Microsoft Teams notifications (`--hook_url`, `assets/adaptivecard.json`, `assets/slackreport.json`).
- `.github/workflows/linting_comment.yml`.

### Known issues

- `params.pipelines_testdata_base_path` points at the `an-altosian/test-datasets` fork (`msproteomics` branch) until nf-core/test-datasets#1953 merges.
  After the merge it goes back to `https://raw.githubusercontent.com/nf-core/test-datasets/refs/heads/msproteomics`, together with the spectra URLs in `tests/fixtures/samplesheets/test_*.csv`.

### Parameters

| Old parameter                           | New parameter                    |
| --------------------------------------- | -------------------------------- |
| `--proteomes_base`                      | `--iproteomes_base`              |
| `--proteomes_ignore`                    | `--iproteomes_ignore`            |
|                                         | `--proteome`                     |
|                                         | `--save_reference`               |
|                                         | `--add_philosopher_decoy`        |
|                                         | `--add_philosopher_contaminants` |
|                                         | `--fragpipe_threads`             |
|                                         | `--metaproteomics_names_dmp`     |
|                                         | `--metaproteomics_nodes_dmp`     |
|                                         | `--diann_msstats_input`          |
|                                         | `--diann_msstats_mbr`            |
|                                         | `--msstatslfq_normalization`     |
|                                         | `--msstatslfq_mbimpute`          |
|                                         | `--msstatslfq_n_top_feature`     |
|                                         | `--fragpipe_msstats`             |
| `--acquisition_method`                  |                                  |
| `--add_decoys`                          |                                  |
| `--config_file`                         |                                  |
| `--decoy_method`                        |                                  |
| `--decoy_string`                        |                                  |
| `--decoy_string_position`               |                                  |
| `--decoy_tag`                           |                                  |
| `--enable_msstats`                      |                                  |
| `--fragment_method`                     |                                  |
| `--genome`                              |                                  |
| `--hook_url`                            |                                  |
| `--id_only`                             |                                  |
| `--is_phospho_data`                     |                                  |
| `--labelling_type`                      |                                  |
| `--local_input_type`                    |                                  |
| `--msfragger_num_slices`                |                                  |
| `--mzml_features`                       |                                  |
| `--peptide_fdr`                         |                                  |
| `--philosopher_database`                |                                  |
| `--protein_fdr`                         |                                  |
| `--psm_fdr`                             |                                  |
| `--shuffle_max_attempts`                |                                  |
| `--shuffle_sequence_identity_threshold` |                                  |
| `--skip_experimental_design_validation` |                                  |
| `--skip_factor_validation`              |                                  |
| `--skip_ms_validation`                  |                                  |
| `--test_mode`                           |                                  |
| `--tmt_annotation`                      |                                  |
| `--use_ols_cache_only`                  |                                  |
| `--validate_ontologies`                 |                                  |

Changed defaults:

| Parameter                        | Old default                                                | New default                                                                           |
| -------------------------------- | ---------------------------------------------------------- | ------------------------------------------------------------------------------------- |
| `--precursor_mass_tolerance`     | 20                                                         | 5                                                                                     |
| `--fragment_mass_tolerance`      | 20                                                         | 18                                                                                    |
| `--organism`                     | `Homo sapiens`                                             | none                                                                                  |
| `--pipelines_testdata_base_path` | `https://raw.githubusercontent.com/nf-core/test-datasets/` | `https://raw.githubusercontent.com/an-altosian/test-datasets/refs/heads/msproteomics` |

### Software dependencies

| Dependency | Old version                                 | New version                   |
| ---------- | ------------------------------------------- | ----------------------------- |
| MultiQC    | 1.33                                        | 1.35                          |
| OpenMS     | `bigbio/openms-tools-thirdparty` 2025.04.14 | 3.5.0                         |
| IQ (R)     | `dongzehe/iq:0.0.1`                         | 2.0.1                         |
| FragPipe   | 24.0 (fixed images)                         | 24.0 (`--fragpipe_container`) |
| DIA-NN     | 1.8.1                                       | 1.8.1 (pinned)                |
| nf-schema  | 2.5.1                                       | 2.5.1                         |
