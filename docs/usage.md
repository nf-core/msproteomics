# nf-core/msproteomics: Usage

## Introduction

nf-core/msproteomics is a mass spectrometry proteomics preprocessing pipeline supporting DIA, DDA LFQ, TMT label check, and generic FragPipe workflows.
This document describes how to prepare input data, configure the pipeline, and run each workflow type.

> **New to the pipeline?** Start with the [Quick Start Guide](quickstart.md) for a 5-minute introduction.
> For database preparation, see the [Database Preparation Guide](database_guide.md).
> For pipeline design details, see the [Workflow Architecture](architecture.md).

## Input Format

### CSV Samplesheet

The pipeline accepts a CSV samplesheet describing your samples and their raw data file locations.

```bash
--input samplesheet.csv
```

Every samplesheet needs `sample` and `spectra`. With `--fragpipe_msstats`, also supply `experiment` and `bioreplicate` for every spectra file.

| Column                | Description                                                                                                 | Required |
| --------------------- | ----------------------------------------------------------------------------------------------------------- | -------- |
| `sample`              | Sample identifier; for TMT rows, the channel's sample name (`NA` excludes the channel)                      | Yes      |
| `spectra`             | Path or URI to a .raw, .mzML or .dia file or a Bruker .d directory, optionally .gz/.tar/.tar.gz/.zip        | Yes      |
| `condition`           | Experimental condition used in the samplesheet SDRF, TMT annotation, and the MSstats design for DIA-NN runs | No       |
| `label`               | Isobaric label channel (e.g., TMT126, TMT127N); leave empty for LFQ/DIA                                     | No       |
| `fraction`            | Fraction number for fractionated experiments; leave empty for single-shot                                   | No       |
| `experiment`          | FragPipe experiment name (the "Experiment" column of the FragPipe manifest)                                 | See text |
| `bioreplicate`        | FragPipe bioreplicate, an integer (the "Bioreplicate" column of the FragPipe manifest)                      | See text |
| `technical_replicate` | Injection number in the samplesheet SDRF. Supply a positive integer on every row or leave all rows blank.   | No       |
| `data_type`           | FragPipe data type: `DDA`, `DDA+`, `DIA`, `DIA-Quant`, `DIA-Lib` or `GPF-DIA` (the manifest's 4th column)   | No       |

DIA-NN and FragPipe use the spectra filename stem as the run ID (`meta.id`) for every input file, including single injections and fractions.
The pipeline removes the archive suffix, if present, and the data format extension. For example, `run.01.mzML.gz` gives `run.01`.
Each file needs a unique stem across the samplesheet, even when files are in different directories or have different extensions.
FragPipe combines the TMT channel rows for a single file into one run.

MSstats receives the input run labels without renumbering. Its converter removes punctuation when matching annotations.
If two labels such as `a.1` and `a1` would become identical, the step stops and names both runs.
The workflow restores unambiguous labels before fitting so the protein table retains the input names in `originalRUN`.

For example, if you injected sample `A` twice, you can record both technical replicates explicitly.

```csv
sample,spectra,condition,bioreplicate,technical_replicate
A,/data/raw/a1.mzML,control,7,1
A,/data/raw/a2.mzML,control,7,2
```

The runs are `a1` and `a2`. Both keep sample `A` and biological replicate `7`.
The samplesheet SDRF records `1` and `2` in `comment[technical replicate]`.
If you omit `technical_replicate` or leave the entire column blank, the samplesheet SDRF omits `comment[technical replicate]`.
If you need downstream tools such as OpenMS to distinguish repeated injections, supply their numbers explicitly. An omitted column means the technical replicate structure is unknown.
If you enter any numbers, supply a positive integer on every row, including each fraction and TMT channel.
A partially filled column stops the run and identifies the files with missing values. The pipeline never infers technical replicate numbers from filenames or row order.
This column does not affect run IDs, fraction numbers, FragPipe groups or the MSstats experimental design.

Compressed spectra and `.dia` files are for `--mode diann` only.
In `--mode diann`, `condition` and `bioreplicate` are one value per sample: a value given on any of a sample's rows applies to all of them, and two different values stop the run before any file is converted.
The SDRF records `condition` as `factor value[condition]`. DIA-NN uses the sample name if all its condition cells are blank. FragPipe uses the sample name for each blank cell independently.
In DIA-NN, `bioreplicate` is MSstats' `BioReplicate` (the subject a run measures).
A sample without a `bioreplicate` is its own subject: it gets a number after the largest given `bioreplicate` (the sample's number when no sample gives one).
Give two samples the same `bioreplicate` only when they measure the same subject (MSstats then treats a `bioreplicate` shared across conditions as a repeated-measures design).

By default, MSstats compares every pair of conditions. Set `--ref_condition A` to compare each other condition with `A`.
For explicit comparisons, use the samplesheet condition names and separate contrasts with a semicolon, as in `--contrasts 'B-A;C-A'`.
MSstats uses the longest matching name, so `--contrasts 'WT-1 - KO-1'` compares `WT-1` with `KO-1` even if `WT` is also a condition.
Use spaces around subtraction if the whole expression is itself a condition name.

You can combine conditions with `+`, `-`, parentheses and numeric weights.
For conditions `1`, `2` and `3`, `--contrasts '(2+3)/2-1'` compares the average of groups `2` and `3` with group `1`.
A divisor is always a number. When both operands of `*` are numeric condition names, the first is the weight, so `2*3` means twice group `3`.
Unknown conditions, malformed expressions and non-finite weights stop the MSstats step.

#### Optional DIA-NN limma comparisons

Enable `--mode diann --diann_limma` to analyse DIA-NN's final protein group MaxLFQ matrix with [limma](https://bioconductor.org/packages/limma/).
This runs alongside MSstats. Use `--skip_post_msstats` to skip MSstats independently.
The input is the native DIA-NN matrix, so IQ thresholds and any filtering applied only in MSstats or IQ do not affect these tests.

Give each sample a single run and each row an explicit `bioreplicate` subject ID.
Use at least two conditions with two or more subjects each.
For independent samples, use subject IDs unique across the experiment.
For paired samples, use the same set of subject IDs once per condition. The model uses `factor(subject)` for a fixed subject effect and keeps the supplied subject IDs.
Partial pairing, multiple fractions or injections per sample, and multiple runs of a subject within a condition are unsupported.

By default each pair is tested separately, with the alphabetically first condition as the target.
Use `--ref_condition control` to compare each other condition against control, or `--contrasts 'treated-control;recovery-control'` for specific comparisons.
Positive log₂ fold changes mean higher abundance in the target (left) condition.
Use spaces around the minus sign to separate hyphenated names. Ambiguous names and weighted contrasts are unsupported.

The pipeline matches matrix columns to prepared run filenames or stems and uses the samplesheet spectra file stems as run IDs. The limma reader reserves `probe_id` and `NA`, so these two file stems are unsupported.
It log₂ transforms finite positive intensities, leaves missing or nonpositive values missing and performs no imputation or additional normalization.
Each protein group needs at least two observed subjects per condition, or at least two complete pairs. For a paired test both entries of an incomplete pair are excluded for that protein.
The [nf-core limma module](https://nf-co.re/modules/limma_differential/) fits each comparison with `lmFit`, `contrasts.fit` and `eBayes`. Benjamini–Hochberg adjustment is applied across the tested protein groups within each comparison.

`--mode fragpipe` takes `.raw`, `.mzML` and Bruker `.d` LC-MS files and stops with an error on anything else (FragPipe 24.0 itself reads no compressed files).
Each Thermo `.raw` is converted to mzML with ThermoRawFileParser (`FRAGPIPE_RAW_TO_MZML`) before FragPipe runs, in both `--fragpipe_mode` values and the TMT label check: FragPipe never gets a `.raw`, because Thermo RawFileReader (batmass-io under Mono) misreads a staged symlink ("No open raw file", 0 scans). A Bruker `.d` goes to MSFragger as given (it needs the `.d` for ion mobility).
FragPipe workflows group files like FragPipe's `InputLcmsFile.getGroup()`.
When the workflow runs SpecLibGen (`speclibgen.run-speclibgen=true`) or DIA-NN (`diann.run-dia-nn=true`), every file is in one group, whatever its `experiment` and `bioreplicate`.
With `experiment` and `bioreplicate` set, the group is `<experiment>_<bioreplicate>`.
With only `bioreplicate` set, the group is `exp_<bioreplicate>`.
With only `experiment` set, the group is `<experiment>`.
With both blank, every file is in one group, which is the FragPipe default.
FragPipe replaces every character of `experiment` other than letters, digits and `_` with `_`.
Each group gets one Philosopher filter/report, one results directory and one IonQuant/TMT-Integrator experiment column.
The `condition` column does not affect grouping.
A blank `data_type` is guessed from the file path as FragPipe does: `DDA` if the path contains `dda` (any case), `_Q1.`, `_Q2.`, `_Q3.` or `_diatracer.`; else `DIA` if it contains `DIA`; else `DDA+` if it contains `WWA`; else `DDA`.
The data type selects the MSFragger parameter set (`fragger.params`, `fragger_dia.params` for DIA and DIA-Lib, `fragger_gpfdia.params`, `fragger_dda_plus.params`), the PercolatorOutputToPepXML mode (DDA only for `DDA`) and which files DIA-Umpire (not `DDA`, `DDA+` or `DIA-Quant`) and diaTracer (`DIA`, `DIA-Lib`, `GPF-DIA` `.d` files) process; their outputs are searched as `DDA`.
`DIA-Quant` files are not searched and do not go into the spectral library; they are only for DIA-NN quantification.
The samplesheet SDRF (`sdrf/samplesheet.sdrf.tsv`) records the original file's acquisition method before any conversion or preprocessing.
FragPipe data types `DDA` and `DDA+` map to data-dependent acquisition. `DIA`, `DIA-Quant`, `DIA-Lib` and `GPF-DIA` map to data-independent acquisition.

#### Spectral library and DIA-NN quantification (FragPipe pipeline mode)

With `speclibgen.run-speclibgen=true`, the pipeline runs FragPipe's own `tools/speclib/gen_con_spec_lib.py` with the arguments FragPipe builds (`CmdSpecLibGen`).
Its work directory holds `psm.tsv`, `peptide.tsv`, the validated pepXMLs (`interact-*.pep.xml`, or PTMProphet's `*.mod.pep.xml`) and `filelist_speclibgen.txt`, as FragPipe's does.
`speclibgen.convert-pepxml=true` (the FragPipe default) builds the library from the pepXMLs.
`speclibgen.convert-psm=true` builds it from `psm.tsv` rows and adds `--decoy_prefix <database.decoy-tag>`, the glyco option `--labile_mods` (`speclibgen.easypqp.labile_mode`) and `--max_glycan_q`.
Glyco modes need `convert-psm=true`; otherwise the run stops with FragPipe's message.
RT calibration (`speclibgen.easypqp.rt-cal`) is automatic, `Biognosys_iRT`, `ciRT`, `Pierce_iRT`, or `User provided RT calibration file` with the path in `speclibgen.easypqp.select-file.text`.
IM calibration is automatic or `User provided IM calibration file` with `speclibgen.easypqp.select-im-file.text`.
User calibration files must exist; they are staged into the task.

With `diann.run-dia-nn=true` and at least one `DIA` or `DIA-Quant` file, DIA-NN quantifies those files after SpecLibGen.
The pipeline runs the DIA-NN binary FragPipe 24.0 ships (`tools/diann/1.8.2_beta_8/linux/diann-1.8.1.8`, DIA-NN 1.8.2 Beta 8) from `--fragpipe_container` and stops when the binary reports another version.
DIA-NN reads SpecLibGen's `library.tsv`, or `diann.library` when the workflow sets an external library.
The command is FragPipe's: `--lib`, `--threads`, `--verbose 1`, `--out dia-quant-output/report.tsv`, `--qvalue`, `--matrix-qvalue`, `--matrices`, protein inference (`--no-prot-inf`, or `--relaxed-prot-inf --fasta` with `diann.redo-protein-inference`), `--smart-profiling`, the quantification strategy, `--report-lib-info` for MSstats, plexDIA flags, `diann.cmd-opts`, and `--cfg filelist_diann.txt` with the inputs largest first.
A `DIA` `.raw` file is quantified from its ThermoRawFileParser mzML; `DIA-Quant` files are used as given.
After DIA-NN, FragPipe's `Propagation`, `DiannToMsstats` (when `diann.generate-msstats=true`) and `FragReporter` run, and `experiment_annotation.tsv` is written.
FragPipe keeps the blank group in its work-directory root, and so does this pipeline: its results are published at the top of each tool's output directory (for example `philosopher/psm.tsv`).
With every group blank, IonQuant runs without `--multidir`, and FragPipe refuses match-between-runs (`ionquant.mbr=1`) in that case; the pipeline stops with FragPipe's message.

Example samplesheet (DIA or DDA LFQ, one group per biological replicate):

```csv
sample,spectra,condition,label,fraction,experiment,bioreplicate,technical_replicate
Sample_A1,/data/raw/A1.raw,control,,,control,1,1
Sample_A2,/data/raw/A2.raw,control,,,control,2,1
Sample_B1,/data/raw/B1.raw,treated,,,treated,3,1
Sample_B2,/data/raw/B2.raw,treated,,,treated,4,1
```

For TMT, one plex is one FragPipe group, so give every file of a plex the same `experiment` (and the same `bioreplicate`, or leave it blank).
List one row per channel and file; each file is searched once (FragPipe mode searches the ThermoRawFileParser mzML of each `.raw`).
For TMT rows, `sample` is the channel's sample name in the TMT annotation (FragPipe's `<channel> <sample>` annotation file), and `NA` excludes a channel.
Every channel of the label type set in the workflow file (`tmtintegrator.channel_num`) must be listed for each plex, as FragPipe requires.
A channel may appear once per plex; repeating it for each fraction file with the same sample and condition is allowed.
Sample names other than `NA` must be unique across plexes.
A plex without any labelled rows gets FragPipe's default annotation, which names each channel `<group>_<channel>` (`_<channel>` for the blank group).
No annotation is built when TMT-Integrator is disabled in the workflow file.

Example samplesheet (TMT-6, one plex split over two fractions):

```csv
sample,spectra,condition,label,fraction,experiment,bioreplicate,technical_replicate
Bridge,/data/raw/pool1_f1.raw,reference,TMT126,1,Pool1,,1
Ctrl_1,/data/raw/pool1_f1.raw,control,TMT127N,1,Pool1,,1
Ctrl_2,/data/raw/pool1_f1.raw,control,TMT128C,1,Pool1,,1
Trt_1,/data/raw/pool1_f1.raw,treated,TMT129N,1,Pool1,,1
Trt_2,/data/raw/pool1_f1.raw,treated,TMT130C,1,Pool1,,1
NA,/data/raw/pool1_f1.raw,NA,TMT131N,1,Pool1,,1
Bridge,/data/raw/pool1_f2.raw,reference,TMT126,2,Pool1,,1
```

The remaining rows repeat the channels for `pool1_f2.raw` (see `assets/samplesheet_tmt.csv`).

The pipeline internally generates an SDRF file from the samplesheet via the `GENERATESDRFFROMSAMPLESHEET` module.
This SDRF is used for bookkeeping and compatibility with downstream tools that expect SDRF-formatted metadata.
Each spectra file has one SDRF `assay name`. Fractions and repeated injections use the file stem. TMT channels from the same file share that stem and keep their individual `source name` and `comment[label]`.
A sample with a single unshared file keeps its sample name unless that would reuse another file's stem. Each combination of source, assay and label must be unique.

## Analysis Modes

The `--mode` parameter selects the analysis engine:

| Mode       | Description                                 | Engine                                       |
| ---------- | ------------------------------------------- | -------------------------------------------- |
| `diann`    | DIA quantitative proteomics                 | [DIA-NN](https://github.com/vdemichev/DiaNN) |
| `fragpipe` | DDA LFQ, TMT, or generic FragPipe workflows | [FragPipe](https://fragpipe.nesvilab.org/)   |

### DIA Mode (`--mode diann`)

DIA workflows use DIA-NN for library-free or library-based DIA analysis.
DIA-specific variants (e.g., phospho) are applied via `-c conf/variants/*.config` files (see [DIA Method Variants](#dia-method-variants)).

```bash
nextflow run nf-core/msproteomics \
  --mode diann \
  --input samplesheet.csv \
  --database /path/to/database.fasta \
  --outdir results \
  -profile docker
```

`--database` or `--proteome` ([iProteomes](#iproteomes)) is required. In FragPipe mode the FASTA is searched as given and must already contain decoys tagged with the workflow `database.decoy-tag`; `--add_philosopher_decoy` / `--add_philosopher_contaminants` adds decoys and contaminants first (FragPipe's "Add decoys", `philosopher database --custom <fasta> [--nodecoys] [--contam --contamprefix]`).
To use a custom database, provide `--database /path/to/database.fasta`.

#### MSstats input for DIA-NN

By default, MSstats uses [the MSstats team's DIA-NN converter](https://groups.google.com/g/msstats/c/dWY2TqnLEfg) on corrected fragment intensities. Supply the condition for each sample and use consistent biological replicate identifiers for paired observations. See [MSstats inputs and filters](modules/msstatslfq.md#usage).

- `--diann_msstats_input diann` uses the final DIA-NN report and all passing fragments by default. For the two-pass search it filters on library q-values. For non-MBR reports use `--diann_msstats_mbr false`.
- `--diann_msstats_input quantms` uses the previous precursor analysis with `top3` by default. Choose it for fractionated studies or to reproduce earlier runs.
- `--skip_post_msstats` skips this analysis. The quantms exports, including mzTab and Triqler, remain available regardless of the MSstats input.

The feature level changes the meaning of `top3` and `topN`. The native route selects fragments per protein and the quantms route selects precursors. Expect possible changes in protein coverage, abundance and differential results when switching. Use separate output directories when comparing analyses.

### FragPipe Mode (`--mode fragpipe`)

FragPipe mode supports DDA LFQ, TMT label check, TMT quantification, and generic FragPipe workflows.
The specific workflow is controlled by the `--fragpipe_workflow` and `--tmt_mode` parameters.
A workflow that runs MSBooster (the shipped `LFQ-MBR.workflow` and `TMT6.workflow` do) needs `--fragpipe_threads` unless the workflow file sets `workflow.threads`: MSBooster's RT fit depends on the thread count, so the pipeline does not pick one from the host as FragPipe does.

**DDA LFQ** -- uses MSFragger, MSBooster, Percolator, ProteinProphet, Philosopher, and IonQuant; pass the shipped `assets/LFQ-MBR.workflow` with `--fragpipe_workflow`:

```bash
nextflow run nf-core/msproteomics \
  --mode fragpipe \
  --fragpipe_container docker.io/<your-org>/fragpipe:24.0 \
  --fragpipe_workflow assets/LFQ-MBR.workflow \
  --fragpipe_threads 16 \
  --input samplesheet.csv \
  --database /path/to/uniprot_human.fasta \
  --outdir results \
  -profile docker
```

**TMT Label Check** -- assess TMT labeling efficiency; `--fragpipe_workflow` is not allowed here; `--tmt_type` selects the shipped `assets/TMT-labelcheck-229.workflow` (TMT6/10/11) or `assets/TMT-labelcheck-304.workflow` (TMT16/18/35/TMTpro):

```bash
nextflow run nf-core/msproteomics \
  --mode fragpipe \
  --fragpipe_container docker.io/<your-org>/fragpipe:24.0 \
  --tmt_mode labelcheck \
  --tmt_type TMT16 \
  --input samplesheet.csv \
  --database /path/to/uniprot_human.fasta \
  --outdir results \
  -profile docker
```

**TMT Quantification** -- full TMT isobaric quantification; it needs a TMT workflow file, e.g. FragPipe's own `TMT10.workflow` / `TMT16.workflow` (FragPipe's `workflows/` folder) or the shipped `assets/TMT6.workflow` (FragPipe's TMT10 workflow with `tmtintegrator.channel_num=TMT-6`):

```bash
nextflow run nf-core/msproteomics \
  --mode fragpipe \
  --fragpipe_container docker.io/<your-org>/fragpipe:24.0 \
  --fragpipe_threads 16 \
  --tmt_mode quant \
  --fragpipe_workflow /path/to/TMT10.workflow \
  --input samplesheet.csv \
  --database /path/to/uniprot_human.fasta \
  --outdir results \
  -profile docker
```

**Generic FragPipe** -- run any FragPipe workflow by providing a `.workflow` configuration file:

```bash
nextflow run nf-core/msproteomics \
  --mode fragpipe \
  --fragpipe_container docker.io/<your-org>/fragpipe:24.0 \
  --fragpipe_threads 16 \
  --fragpipe_workflow /path/to/custom.workflow \
  --input samplesheet.csv \
  --database /path/to/uniprot_human.fasta \
  --outdir results \
  -profile docker
```

### Understanding .workflow Files

FragPipe `.workflow` files are key=value configuration files that control which tools run and their parameters.
The pipeline ships four built-in workflow files in `assets/`:

| File                          | Use Case                                                       | Key Tools                                                                  |
| ----------------------------- | -------------------------------------------------------------- | -------------------------------------------------------------------------- |
| `LFQ-MBR.workflow`            | DDA label-free quantification with match-between-runs          | MSFragger, MSBooster, Percolator, ProteinProphet, IonQuant                 |
| `TMT-labelcheck-229.workflow` | TMT label check for TMT6/10/11 (mass 229 Da)                   | MSFragger, Percolator, ProteinProphet                                      |
| `TMT-labelcheck-304.workflow` | TMT label check for TMTpro/16/18/35 (mass 304 Da)              | MSFragger, Percolator, ProteinProphet                                      |
| `TMT6.workflow`               | TMT6 quantification (`--tmt_mode quant`, `-profile test_tmtq`) | MSFragger, MSBooster, Percolator, ProteinProphet, IonQuant, TMT-Integrator |

To create a custom `.workflow` file:

1. Open the [FragPipe GUI](https://fragpipe.nesvilab.org/) and configure your analysis
2. Save the workflow configuration (File > Export Workflow)
3. Provide the exported file to the pipeline with `--fragpipe_workflow /path/to/custom.workflow`

Key parameters users commonly tune in `.workflow` files:

- **Enzyme**: trypsin, lysc, chymotrypsin, etc.
- **Missed cleavages**: typically 1-2
- **Variable modifications**: oxidation (M), acetylation (protein N-term)
- **Mass tolerances**: precursor and fragment mass tolerances
- **Calibrate mass**: 0 (disabled), 1 (single pass), 2 (two pass, recommended)

> [!NOTE]
> TMT label check workflows use TMT as a **variable** modification (not fixed) to detect unlabeled peptides.
> This is intentional and differs from standard TMT quantification workflows.

FragPipe searches the FASTA the workflow names in `database.db-path`; the pipeline searches `--database` (or the iProteome), which replaces the workflow's `database.db-path`.
The workflow's path is a path on the machine that saved it (it cannot be read from Tower or AWS Batch), and renamed copies of one FASTA are normal, so a different file name only logs a warning naming both files.
The run stops, as FragPipe does ("FASTA file path is empty or the file is corrupted"), when `database.db-path` is FragPipe's `databases` folder, the value of a second-pass workflow, and on an empty `database.decoy-tag` ("Decoy protein prefix is empty. Please fix it in Database tab.").

Run-tab settings (`tab-run.*`) in pipeline mode:

- `tab-run.export_matched_fragments`: runs the matched-fragment export, as FragPipe.
- `tab-run.write_sub_mzml=true` runs FragPipe's first pass of its two-pass search, as FragPipe: MSFragger writes `<run>.mzBIN_all` and gets `--no-ptm-score-in-pin`, Philosopher Report prints decoys (the Run tab turns "Print decoys" on), Percolator saves `<run>_percolator.weights`, WriteSubMzml writes `fragpipe/<run>_sub.mzML`, and `fragpipe/fragpipe-second-pass.workflow` and `fragpipe/fragpipe-files-second-pass.fp-manifest` are written for the second pass.
  As in FragPipe, the run stops when MSFragger is off or a manifest file is DIA, GPF-DIA, DIA-Lib or DDA+; it also stops with a split database search (`msfragger.misc.slice-db` > 1), where FragPipe hands `--no-ptm-score-in-pin` to `msfragger_pep_split.py` as an LC-MS file and MSFragger stops with `Could not find MS file at <workdir>/--no-ptm-score-in-pin` (FragPipe 24.0 headless run).
  The second pass runs as in FragPipe on a samplesheet of the `_sub.mzML` files with `fragpipe-second-pass.workflow`: for a `_sub.mzML` input with its `<run>_percolator.weights` anywhere below the input's folder, MSFragger gets `--no-ptm-score-in-pin` and Percolator `--init-weights <weights> --static --override`; two weights files of the same name stop the run.
  As FragPipe, the second-pass workflow has an empty `database.decoy-tag` and the FragPipe `databases` folder as database, so the run stops on the empty decoy tag until both are set.
  MSFragger runs once per LC-MS file in the pipeline, so FragPipe's split of one MSFragger command at the command-line length limit (several commands per data type, each deciding `--no-ptm-score-in-pin` for its own files) does not arise.
- `tab-run.sub_mzml_prob_threshold`: WriteSubMzml leaves out the scans whose PSM probability in `psm.tsv` is above it.
- `tab-run.delete_temp_files` is ignored. FragPipe deletes temporary files from its work folder after the run (FragpipeRun.java:547-578; its own message says "It won't affect the result"); the pipeline keeps intermediate files in the Nextflow work directory and publishes the same results either way.

Settings after which FragPipe 24.0 aborts the run stop the pipeline with FragPipe's message:

- MSBooster with an open search (Da units, lower < -3, upper > 3), with neither Predict RT nor Predict spectra, or with a non-DIA-NN model (or Find best model) and an empty `msbooster.koina-url` (`CmdMSBooster.java:106-131`).
- Percolator without pin and pepXML, or PeptideProphet without pepXML, in `msfragger.output_format` (`FragpipeRun.java:252-266`).
- A labile search mode with `remainder_fragment_masses` and `localize_delta_mass=false` (`CmdMsfragger.java:418-427`).
- An enabled variable modification whose sites do not match `[A-Znc\[\]\^\*]+` (`CmdMsfragger.java:331-335`).
- A malformed `ptmshepherd.varmod_masses`, also with PTM-Shepherd off (`PtmshepherdPanel.java:816-829`).
- An IonQuant `excludemods` or `formula` value with whitespace, or a `light`, `medium` or `heavy` value with whitespace unless `ionquant.use-labeling=false` (FragPipe skips the labels then, `CmdIonquant.java:296-301`): FragPipe passes each as one argument, the pipeline splits the IonQuant options on spaces (the pipeline's own message, not FragPipe's).

Files named by a workflow (`msbooster.spectral-library-path`, `opair.oxonium_filtering_file`, `ptmshepherd.annotation_file` with the custom or glyco annotation option, the speclibgen RT and IM calibration files) are staged into the task; a path that does not exist stops the run.
`diann.cmd-opts` is passed to DIA-NN as one argument, as FragPipe does.

The `--fragpipe_mode` parameter controls execution mode:

- `pipeline` (default): Modular Nextflow subworkflow execution
- `headless`: Single-process FragPipe headless execution

### MSFragger search (`--msfragger_search`)

In `--fragpipe_mode pipeline`, `--msfragger_search` sets how the MSFRAGGER tasks search the LC-MS files.

| Value                | MSFRAGGER tasks                                                     |
| -------------------- | ------------------------------------------------------------------- |
| `per_file` (default) | One task for each LC-MS file, in parallel.                          |
| `joint`              | One task for each MSFragger params set, with all files of that set. |

`joint` starts MSFragger the way FragPipe 24.0 does (`CmdMsfragger.java:539-631`):

- One command for each data type: DDA (`fragger.params`, or `fragger_dda.params` when the run has DIA files), DDA+, DIA with DIA-Lib (`fragger_dia.params`) and GPF-DIA, in this order.
- The files of a command are in FragPipe's LC-MS order: the FragPipe groups sorted by name, and the manifest order in a group (`FragpipeRun.java:1274-1281`, `TabWorkflow.getLcmsFileGroups`).
  DIA-Umpire and diaTracer outputs take the place of their source file.
- `--no-ptm-score-in-pin` goes on a command when one of its files asks for it (`CmdMsfragger.java:586-629`).
- MSFragger writes one pepXML, PIN and score histogram for each file.
  The pipeline gives each file its own outputs, so the later steps get the same per-file inputs as in `per_file` mode.
- The task gets the default cpus and memory of the `FRAGPIPEHEADLESS` task (32 CPUs and 238 GB, `conf/base.config`).
  Thus `num_threads` (`task.cpus`) and `-Xmx` (0.9 x `task.memory`, as `--ram` of the headless run) are the values of a headless FragPipe run with the same configuration.
- The results of a joint task are in `msfragger/<params set>/` (for example `msfragger/fragger/`), not in `msfragger/<file>/`.
- The console log of a joint task is one log for each command, as in FragPipe.
- With a split database (`msfragger.misc.slice-db` > 1), FragPipe gives `msfragger_pep_split.py` the same files (`CmdMsfragger.java:557-631`), and `joint` runs its steps on all files of a params set:
  one `--split1` calibration (`MSFRAGGERCALIBRATE`, `msfragger_pep_split.py:502`), one set of optimized values for all files (`MSFRAGGERAPPLYCALIBRATION`, `:524-611`), one search of all files for each database chunk (`MSFRAGGER`, `:146-153`), and one `--generate_expect_functions` call over the histograms of all files before the merge of each file (`MERGESPLITSEARCH`, `:114`, `:488-496`).
  `MSFRAGGERCALIBRATE` and `MSFRAGGER` get the default cpus and memory of the `FRAGPIPEHEADLESS` task too; `MSFRAGGERAPPLYCALIBRATION` and `MERGESPLITSEARCH` get 2 CPUs and 14 GB.
  The chunk searches run as parallel tasks; the script runs them one after the other.

Limits of `joint`:

- FragPipe starts one more command for a data type when the next absolute file path would make the command line longer than 30000 characters (`CmdMsfragger.java:489`, `:604`).
  The task passes the staged file names, not the paths of a FragPipe run, so the pipeline does not apply this limit.

### SAINTexpress

SAINTexpress is an optional post-run step, not part of FragPipe's run: FragPipe runs it only from its Downstream tab's own Run button (`TabDownstream.java:114-145,220`), and `FragpipeRun.java` has no SAINTexpress step.
It runs when the `.workflow` file sets `saintexpress.run-saint-express=true`; there is no pipeline flag.
The pipeline runs it after the main analysis, as the Downstream tab's Run button does, logs that it does so, and writes it to its own output directory, `downstream/saintexpress/`: both modes (`spc`, `int`) on the work dir's `reprint.<mode>.tsv`.
IonQuant writes those tables when it runs.
Otherwise the pipeline runs Philosopher Abacus with `--reprint --razor` to produce them, a deliberate difference from FragPipe, whose own run conditions would not run Abacus; the Abacus outputs then appear only in the pipeline results.
A mode whose table is missing is skipped with FragPipe's error `Input file <path> is not accessible.`, logged and written to `downstream/saintexpress/saintexpress-<mode>/skipped_mode.txt`.
SAINTexpress scores each bait against the control IPs, so it needs at least one control IP.
A bait is a control when its name starts with `CONTROL` (`CmdSaintExpress.java:117-123`); Philosopher's reprint table labels a group `CONTROL` when its name contains `control` in any case (`lib/aba/pro.go:102-122`).
A mode whose table has no control IP is not run, a deliberate difference from FragPipe, which runs SAINTexpress anyway: the reason is logged and written to `downstream/saintexpress/saintexpress-<mode>/skipped_mode.txt`, and the run continues.
Without a control, FragPipe 24.0's `SAINTexpress-int` aborts (exit 134 after `L is larger than the number of control IPs.`), and so does FragPipe's Downstream Run; FragPipe's stock `glyco-N-LFQ` and `TMT10` workflows set `saintexpress.run-saint-express=true`, so this happened on data that are not affinity purifications.
The gate applies to both modes: on the same data `SAINTexpress-spc` does not abort, but it has no control IP to score against, so it is not run either.
With at least one control but fewer than `saintexpress.virtual-controls` (`-L`, 100 by default), SAINTexpress prints `L is larger than the number of control IPs.` and continues.
To get SAINTexpress scores, add control experiments (names starting with `CONTROL`).

### QC report (pmultiqc)

`--enable_pmultiqc` (on by default) writes a [pmultiqc](https://github.com/bigbio/pmultiqc) 0.0.48 report to `pmultiqc/` in every mode, with the `pmultiqc` module of [bigbio/nf-modules](https://github.com/bigbio/nf-modules) that quantms uses.
DIA mode runs its quantms plugin (`--quantms-plugin`) on the experimental design, the mzML statistics and the DIA-NN report.
FragPipe mode (both `--fragpipe_mode` values, and the TMT label check) runs its FragPipe plugin (`--fragpipe-plugin`) on FragPipe's work dir layout: each group's directory (its `psm.tsv` and `ion.tsv`), and of the work dir root the `psm.tsv` and `ion.tsv` of the blank group, IonQuant's `combined_protein.tsv`, `combined_peptide.tsv` and `combined_ion.tsv`, `fragpipe.workflow` and the manifest.
In pipeline mode these are the tables after the last IonQuant pass, or each group's final Philosopher Report directory when IonQuant does not run.
Percolator's `*_psms.tsv`, which a group directory keeps with `percolator.keep-tsv-files=true`, are not read: the plugin's table search is set to `psm.tsv`, `ion.tsv` and `combined_{protein,peptide,ion}.tsv`, and the task fails when pmultiqc reports a plugin error or finds nothing to report.
`--contaminant_string` (default `CONT`) marks contaminant proteins in both modes, matched anywhere in the protein name (the FragPipe plugin ignores case); `--skip_table_plots`, `--pmultiqc_idxml_skip` and `--quantification_method` apply to DIA mode only, as the FragPipe plugin reads none of them.

**Statistics (MSstats)** — `--fragpipe_msstats` reads the label-free IonQuant table `msstats.csv` in either FragPipe mode.
The workflow also accepts `MSstats.csv`. It requires exactly one of these files in the results root when enabled. It ignores tables in subdirectories and PTM-specific files.
It is the MSstats step of `--mode diann` (`MSSTATSLFQ`, `bin/msstats_plfq.R`) with the same options (`--contrasts`, `--ref_condition`, `--msstats_threshold`, `--msstats_remove_one_feat_prot`, `--msstatslfq_*`), and its results go to `<outdir>/msstats` ([output](output.md#msstats)).
Follow [FragPipe’s sample annotation guide](https://github.com/Nesvilab/FragPipe/blob/gh-pages/docs/tutorial_msstats.md#L23-L36). Set `experiment` to the condition and `bioreplicate` to the subject number for every spectra file. The workflow checks both before starting any task. The samplesheet’s `condition` column cannot substitute for `experiment`.
Choose experiment names that stay distinct when FragPipe replaces punctuation with underscores. For example, `A-B` and `A_B` both become `A_B`, so the workflow rejects this combination even if the files have different bioreplicates.
Give independent subjects distinct numbers across all conditions. Reuse a number across conditions for measurements of the same subject in a paired or repeated-measures design.
MSstats reads `Condition` and `BioReplicate` from IonQuant’s table. Missing values or conflicting assignments within a run stop the MSstats step. For `--contrasts` and `--ref_condition`, use the FragPipe condition names shown in `msstats/msstats.log`.
A TMT run, the TMT label check and a workflow without `ionquant.run-ionquant=true` stop before any task.
MSstats writes a protein abundance table for at least two runs, including single-condition experiments. Group comparisons require at least two conditions.

## qpx export (AnnData / MuData)

Every DIA-NN, FragPipe label-free (IonQuant) and TMT-Integrator run also writes its results as `.h5mu` (MuData), `.h5ad` (AnnData) and, for DIA-NN and FragPipe LFQ, the [QPX](https://github.com/bigbio/qpx) Parquet dataset to `<outdir>/qpx/` ([output docs](output.md#qpx-export)).
The export is on by default and a failed conversion fails the run; `--skip_qpx_export` turns it off.

| Run                                                             | Export                                                                      |
| --------------------------------------------------------------- | --------------------------------------------------------------------------- |
| `--mode diann`                                                  | `QPX_DIANN` (bigbio/nf-modules `qpx/diann`), then `QPXEXPORT`               |
| `--mode fragpipe`, IonQuant label-free, no TMT-Integrator       | `QPXFRAGPIPE` (IonQuant tables with FragPipe's `experiment_annotation.tsv`) |
| `--mode fragpipe`, TMT-Integrator                               | `TMTANNDATA` (every `abundance_<level>_<norm>.tsv`)                         |
| `--tmt_mode labelcheck`, or neither IonQuant nor TMT-Integrator | none                                                                        |

A FragPipe label-free export needs IonQuant's MaxLFQ intensities, which IonQuant writes only with at least 3 experiment+bioreplicate combinations; with fewer the run stops before any task and names `--skip_qpx_export`.
The DIA-NN export follows DIA-NN's own filters: the main report as DIA-NN filtered it (`--qvalue`), and the precursors at the matrix q-value the DIA-NN log states (1% by default, `--matrix-qvalue` in `--diann_additional_analysis_args`).
The `test` and `test_dda_lfq` profiles (2 experiments) skip the export; `test_dia` runs it with DIA-NN's `--matrix-qvalue 1` (capped at 0.05 by DIA-NN 1.8.1), because no protein group of its subset passes a 1% protein-group FDR.

## Key Parameters

| Parameter             | Description                                                    | Default                                     |
| --------------------- | -------------------------------------------------------------- | ------------------------------------------- |
| `--input`             | Path to CSV samplesheet                                        | Required                                    |
| `--mode`              | Analysis mode: `diann` or `fragpipe`                           | Required                                    |
| `--outdir`            | Output directory                                               | Required                                    |
| `--database`          | FASTA protein database                                         | `--database` or `--proteome` is required    |
| `--proteome`          | iProteome key ([iProteomes](#iproteomes))                      | None                                        |
| `--fragpipe_workflow` | FragPipe `.workflow` file (FragPipe mode)                      | Required; none with `--tmt_mode labelcheck` |
| `--tmt_mode`          | TMT analysis mode: `labelcheck` or `quant` (FragPipe mode)     | None                                        |
| `--fragpipe_mode`     | FragPipe execution mode: `pipeline` or `headless`              | `pipeline`                                  |
| `--msfragger_search`  | MSFragger search of pipeline mode: `per_file` or `joint`       | `per_file`                                  |
| `--skip_qpx_export`   | Skip the [qpx export](#qpx-export-anndata--mudata)             | `false`                                     |
| `--fragpipe_msstats`  | MSstats on label-free IonQuant's `msstats.csv` (FragPipe mode) | `false`                                     |
| `--enable_pmultiqc`   | pmultiqc QC report ([QC report](#qc-report-pmultiqc))          | `true`                                      |

## Container Requirements

### DIA Workflows

DIA workflows use publicly available containers for DIA-NN and associated tools.
No special licensing is required.

### FragPipe-Based Workflows (DDA LFQ, TMT, Generic)

Every FragPipe tool runs from one licensed FragPipe image, given with `--fragpipe_container` (there is no default image), as FragPipe runs all tools from one distribution.
With a container engine and no `--fragpipe_container`, the run stops.
You must build that image with the licensed tools (MSFragger, IonQuant, diaTracer) under your own license terms.
See [Docker build instructions](fragpipe-docker/README.md) for academic and commercial container builds.

**MSFragger, IonQuant and diaTracer are free for academic, non-commercial and educational use.**
Other users need a commercial license from [Fragmatics](https://www.fragmatics.com/), which took over commercial licensing from the University of Michigan on 1 May 2025.

## Profiles

Use `-profile` to select a software packaging method:

| Profile        | Description                                                                                                          |
| -------------- | -------------------------------------------------------------------------------------------------------------------- |
| `docker`       | Run with Docker containers (recommended)                                                                             |
| `singularity`  | Run with Singularity containers                                                                                      |
| `apptainer`    | Run with Apptainer containers                                                                                        |
| `podman`       | Run with Podman containers                                                                                           |
| `conda`        | Not supported: DIA-NN and the licensed FragPipe tools have no Conda packages                                         |
| `test`         | Minimal FragPipe DDA LFQ run (two human SILAC mzML subsets, `assets/LFQ-MBR.workflow`); needs `--fragpipe_container` |
| `test_full`    | Full-size FragPipe DDA LFQ run (PXD024427, the FragPipe LFQ tutorial, six runs); needs `--fragpipe_container`        |
| `test_dia`     | DIA-NN run on a small CPTAC CCRCC DIA mzML subset; runs with public containers only                                  |
| `test_dda_lfq` | FragPipe DDA LFQ run on the same data as `test`; needs `--fragpipe_container`                                        |
| `test_tmt`     | FragPipe TMT label check (TMT6, Erwinia mzML subsets); needs `--fragpipe_container`                                  |
| `test_tmtq`    | FragPipe TMT quantification (`assets/TMT6.workflow`, Erwinia mzML subsets); needs `--fragpipe_container`             |

Multiple profiles can be combined: `-profile test_dia,docker`, or `-profile test,docker --fragpipe_container <image>` for a FragPipe profile.

## Running the Pipeline

### Basic Execution

```bash
nextflow run nf-core/msproteomics \
  --mode diann \
  --input samplesheet.csv \
  --database /path/to/database.fasta \
  --outdir results \
  -profile docker
```

### Using a Parameters File

```bash
nextflow run nf-core/msproteomics -profile docker -params-file params.yaml
```

```yaml
input: "samplesheet.csv"
mode: "fragpipe"
fragpipe_container: "docker.io/<your-org>/fragpipe:24.0"
fragpipe_workflow: "assets/LFQ-MBR.workflow"
database: "/path/to/uniprot_human.fasta"
outdir: "results"
```

### Resuming a Failed Run

```bash
nextflow run nf-core/msproteomics \
  --mode diann \
  --input samplesheet.csv \
  --database /path/to/database.fasta \
  --outdir results \
  -profile docker \
  -resume
```

### Updating the Pipeline

```bash
nextflow pull nf-core/msproteomics
```

### Reproducibility

Specify a pipeline version with `-r` to ensure reproducible results:

```bash
nextflow run nf-core/msproteomics -r 1.0.0 \
  --mode diann \
  --input samplesheet.csv \
  --database /path/to/database.fasta \
  --outdir results \
  -profile docker
```

## Configuration Hierarchy

Both `--mode diann` and `--mode fragpipe` use `nextflow.config` for pipeline defaults and profiles.
The configuration includes the following files.

| File                                                | Purpose                                                                                                                                                  |
| --------------------------------------------------- | -------------------------------------------------------------------------------------------------------------------------------------------------------- |
| `conf/base.config`                                  | Sets CPU, memory and time limits for processes.                                                                                                          |
| `nfcore_custom.config` under `--custom_config_base` | Loads institutional profiles when a base is configured. With `NXF_OFFLINE` set, Nextflow skips remote HTTP(S) bases but can still use a local directory. |
| `conf/iproteomes.config`                            | Defines entries for `--proteome`. With `--iproteomes_ignore`, the pipeline loads `conf/iproteomes_ignored.config` instead.                               |
| `conf/modules.config`                               | Sets process arguments and controls which output files the pipeline publishes.                                                                           |

Use `-profile` to select a container engine, an institutional profile or a test dataset.
For example, `-profile test_dia,docker` runs the DIA test dataset with Docker.
Use `-c` to override settings with a configuration file. For example, `conf/variants/diaphos.config` sets the phospho DIA search and larger cpus, memory and time for the `process_low`, `process_medium` and `process_high` labels (the DIA-NN steps keep the resources `conf/base.config` sets for them by name), and `conf/instruments/*.config` sets instrument-specific m/z ranges and mass accuracies.
Parameters in `-params-file` override configuration defaults. Explicit command-line parameters take precedence over both.

In FragPipe mode, `--fragpipe_workflow` supplies the search and quantification settings.
For `--tmt_mode labelcheck`, omit `--fragpipe_workflow` and choose the reagent with `--tmt_type`.
The pipeline uses `assets/TMT-labelcheck-229.workflow` for `TMT6`, `TMT10` and `TMT11`, and `assets/TMT-labelcheck-304.workflow` for `TMT16`, `TMT18`, `TMT35` and `TMTPRO`.

## Input Files Are Never Written

Every task writes only inside its own work directory: no task writes into, or next to, your input files.
Inputs reach a task as links (local and HPC runs) or through Fusion (Seqera Platform), so a write next to an input would land in your data directory or input bucket.
Where a FragPipe tool rewrites or misreads an input (Thermo `.raw` files read by batmass-io, MSBooster's PIN files, a PeptideProphet pepXML whose path contains `interact`), the task works on its own copy of that file.

To check this on your own data with docker, mount the task inputs read-only in a custom config (`-c`); a task that tried to write an input would then fail:

```groovy
docker.writableInputMounts = false
```

The pipeline's own docker tests run this way (`tests/nextflow.config`).

## Custom Configuration

### Resource Requests

To change compute resources for specific processes, see the [nf-core resource tuning documentation](https://nf-co.re/docs/running/configuration/nextflow-for-your-system#customize-process-resources).
The FragPipe workflow processes get their default cpus and memory in `conf/base.config` from selectors on the fully qualified process name (`withName: '.*:(...)'`).
A custom config changes them with the same form, for example `process { withName: '.*:FRAGPIPEHEADLESS' { memory = 500.GB } }`; a selector on the bare name (`withName: 'FRAGPIPEHEADLESS'`) is applied before them, so it does not change their cpus or memory.

### Custom Tool Arguments

To pass additional arguments to specific tools, use the `ext.args` directive in a custom config file.
See the [nf-core tool arguments documentation](https://nf-co.re/docs/running/configuration/nextflow-for-your-system#modifying-tool-arguments).

### Resource Recommendations

Resource requirements depend on dataset size and analysis type:

| Dataset Size | Files  | Recommended Memory | Notes                                  |
| ------------ | ------ | ------------------ | -------------------------------------- |
| Small        | < 20   | 16 GB              | Default resources sufficient           |
| Medium       | 20-100 | 32 GB              | Increase MSFragger and IonQuant memory |
| Large        | 100+   | 64 GB              | Consider splitting into batches        |

- **DIA-NN library generation** is the most memory-intensive step; allocate 32-64 GB for large proteomes or phosphoproteomics
- **MSFragger** memory scales with database size; large databases (>100,000 sequences) may need 32+ GB
- **FragPipe headless mode** runs all tools in a single process and requires memory sufficient for the largest tool
- **FragPipe pipeline mode** distributes work across processes, allowing smaller per-process memory allocation

For cloud environments, memory-optimized instances are recommended (e.g., AWS r6i family, GCP n2-highmem).

> [!WARNING]
> Do not use `-c <file>` to specify pipeline parameters.
> Custom config files specified with `-c` must only be used for resource tuning, output directories, or module arguments (`ext.args`).

### Institutional Configs

The pipeline dynamically loads configurations from [nf-core/configs](https://github.com/nf-core/configs).
Check if your institution has a pre-configured profile available.

## Running on Seqera Platform (Tower)

### Nextflow Version

Set the Nextflow version in your launch pre-run script:

```bash
export NXF_VER=25.10.4
```

### Compute Environments

FragPipe processes require compute environments with sufficient memory.
Recommended instance families: `r6i` (memory-optimized).

## Pre-built DIA-NN Spectral Library

In-silico library generation (`DIANN_INSILICOLIBRARYGENERATION`) is the slowest DIA-NN step.
Give an existing library with `--diann_speclib` to skip it together with `QUANTMSUTILS_DIANNCFG`:

```bash
nextflow run main.nf --mode diann --input samplesheet.csv --database database.fasta \
    --diann_speclib /path/to/library.speclib --outdir results -profile docker
```

- The library goes to DIA-NN with `--lib` for the preliminary analysis; the empirical library is still assembled from your runs.
- DIA-NN 1.8.1 (the pipeline image) reads the compact `.speclib` format and table libraries (`.tsv`, `.xls`, `.txt`, `.csv`). `.parquet` libraries need DIA-NN 1.9 or later.
- `--database` is still required: DIA-NN uses the FASTA for protein inference.
- To skip the preliminary analysis and empirical library assembly as well, set `--diann_skip_preliminary_analysis` with `--diann_empirical_assembly_lib` and `--diann_empirical_assembly_log` (the library and log of a previous assembly).

## iProteomes

iProteomes are versioned reference proteomes with hosted indices, modelled on nf-core iGenomes.
`--proteome <key>` selects an entry of `conf/iproteomes.config` (`human_uniprot_reviewed_2026_03`, `mouse_uniprot_reviewed_2026_03`, `yeast_uniprot_reviewed_2026_03`).
`--iproteomes_base` is the root directory of the store; the repository has no default for it.

```bash
nextflow run main.nf --mode diann --input samplesheet.csv \
    --proteome human_uniprot_reviewed_2026_03 \
    --iproteomes_base /path/to/iproteomes --outdir results -profile docker
```

Entry paths in `conf/iproteomes.config` are relative to `--iproteomes_base` and joined with it at run time, so any params source (command line, `-params-file`, `-c`) works.

Each entry has:

| Field            | Meaning                                                                                       |
| ---------------- | --------------------------------------------------------------------------------------------- |
| `organism`       | Organism of the SDRF bookkeeping when `--organism` is not set                                 |
| `fasta`          | Protein FASTA                                                                                 |
| `fragpipe_fasta` | Optional FASTA with `rev_` decoys and contaminants (`philosopher database --custom --contam`) |
| `diann_speclib`  | Optional DIA-NN predicted spectral library of `fasta`                                         |

Resolution follows the nf-core iGenomes pattern: a user parameter wins over the iProteome, which wins over building in the pipeline.

| Mode     | User parameter                  | iProteome                                             | Built in the pipeline                                                                                                                                                   |
| -------- | ------------------------------- | ----------------------------------------------------- | ----------------------------------------------------------------------------------------------------------------------------------------------------------------------- |
| DIA-NN   | `--database`, `--diann_speclib` | `fasta`; `diann_speclib` when `--database` is not set | In-silico library (`DIANN_INSILICOLIBRARYGENERATION`)                                                                                                                   |
| FragPipe | `--database`                    | `fragpipe_fasta`, else `fasta`                        | Decoys and contaminants only with `--add_philosopher_decoy` / `--add_philosopher_contaminants`; otherwise `CHECKDBCONFIG` fails like FragPipe on a FASTA without decoys |

- `--database` replaces the iProteome FASTA, so the hosted DIA-NN library (built from the iProteome FASTA) is not used.
- The hosted DIA-NN library is used only when the run's digest and modification settings (`--enzyme`, `--fixed_mods`, `--variable_mods`, `--max_mods`, `--allowed_missed_cleavages`, peptide length, precursor charge, `--met_excision`, the m/z ranges, the library mass accuracies and `--additional_insilico_args`) equal those recorded in the iProteome's `<iproteomes_base>/<key>/meta.json` (`diann_library_settings`, derived from `build_commands.diann`; numbers compare as numbers, modification lists as sets); otherwise the run stops and names the differing settings.
- With `--add_philosopher_decoy` / `--add_philosopher_contaminants` the plain `fasta` is updated by Philosopher and `fragpipe_fasta` is not used.
- An entry that declares an index (`diann_speclib`, `fragpipe_fasta`) whose path is empty, missing or unreadable stops the run; an entry that does not declare it has the pipeline build it.
- `--save_reference` publishes what the pipeline built to `<outdir>/proteome/`: the DIA-NN library to `diann/`, the Philosopher-updated database to `fragpipe/`.
- `--iproteomes_ignore` skips `conf/iproteomes.config`.
- To add an entry, copy one in `conf/iproteomes.config` (or a custom `-c` file) with paths relative to `--iproteomes_base`, and put a `meta.json` in `<iproteomes_base>/<key>/` for a hosted DIA-NN library.

## DIA-NN Mass Accuracy

With `--diann_mass_acc_automatic true` (default) DIA-NN takes the mass accuracies its preliminary analysis recommends.
With `--diann_mass_acc_automatic false` it uses `--precursor_mass_tolerance` (MS1, default 5 ppm) and `--fragment_mass_tolerance` (MS2, default 18 ppm); DIA-NN supports ppm only.
`--diann_library_ms1_acc` / `--diann_library_mass_acc` set the accuracy of in-silico library generation.

## Instrument-Specific Settings

DIA-NN in-silico library generation uses different m/z ranges and mass accuracy settings depending on the mass spectrometer.
The pipeline ships per-instrument config files in `conf/instruments/` that override the defaults when included with `-c`.
Each also sets `precursor_mass_tolerance` and `fragment_mass_tolerance` to the library MS1 and MS2 accuracies, which DIA-NN uses when `--diann_mass_acc_automatic false`.

| Abbreviation | Instrument          | Config File                                       | diann_min_pr_mz | diann_max_pr_mz | diann_min_fr_mz | diann_max_fr_mz | diann_library_mass_acc | diann_library_ms1_acc |
| ------------ | ------------------- | ------------------------------------------------- | --------------- | --------------- | --------------- | --------------- | ---------------------- | --------------------- |
| ASC          | Thermo Ascend       | `conf/instruments/thermo_ascend.config` (default) | 350             | 1050            | 200             | 1800            | 18                     | 5                     |
| FLX          | Bruker timsTOF Flex | `conf/instruments/bruker_flex.config`             | 100             | 1700            | 100             | 1700            | 15                     | 15                    |

Usage example:

```bash
nextflow run nf-core/msproteomics \
  --mode diann \
  --input samplesheet.csv \
  --database /path/to/database.fasta \
  --outdir results \
  -c conf/instruments/bruker_flex.config \
  -profile docker
```

Thermo Ascend users can omit the `-c` flag since the defaults are already optimized for Ascend instruments.

## DIA Method Variants

Specialized DIA analysis modes are available as variant config files in `conf/variants/`.
These configs adjust DIA-NN parameters (e.g., variable modifications, phosphosite monitoring) for specific experimental designs.

| Variant               | Config File                    | Description                                        |
| --------------------- | ------------------------------ | -------------------------------------------------- |
| DIA Phosphoproteomics | `conf/variants/diaphos.config` | Phosphosite localization with UniMod:21 monitoring |

Usage example:

```bash
nextflow run nf-core/msproteomics \
  --mode diann \
  --input samplesheet.csv \
  --database /path/to/database.fasta \
  --outdir results \
  -c conf/variants/diaphos.config \
  -profile docker
```

Variant configs can be combined with instrument configs by specifying multiple `-c` flags:

```bash
nextflow run nf-core/msproteomics \
  --mode diann \
  --input samplesheet.csv \
  --database /path/to/database.fasta \
  --outdir results \
  -c conf/instruments/bruker_flex.config \
  -c conf/variants/diaphos.config \
  -profile docker
```

## Nextflow Memory Requirements

To limit Nextflow's JVM memory usage, add the following to your environment:

```bash
NXF_OPTS='-Xms1g -Xmx4g'
```

## Further Reading

- [Quick Start Guide](quickstart.md) -- Get running in 5 minutes
- [Output Documentation](output.md) -- Interpreting pipeline results
- [Database Preparation](database_guide.md) -- Choosing and preparing FASTA databases
- [Workflow Architecture](architecture.md) -- Pipeline design and workflow routing
- [Troubleshooting](troubleshooting.md) -- Common errors and solutions
