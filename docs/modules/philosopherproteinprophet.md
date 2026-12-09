# PHILOSOPHERPROTEINPROPHET

Statistical protein inference using ProteinProphet via Philosopher.

## Description

ProteinProphet is a statistical model for protein inference from peptide identifications, handling shared peptides and computing protein-level probabilities considering peptide degeneracy.
This module takes multiple pepXML files, writes them to a filelist, initializes a Philosopher workspace, and runs ProteinProphet with `--output combined`.
It produces `combined.prot.xml` and passes through the input pepXML files for downstream use.
ProteinProphet reads protein lengths, descriptions and coverage from the last FASTA path the pepXMLs name (`search_database` from the search or the split-database merge, `database_refresh_timestamp` from PeptideProphet's refresh), an absolute path in the work dir of the task that wrote that path. When that task ran in a scratch directory (`process.scratch`, and by default every task on AWS Batch or Google Batch without Fusion), the path is gone; the module then replaces that pepXML at its FragPipe location by a copy that names the staged FASTA (`bin/pepxml_relocate_database.py`), so the result is the same as in FragPipe's single work dir. The task fails when ProteinProphet still reports that it cannot open the FASTA (`Cannot find database`, `Cannot open DB`).

## Inputs

| Channel      | Type        | Description                                                  |
| ------------ | ----------- | ------------------------------------------------------------ |
| meta         | val(map)    | Sample/experiment metadata                                   |
| pepxml_files | path        | PepXML files from Percolator or PeptideProphet (`*.pep.xml`) |
| config_cli   | val(string) | ProteinProphet CLI options (e.g., `--maxppmdiff 2000000`)    |
| database     | path        | The run's FASTA, staged as `database/<name>`                 |

## Outputs

| Channel              | Type             | Description                                                       |
| -------------------- | ---------------- | ----------------------------------------------------------------- |
| results_dir          | tuple(val, path) | Output directory `${prefix}` with ProteinProphet results and logs |
| protxml              | tuple(val, path) | `${prefix}/combined.prot.xml` protein inference results           |
| pepxml               | tuple(val, path) | Pass-through of input pepXML files for downstream synchronization |
| versions_philosopher | topic: versions  | Philosopher version                                               |
| versions_fragpipe    | topic: versions  | FragPipe version                                                  |

## Parameters

| Parameter              | Default                                           | Description                                                                           |
| ---------------------- | ------------------------------------------------- | ------------------------------------------------------------------------------------- |
| ext.args               | ''                                                | Additional command-line arguments appended after `config_cli` and `--output combined` |
| ext.prefix             | `${meta.id}`                                      | Output directory name                                                                 |
| ext.fragpipe_tools_dir | `/fragpipe_bin/fragpipe-24.0/fragpipe-24.0/tools` | FragPipe tools directory                                                              |

## Container

The licensed FragPipe image given with `--fragpipe_container`.

## Usage

Used in the `FRAGPIPE_INFERENCE` subworkflow (`subworkflows/local/fragpipe_inference/main.nf`) for aggregate protein inference across all samples before per-sample PHILOSOPHERFILTER.

## References

- [ProteinProphet](https://proteinprophet.sourceforge.net/)
- [Publication](https://doi.org/10.1021/ac0341261)
