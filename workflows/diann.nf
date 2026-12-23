/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    DIA WORKFLOW
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

include { generateSdrfBookkeeping; resolveProteome; resolveOrganism; resolveDatabase; resolveDiannSpeclib; diannExperimentalDesign } from '../subworkflows/local/utils_nfcore_msproteomics_pipeline'

// SDRF generation (bookkeeping only)
include { GENERATESDRFFROMSAMPLESHEET } from '../modules/local/generatesdrffromsamplesheet/main'

// DIA workflow modules
include { FILE_PREPARATION       } from '../subworkflows/local/file_preparation/main'
include { DIA_PROTEOMICS_ANALYSIS } from '../subworkflows/nf-core/dia_proteomics_analysis/main'
include { MSSTATSLFQ as MSSTATS } from '../modules/local/msstatslfq/main'
include { DIANN_LIMMA            } from '../subworkflows/local/diann_limma/main'
include { IQ                     } from '../modules/local/iq/main'
include { PMULTIQC               } from '../modules/bigbio/pmultiqc/main'
include { QPX_DIANN              } from '../modules/bigbio/qpx/diann/main'
include { QPXEXPORT              } from '../modules/local/qpxexport/main'

// Samplesheet parsing (shared with the FragPipe workflows)
include { parseSamplesheet       } from '../subworkflows/local/utils_nfcore_msproteomics_pipeline/fragpipe_utils'

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    WORKFLOW
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

workflow MSPROTEOMICS_DIANN {

    main:
    // DIA-NN runs, so FragPipe's getGroup() rule puts every file in the single group "". One condition and one
    // bioreplicate per sample (the experimental design's sample table), checked here before any file is converted.
    ch_input = channel.fromList(parseSamplesheet(params.input, "${projectDir}/assets/schema_input.json", true, true))

    // iProteome (--proteome): fasta and hosted DIA-NN library; --database / --diann_speclib win
    def proteome = resolveProteome(params)
    def database = resolveDatabase(proteome, params)
    // --diann_speclib > the iProteome's hosted library > built by DIANN_INSILICOLIBRARYGENERATION.
    // Every check that can stop the run comes before the first channel operator: an error() raised while
    // operators exist aborts them, and an interrupted collectFile can log its ClosedByInterruptException
    // first, which Nextflow then prints instead of the error (LoggerHelper prints only the first ERROR).
    def diann_speclib = resolveDiannSpeclib(proteome, params)

    GENERATESDRFFROMSAMPLESHEET(
        channel.fromPath(params.input, checkIfExists: true),
        generateSdrfBookkeeping(params, resolveOrganism(proteome, params), [:]),
        file(database, glob: false, checkIfExists: true)
    )

    // Convert raw files if needed
    FILE_PREPARATION(ch_input, params.reindex_mzml, params.openms_peakpicking, params.convert_dotd)

    // DIA-NN input: one item per MS file with the search settings (precursor = MS1, fragment = MS2 tolerance)
    ch_dia_input = FILE_PREPARATION.out.results.map { meta, ms_file ->
        [
            meta,
            ms_file,
            params.enzyme,
            params.fixed_mods ?: '',
            params.variable_mods ?: '',
            params.precursor_mass_tolerance,
            params.fragment_mass_tolerance,
            params.precursor_mass_tolerance_unit,
            params.fragment_mass_tolerance_unit
        ]
    }

    // glob: false keeps the query string of a UniProt REST URL (fromPath treats '?' as a glob; nf-core/msproteomics e5ce83c)
    ch_searchdb = channel.fromPath(database, glob: false, checkIfExists: true).map { fasta -> [[id: fasta.baseName], fasta] }

    // Experimental design in the quantms two-section format read by QUANTMSUTILS_DIANN2MZTAB (diannExperimentalDesign)
    ch_expdesign = FILE_PREPARATION.out.results
        .map { meta, ms_file -> [meta, ms_file.name] }
        .toSortedList { a, b -> a[1] <=> b[1] }
        .map { rows -> diannExperimentalDesign(rows) }
        .collectFile(name: 'experimental_design.tsv')
        .map { expdesign -> [[id: 'experiment'], expdesign] }

    // Pre-built in-silico spectral library (skips QUANTMSUTILS_DIANNCFG and in-silico generation), resolved above
    ch_speclib = diann_speclib
        ? channel.of(file(diann_speclib, checkIfExists: true))
        : channel.empty()

    // Pre-built empirical library and its assembly log (skips preliminary analysis and assembly)
    if (params.diann_skip_preliminary_analysis) {
        if (!params.diann_empirical_assembly_lib || !params.diann_empirical_assembly_log) {
            error("--diann_skip_preliminary_analysis needs --diann_empirical_assembly_lib and --diann_empirical_assembly_log")
        }
        ch_empirical_lib = channel.of(file(params.diann_empirical_assembly_lib, checkIfExists: true))
        ch_empirical_log = channel.of(file(params.diann_empirical_assembly_log, checkIfExists: true))
    } else {
        ch_empirical_lib = channel.empty()
        ch_empirical_log = channel.empty()
    }

    DIA_PROTEOMICS_ANALYSIS(
        ch_dia_input,
        ch_searchdb,
        ch_expdesign,
        [params.diann_random_preanalysis, params.diann_empirical_assembly_ms_n, params.diann_random_preanalysis_seed],
        params.diann_scan_window,
        params.diann_mass_acc_automatic,
        params.diann_scan_window_automatic,
        params.diann_debug,
        params.diann_pg_level,
        ch_speclib,
        ch_empirical_lib,
        ch_empirical_log
    )

    // Post-processing
    ch_diann_report = DIA_PROTEOMICS_ANALYSIS.out.diann_report.map { _meta, report -> report }
    IQ(ch_diann_report, params.diann_maxlfq_q, params.diann_maxlfq_pgq, params.contaminant_pattern ?: '')

    if (params.diann_limma) {
        DIANN_LIMMA(
            FILE_PREPARATION.out.results,
            DIA_PROTEOMICS_ANALYSIS.out.pg_matrix,
            params.ref_condition ?: '',
            params.contrasts
        )
    }

    if (!params.skip_post_msstats) {
        // Both inputs are single-study tables. Only the native converter needs the design.
        def native_input = params.diann_msstats_input == 'diann'
        ch_msstats_table = native_input
            ? ch_diann_report
            : DIA_PROTEOMICS_ANALYSIS.out.msstats_in.map { _meta, msstats -> msstats }
        ch_msstats_support = native_input
            ? ch_expdesign.map { _meta, design -> [design, file("${projectDir}/bin/msstats_diann.R", checkIfExists: true)] }.first()
            : []
        MSSTATS(
            ch_msstats_table,
            params.contrasts,
            params.ref_condition ?: '',
            params.msstats_remove_one_feat_prot == null ? true : params.msstats_remove_one_feat_prot,
            params.msstatslfq_removeFewMeasurements,
            params.msstatslfq_feature_subset_protein ?: (native_input ? 'all' : 'top3'),
            params.msstatslfq_quant_summary_method,
            params.msstats_threshold,
            params.msstatslfq_normalization,
            params.msstatslfq_mbimpute,
            params.msstatslfq_n_top_feature,
            native_input ? 'diann' : 'openms',
            ch_msstats_support,
            native_input && params.diann_msstats_mbr
        )
    }

    // qpx export (.h5mu / .h5ad / QPX Parquet under <outdir>/qpx) of the final quantification: QPX_DIANN
    // (bigbio) converts its report, pg_matrix and log with the samplesheet's SDRF and the searched FASTA,
    // QPXEXPORT checks the dataset and writes the MuData / AnnData, filtering precursors at DIA-NN's matrix q-value
    if (!params.skip_qpx_export) {
        def ch_qpx_diann = DIA_PROTEOMICS_ANALYSIS.out.diann_report
            .join(DIA_PROTEOMICS_ANALYSIS.out.pg_matrix, failOnMismatch: true, failOnDuplicate: true)
            .join(DIA_PROTEOMICS_ANALYSIS.out.diann_log, failOnMismatch: true, failOnDuplicate: true)
        def ch_sdrf = GENERATESDRFFROMSAMPLESHEET.out.sdrf.first()
        QPX_DIANN(
            ch_qpx_diann.map { _meta, report, _pg_matrix, _log -> report },
            ch_qpx_diann.map { _meta, _report, pg_matrix, _log -> pg_matrix },
            ch_sdrf,
            ch_qpx_diann.map { _meta, _report, _pg_matrix, log -> log },
            '',
            file(database, glob: false, checkIfExists: true)
        )
        QPXEXPORT(
            QPX_DIANN.out.qpx_dataset
                .map { dataset -> [dataset] }  // one list of Parquet files, kept as one element by combine
                .combine(DIA_PROTEOMICS_ANALYSIS.out.pg_matrix.map { _meta, pg_matrix -> pg_matrix })
                .combine(DIA_PROTEOMICS_ANALYSIS.out.diann_log.map { _meta, log -> log })
                .map { dataset, pg_matrix, log -> [[id: 'diann'], dataset, pg_matrix, log] },
            ch_sdrf
        )
    }

    // Proteomics QC report (pmultiqc) over the mzTab, experimental design, mzML statistics and DIA-NN report;
    // multiqc_config.yml is staged with them (ext.args --config), as in bigbio/quantmsdiann
    if (params.enable_pmultiqc) {
        def pmultiqc_config = file("${projectDir}/assets/multiqc_config.yml", checkIfExists: true)
        PMULTIQC(
            DIA_PROTEOMICS_ANALYSIS.out.final_result.map { _meta, mztab -> mztab }
                .mix(
                    ch_expdesign.map { _meta, expdesign -> expdesign },
                    DIA_PROTEOMICS_ANALYSIS.out.mzml_statistics.map { _meta, stats -> stats },
                    ch_diann_report,
                    channel.of(pmultiqc_config)
                )
                .collect(sort: true)
        )
    }

    emit:
    multiqc_files = channel.empty() // every module reports its version on the 'versions' topic (main.nf collects them)
}

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    THE END
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/
