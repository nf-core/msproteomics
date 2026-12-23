include { limmaDesign } from '../utils_nfcore_msproteomics_pipeline/limma'
include { LIMMA_PREPARE } from '../../../modules/local/limma_prepare/main'
include { LIMMA_DIFFERENTIAL } from '../../../modules/nf-core/limma/differential/main'

workflow DIANN_LIMMA {
    take:
    ch_files      // [meta, prepared file]
    ch_pg_matrix  // [meta, final DIA-NN protein group matrix]
    reference
    contrasts

    main:
    ch_rows = ch_files
        .map { meta, ms_file -> [meta, ms_file.name] }
        .toSortedList { a, b -> a[1] <=> b[1] }
    ch_design = ch_rows.map { rows -> limmaDesign(rows, reference, contrasts) }
    ch_runs = ch_rows.map { rows ->
        rows.collect { meta, name ->
            [id: meta.id, run: name, sample: meta.sample, condition: meta.condition, subject: meta.bioreplicate]
        }
    }
    LIMMA_PREPARE(
        ch_design.flatMap { design -> design.comparisons },
        ch_pg_matrix.map { _meta, matrix -> matrix }.first(),
        ch_runs
    )
    LIMMA_DIFFERENTIAL(
        ch_design.map { design -> [[id: 'diann'], '', '', '', design.formula, 'treatment'] },
        LIMMA_PREPARE.out.tables
    )

    emit:
    results = LIMMA_DIFFERENTIAL.out.results
    tables = LIMMA_PREPARE.out.tables
}
