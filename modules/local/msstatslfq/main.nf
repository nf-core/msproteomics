/*
 * MSSTATSLFQ: MSstats label-free statistics on an MSstats input table (bin/msstats_plfq.R)
 *
 * Input:
 *   - msstats_csv_input: DIA-NN TSV or MSstats input CSV
 *   - input_format: diann for a native report, openms for quantms, fragpipe for IonQuant
 *   - contrasts / ref_condition: contrasts ('pairwise' or a list) and reference condition
 *   - remove_one_feat_prot / remove_few_measurements / feature_subset_protein / quant_summary_method / threshold: MSstats options
 *   - normalization / mbimpute / n_top_feature: MSstats dataProcess normalization ('equalizeMedians' or 'none'),
 *     model-based imputation of censored values, and the feature count of featureSubset 'topN'
 *
 * Output:
 *   - pdf: MSstats plots (optional)
 *   - msstats_csv: result tables: <input>_comparisons.csv and, with at least 2 runs, <input>_protein_level.csv
 *   - log: msstats.log
 *   - versions: versions.yml (topic: versions)
 */

process MSSTATSLFQ {
    tag "${msstats_csv_input.name}"
    label 'process_medium'
    conda "${moduleDir}/environment.yml"
    container "${ workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container ?
        'https://depot.galaxyproject.org/singularity/bioconductor-msstats:4.14.0--r44he5774e6_0' :
        'quay.io/biocontainers/bioconductor-msstats:4.14.0--r44he5774e6_0' }"

    input:
    path msstats_csv_input
    val contrasts                // "pairwise" or an explicit contrast list
    val ref_condition            // reference (control) condition, '' for none
    val remove_one_feat_prot     // boolean: removeOneFeatProts
    val remove_few_measurements  // boolean: removeFewMeasurements
    val feature_subset_protein   // featureSubset ("top3", "all", ...)
    val quant_summary_method     // summaryMethod ("TMP", "linear")
    val threshold                // adjusted p-value threshold
    val normalization            // dataProcess normalization: "equalizeMedians" or "none"
    val mbimpute                 // boolean: dataProcess MBimpute
    val n_top_feature            // dataProcess n_top_feature (featureSubset "topN")
    val input_format             // diann, openms or fragpipe
    path diann_support           // [experimental_design.tsv, msstats_diann.R] for diann, otherwise []
    val diann_mbr                // select Lib.* rather than Global.* q-values for the two-pass run

    output:
    // The generation of the PDFs from MSstats are very unstable, especially with auto-contrasts.
    // And users can easily fix anything based on the csv and the included script -> make optional
    path "*.pdf", emit: pdf, optional: true
    path "*.csv", emit: msstats_csv
    path "*.log", emit: log
    path "versions.yml" , emit: versions, topic: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def args = task.ext.args ?: ''
    // Keep result names stable when switching the MSstats input source.
    def prefix = input_format == 'diann' ? 'experimental_design_msstats_in' : msstats_csv_input.baseName
    def mbr_arg = input_format == 'diann' ? "--diann-mbr=${diann_mbr}" : ''
    def quotedContrasts = "'" + contrasts.toString().replace("'", "'\\''") + "'"
    def quotedReference = "'" + ref_condition.toString().replace("'", "'\\''") + "'"

    """
    msstats_plfq.R \\
        ${msstats_csv_input} \\
        ${quotedContrasts} \\
        ${quotedReference} \\
        ${remove_one_feat_prot} \\
        ${remove_few_measurements} \\
        ${feature_subset_protein} \\
        ${quant_summary_method} \\
        ${prefix} \\
        ${threshold} \\
        ${normalization} \\
        ${mbimpute} \\
        ${n_top_feature} \\
        --input-format=${input_format} ${mbr_arg} \\
        $args \\
        2>&1 | tee msstats.log

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        r-base: \$(echo \$(R --version 2>&1) | sed 's/^.*R version //; s/ .*\$//')
        bioconductor-msstats: \$(Rscript -e "library(MSstats); cat(as.character(packageVersion('MSstats')))" 2>/dev/null)
    END_VERSIONS
    """

    stub:
    """
    touch msstats_results.csv
    # The workflow tests inspect this comment in .command.sh without running R.
    # format=${input_format} mbr=${diann_mbr} features=${feature_subset_protein} remove_single=${remove_one_feat_prot}
    echo "Stub execution" > msstats.log

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        r-base: \$(echo \$(R --version 2>&1) | sed 's/^.*R version //; s/ .*\$//')
        bioconductor-msstats: \$(Rscript -e "library(MSstats); cat(as.character(packageVersion('MSstats')))" 2>/dev/null)
    END_VERSIONS
    """
}
