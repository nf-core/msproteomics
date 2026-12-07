/*
 * MERGESPLITSEARCH: Merge MSFragger split-database search results of one search.
 *
 * For each file of the search (one file, or all files of a joint search), collects pepXML, PIN,
 * and score histogram files from all database chunks and sums histograms; one MSFragger call
 * generates the expect functions of all files (msfragger_pep_split.py:114); then the search
 * results of each file are merged by re-ranking hits per spectrum.
 *
 * Faithfully ports the merge logic from FragPipe's msfragger_pep_split.py.
 *
 * Input:
 *   - meta: Sample metadata map (meta.joint_files for a joint search)
 *   - chunk_dirs: the MSFRAGGER --partial result directories of the search, in chunk order
 *     (pepXML, PIN and score histogram per chunk), staged as chunk_1..chunk_N
 *   - params_text: text of the file's search params (output_report_topN, output_max_expect,
 *     output_file_extension; msfragger_pep_split.py:76-80)
 *   - fasta: the full FASTA; its path in the task is written into the merged pepXML header
 *
 * Output:
 *   - pepxml: Merged pepXML files
 *   - pin: Merged PIN files
 *   - versions: Software versions
 */
include { fragpipeJavaMemGb; fragpipeTools; requireFragpipeLicenseAgreement; writeTextFile; shellArgs; msfraggerSplitMergeSettings; fragpipeJarLines } from '../../../subworkflows/local/utils_nfcore_msproteomics_pipeline/fragpipe_utils_a'
include { msfraggerStems } from '../../../subworkflows/local/utils_nfcore_msproteomics_pipeline/fragpipe_utils'

process MERGESPLITSEARCH {
    tag "${meta.id}"
    label 'process_medium'

    // No container directive — inherits process.container (the FragPipe image)
    // because this module uses MSFragger JAR for --generate_expect_functions

    input:
    tuple val(meta), path(chunk_dirs, stageAs: 'chunk_*'), val(params_text)
    // fasta: the full FASTA. msfragger_pep_split.py writes the params' database_name, the FASTA path the tools
    //   run with, into the merged header (:92-94, :302-303); here its path in the task, as MSFRAGGER's database_name
    path fasta

    output:
    tuple val(meta), path("${prefix}/*.pepXML"), emit: pepxml
    tuple val(meta), path("${prefix}/*.pin")   , emit: pin
    path "I_AGREE_FRAGPIPE_LICENSE_AGREEMENT", emit: license_agreement
    tuple val("${task.process}"), val('python'), eval('python3 --version 2>&1 | sed "s/Python //"'), emit: versions_python, topic: versions
    tuple val("${task.process}"), val('msfragger'), eval("cat .msfragger_version"), emit: versions_msfragger, topic: versions
    tuple val("${task.process}"), val('fragpipe'), eval("cat .fragpipe_version"), emit: versions_fragpipe, topic: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    // Exit if running this module with -profile conda / -profile mamba (copied from modules/nf-core/diann/main.nf)
    if (workflow.profile.tokenize(',').intersect(['conda', 'mamba']).size() >= 1) {
        error "MERGESPLITSEARCH module does not support Conda: it runs in the FragPipe image given with --fragpipe_container. Please use Docker / Singularity / Podman instead."
    }
    def args = task.ext.args ?: ''
    prefix = task.ext.prefix ?: "${meta.id}"
    def tools = fragpipeTools(task)
    def agreement = requireFragpipeLicenseAgreement(task)
    def mem = fragpipeJavaMemGb(task)
    def num_chunks = (chunk_dirs instanceof List ? chunk_dirs : [chunk_dirs]).size()
    def merge = msfraggerSplitMergeSettings(params_text)
    // the stems of the searched files in command order: the sample, or the files of a joint search
    def samples = meta.joint_files == null ? [prefix] : msfraggerStems(meta)
    // msfragger_cmd of msfragger_pep_split.py:73 (jvm_cmd + jar); generate_expect_cmd adds --license <file> (:114).
    // MSFragger finds ext/thermo and ext/bruker next to its jar; FragPipe passes no -Dlibs.* to it.
    def msfragger_cmd = "java -Duser.home={TASK_DIR} -jar -Dfile.encoding=UTF-8 -Xmx${mem}G ${tools.msfragger_jar} --license ${tools.license}"
    """
    ${writeTextFile('I_AGREE_FRAGPIPE_LICENSE_AGREEMENT', agreement)}
    ${fragpipeJarLines(tools, ['msfragger'])}
    echo "${tools.fragpipe_version}" > .fragpipe_version

    merge_split_search.py \\
        --sample_name ${shellArgs(samples)} \\
        --chunk_dirs ${(1..num_chunks).collect { i -> "chunk_${i}" }.join(',')} \\
        --num_chunks ${num_chunks} \\
        --msfragger_cmd ${shellArgs([msfragger_cmd])} \\
        --outdir . \\
        --output_report_topN ${merge.output_report_topN} \\
        --output_max_expect ${merge.output_max_expect} \\
        --output_file_extension ${merge.output_file_extension} \\
        --fasta_path ${shellArgs(["{TASK_DIR}/${fasta}"])} ${args}

    # Merged next to the LC-MS file as FragPipe writes them (summary_xml, msfragger_pep_split.py:397, :462),
    # then into ${prefix}/ like MSFRAGGER's results
    mkdir -p ${prefix}
    shopt -s nullglob
    # <stem>.<ext> or <stem>_rank<N>.<ext> (output_report_topN > 1), and <stem>.pin of each file
    for s in ${shellArgs(samples)}; do mv "\$s"[.]${merge.output_file_extension} "\$s"_rank*[.]${merge.output_file_extension} "\$s".pin ${prefix}/; done
    """

    stub:
    prefix = task.ext.prefix ?: "${meta.id}"
    def tools = fragpipeTools(task)
    def samples = meta.joint_files == null ? [prefix] : msfraggerStems(meta)
    """
    mkdir -p "${prefix}"
    touch ${samples.collect { s -> "'${prefix}/${s}.pepXML' '${prefix}/${s}.pin'" }.join(' ')}
    touch I_AGREE_FRAGPIPE_LICENSE_AGREEMENT
    echo "${tools.msfragger_version}" > .msfragger_version
    echo "${tools.fragpipe_version}" > .fragpipe_version
    """
}
