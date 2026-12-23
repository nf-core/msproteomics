process LIMMA_PREPARE {
    tag "$meta.id"
    label 'process_single'

    conda "${moduleDir}/environment.yml"
    container "${ workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container ?
        'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/37/370b76e81fbff1ab2427ad3a246bca8a4aa578a68216a5e800dceaedf7bcfa40/data' :
        'community.wave.seqera.io/library/python:3.12.13--27a817c2c0890658' }"

    input:
    val(meta)
    path(pg_matrix)
    val(runs)

    output:
    tuple val(meta), path("${meta.id}.design.tsv"), path("${meta.id}.log2.tsv"), emit: tables
    tuple val("${task.process}"), val('python'), eval("python3 --version 2>&1 | cut -d' ' -f2"), emit: versions_python, topic: versions

    script:
    def spec = groovy.json.JsonOutput.toJson([runs: runs, comparison: meta])
    """
    diann_limma.py "${pg_matrix}" <<'LIMMA_DESIGN'
    ${spec}
    LIMMA_DESIGN
    """

    stub:
    """
    touch ${meta.id}.design.tsv ${meta.id}.log2.tsv
    """
}
