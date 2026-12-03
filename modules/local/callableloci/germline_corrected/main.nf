process CALLABLE_GERMLINE_CORRECTED {
    // Autosomal callable table of one cell restricted to what is also callable in the germline control. Rules: assets/callableloci/germline.awk.
    tag "$meta.sample"
    label 'process_low'

    container "${ workflow.containerEngine == 'singularity' && !task.ext.singularity_pull_docker_container ?
        'https://depot.galaxyproject.org/singularity/' + params.containers.bcftools :
        'biocontainers/' + params.containers.bcftools }"

    input:
    tuple val(meta), path(bed), path(control_bed)
    path germline_awk

    output:
    tuple val(meta), path("*.callableloci.autosomal.germline.corrected.txt"), emit: corrected
    path "versions.yml"                                                    , emit: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def prefix = task.ext.prefix ?: "${meta.sample}"
    """
    set -o pipefail

    gzip -dc $control_bed > control.states
    gzip -dc $bed > cell.states
    awk -f $germline_awk control.states cell.states > ${prefix}.callableloci.autosomal.germline.corrected.txt
    rm control.states cell.states

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        bcftools: \$(bcftools --version | sed '1!d; s/^.*bcftools //')
    END_VERSIONS
    """

    stub:
    def prefix = task.ext.prefix ?: "${meta.sample}"
    """
    touch ${prefix}.callableloci.autosomal.germline.corrected.txt

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        bcftools: \$(bcftools --version | sed '1!d; s/^.*bcftools //')
    END_VERSIONS
    """
}
