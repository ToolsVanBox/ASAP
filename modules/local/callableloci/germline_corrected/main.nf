process CALLABLE_GERMLINE_CORRECTED {
    // Autosomal callable table of one cell restricted to what is also callable in the germline control and not on the mutation blacklist.
    // Rules: assets/callableloci/germline_corrected.sh.
    tag "$meta.sample"
    label 'process_low'

    container "${ workflow.containerEngine == 'singularity' && !task.ext.singularity_pull_docker_container ?
        'https://depot.galaxyproject.org/singularity/' + params.containers.bedtools :
        'biocontainers/' + params.containers.bedtools }"

    input:
    tuple val(meta), path(bed), path(control_bed)
    path blacklist_bed          // [] = no blacklist
    path script_file

    output:
    tuple val(meta), path("*.callableloci.autosomal.germline.corrected.txt"), emit: corrected
    path "versions.yml"                                                    , emit: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def prefix = task.ext.prefix ?: "${meta.sample}"
    def blacklist = blacklist_bed ?: ''
    """
    bash $script_file $bed $control_bed $blacklist > ${prefix}.callableloci.autosomal.germline.corrected.txt

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        bedtools: \$(bedtools --version | sed 's/^bedtools v//')
    END_VERSIONS
    """

    stub:
    def prefix = task.ext.prefix ?: "${meta.sample}"
    """
    touch ${prefix}.callableloci.autosomal.germline.corrected.txt

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        bedtools: \$(bedtools --version | sed 's/^bedtools v//')
    END_VERSIONS
    """
}
