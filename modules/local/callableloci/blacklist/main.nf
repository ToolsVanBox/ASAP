process CALLABLE_BLACKLIST {
    // The mutation blacklist(s) as one sorted BED of autosomal positions, once per run. Rules: assets/callableloci/prepare_blacklist.sh.
    tag "blacklist"
    label 'process_low'

    container "${ workflow.containerEngine == 'singularity' && !task.ext.singularity_pull_docker_container ?
        'https://depot.galaxyproject.org/singularity/' + params.containers.bedtools :
        'biocontainers/' + params.containers.bedtools }"

    input:
    path blacklists, stageAs: 'blacklists/*'
    tuple val(meta), path(fai)
    path script_file

    output:
    path "blacklist.autosomal.bed", emit: bed
    path "versions.yml"           , emit: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def files = [ blacklists ].flatten().join(' ')
    """
    bash $script_file $fai $files > blacklist.autosomal.bed

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        bedtools: \$(bedtools --version | sed 's/^bedtools v//')
    END_VERSIONS
    """

    stub:
    """
    touch blacklist.autosomal.bed

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        bedtools: \$(bedtools --version | sed 's/^bedtools v//')
    END_VERSIONS
    """
}
