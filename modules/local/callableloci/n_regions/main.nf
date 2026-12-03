process CALLABLE_N_REGIONS {
    // Runs of N in the reference (once per run), for the REF_N state of the callable-loci tables.
    tag "$meta.id"
    label 'process_low'

    container "${ workflow.containerEngine == 'singularity' && !task.ext.singularity_pull_docker_container ?
        'https://depot.galaxyproject.org/singularity/' + params.containers.bcftools :
        'biocontainers/' + params.containers.bcftools }"

    input:
    tuple val(meta), path(fasta)
    path n_regions_awk

    output:
    path "n_regions.bed", emit: bed
    path "versions.yml" , emit: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    """
    awk -f $n_regions_awk $fasta > n_regions.bed

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        bcftools: \$(bcftools --version | sed '1!d; s/^.*bcftools //')
    END_VERSIONS
    """

    stub:
    """
    touch n_regions.bed

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        bcftools: \$(bcftools --version | sed '1!d; s/^.*bcftools //')
    END_VERSIONS
    """
}
