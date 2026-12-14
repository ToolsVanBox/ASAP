// samtools stats, flagstat and idxstats of ONE BAM in one task (2026-12-14; until then three tasks per BAM). They run side by side on the
// same staged BAM; output names as in the nf-core modules (<prefix>.stats / .flagstat / .idxstats), so MultiQC reads the same files.
process SAMTOOLS_STATS_FLAGSTAT_IDXSTATS {
    tag "$meta.id"
    label 'process_low'

    container "${ workflow.containerEngine == 'singularity' && !task.ext.singularity_pull_docker_container ?
        'https://depot.galaxyproject.org/singularity/' + params.containers.samtools_1_17 :
        'biocontainers/' + params.containers.samtools_1_17 }"

    input:
    tuple val(meta), path(input), path(input_index)
    tuple val(meta2), path(fasta)

    output:
    tuple val(meta), path("*.stats")   , emit: stats
    tuple val(meta), path("*.flagstat"), emit: flagstat
    tuple val(meta), path("*.idxstats"), emit: idxstats
    path  "versions.yml"               , emit: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def prefix = task.ext.prefix ?: "${meta.id}"
    def reference = fasta ? "--reference ${fasta}" : ""
    """
    samtools stats --threads ${task.cpus} ${reference} ${input} > ${prefix}.stats &
    pid_stats=\$!
    samtools flagstat --threads ${task.cpus} ${input} > ${prefix}.flagstat &
    pid_flagstat=\$!
    samtools idxstats ${input} > ${prefix}.idxstats
    wait \$pid_stats
    wait \$pid_flagstat

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        samtools: \$(echo \$(samtools --version 2>&1) | sed 's/^.*samtools //; s/Using.*\$//')
    END_VERSIONS
    """

    stub:
    def prefix = task.ext.prefix ?: "${meta.id}"
    """
    touch ${prefix}.stats ${prefix}.flagstat ${prefix}.idxstats versions.yml
    """
}
