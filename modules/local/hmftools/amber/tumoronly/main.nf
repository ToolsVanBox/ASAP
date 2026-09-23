process HMFTOOLS_AMBER_TUMORONLY {
    tag "$meta.id"
    label 'process_medium'

    container "${ workflow.containerEngine == 'singularity' && !task.ext.singularity_pull_docker_container ?
        'https://depot.galaxyproject.org/singularity/' + params.containers.hmftools_amber :
        'biocontainers/' + params.containers.hmftools_amber }"

    input:
    tuple val(meta), path(bam), path(bai)
    path(fasta)
    path(bafsnps)
    
    output:
    tuple val(meta), path("*amber.baf.pcf") , emit: amber_baf_pcf
    tuple val(meta), path("*amber.baf.tsv.gz") , emit: amber_baf_tsv_gz
    tuple val(meta), path("*amber.qc") , emit: amber_qc
    path "versions.yml"                         , emit: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def prefix = task.ext.prefix ?: "${meta.id}"    
    def args = task.ext.args ?: ''
    def tumor = meta.id
    def bafsnps_val = bafsnps ? "-loci ${bafsnps}" : ""
    def VERSION = '3.9' // WARN: Version information not provided by tool on CLI. Please update this string when bumping container versions.
    
    """    
    AMBER \\
        ${args} \\
        -Xmx${task.memory.toGiga() - 1}g \\
		-threads ${task.cpus} \\
		-tumor ${tumor} \\
        -tumor_bam ${bam} \\
        ${bafsnps_val} \\
		-ref_genome ${fasta} \\
		-output_dir ./
    
    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        amber: ${VERSION}
    END_VERSIONS
    """

    stub:
    def prefix = task.ext.prefix ?: "${meta.id}"    
    def args = task.ext.args ?: ''
    def VERSION = '3.9' // WARN: Version information not provided by tool on CLI. Please update this string when bumping container versions.

    """
    touch ${prefix}.amber.baf.pcf
    touch ${prefix}.amber.baf.tsv.gz
    touch ${prefix}.amber.qc

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        amber: ${VERSION}
    END_VERSIONS
    """
}
