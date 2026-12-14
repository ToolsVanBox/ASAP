process GATK4_MARKDUPLICATES_SPARK {
    tag "$meta.id"
    label 'process_high'

    // conda "bioconda::gatk4=4.7.0.0"
    // Full broadinstitute/gatk image (not gatk4-lite): see containers.config
    container "${workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container
        ? params.containers.gatk4_full
        : params.containers.gatk4_full_registry}"
        
    input:
    tuple val(meta), path(bam)
    path  fasta
    path  fasta_fai
    path  dict

    output:
    tuple val(meta), path("${prefix}.bam"),     emit: output
    tuple val(meta), path("${prefix}.bam.bai"), emit: bam_index, optional:true   // ASAP: the index GATK writes itself (--create-output-bam-index, default true)
    tuple val(meta), path("*.metrics"),     emit: metrics, optional: true
    path "versions.yml"               ,     emit: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def args = task.ext.args ?: ''
    prefix = task.ext.prefix ?: "${meta.id}"
    def input_list = bam.collect{"--input $it"}.join(' ')

    def avail_mem = 3072
    if (!task.memory) {
        log.info '[GATK MarkDuplicatesSpark] Available memory not known - defaulting to 3GB. Specify process memory requirements to change this.'
    } else {
        avail_mem = (task.memory.mega*0.8).intValue()
    }
    """
    gatk --java-options "-Xmx${avail_mem}M -XX:-UsePerfData" MarkDuplicatesSpark \\
        $input_list \\
        --output ${prefix}.bam \\
        --reference $fasta \\
        --spark-master local[${task.cpus}] \\
        --tmp-dir . \\
        $args

    # ASAP: give the BAM index the samtools name (<bam>.bam.bai) whatever name GATK used, so it replaces the separate samtools index task
    if [ -f ${prefix}.bai ] && [ ! -f ${prefix}.bam.bai ]; then mv ${prefix}.bai ${prefix}.bam.bai; fi

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        gatk4: \$(echo \$(gatk --version 2>&1) | sed 's/^.*(GATK) v//; s/ .*\$//')
        openjdk: \$(echo \$(java -version 2>&1) | grep version | sed 's/\"//g' | cut -f3 -d ' ')
    END_VERSIONS
    """
}
