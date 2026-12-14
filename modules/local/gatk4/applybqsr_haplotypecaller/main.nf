// ApplyBQSR and HaplotypeCaller for ONE interval shard, in one task (2026-12-14; until then two tasks per shard).
// The commands, the shard and the gVCF are the same as with the two separate tasks; what goes is one VM / job start per shard
// (500 per 10-sample batch on Google Batch, ~1.9 min of waiting each) and the recalibrated shard BAM leaving the task.
// The recalibrated shard BAM is deleted after calling unless task.ext.keep_bqsr_bam is set (params.publish_bqsr_bam: it is then
// passed on for the merged debug BAM).
// Arguments: task.ext.args_applybqsr for ApplyBQSR, task.ext.args for HaplotypeCaller.
// Note: an out-of-memory retry of HaplotypeCaller also repeats ApplyBQSR (~3 min).
process GATK4_APPLYBQSR_HAPLOTYPECALLER {
    tag "$meta.id"
    label 'process_medium'

    container "${workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container
        ? params.containers.gatk4
        : params.containers.gatk4_registry}"

    input:
    tuple val(meta), path(input), path(input_index), path(bqsr_table), path(intervals)
    path  fasta
    path  fai
    path  dict

    output:
    tuple val(meta), path("${meta.id}.vcf.gz")    , emit: vcf
    tuple val(meta), path("${meta.id}.vcf.gz.tbi"), emit: tbi
    tuple val(meta), path("${meta.id}.bqsr.bam"), path("${meta.id}.bqsr.bai"), emit: bqsr_bam, optional: true
    path "versions.yml"                           , emit: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def args = task.ext.args ?: ''
    def args_applybqsr = task.ext.args_applybqsr ?: ''
    def prefix = "${meta.id}"
    def keep_bam = task.ext.keep_bqsr_bam ? true : false
    def interval_command = intervals ? "--intervals $intervals" : ""

    def avail_mem = 3072
    if (!task.memory) {
        log.info '[GATK ApplyBQSR + HaplotypeCaller] Available memory not known - defaulting to 3GB. Specify process memory requirements to change this.'
    } else {
        avail_mem = (task.memory.mega*0.8).intValue()
    }
    """
    gatk --java-options "-Xmx${avail_mem}M -XX:-UsePerfData" ApplyBQSR \\
        --input $input \\
        --output ${prefix}.bqsr.bam \\
        --reference $fasta \\
        --bqsr-recal-file $bqsr_table \\
        $interval_command \\
        --tmp-dir . \\
        $args_applybqsr

    gatk --java-options "-Xmx${avail_mem}M -XX:-UsePerfData" HaplotypeCaller \\
        --input ${prefix}.bqsr.bam \\
        --output ${prefix}.vcf.gz \\
        --reference $fasta \\
        $interval_command \\
        --tmp-dir . \\
        $args

    ${keep_bam ? '' : "rm -f ${prefix}.bqsr.bam ${prefix}.bqsr.bai"}

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        gatk4: \$(echo \$(gatk --version 2>&1) | sed 's/^.*(GATK) v//; s/ .*\$//')
    END_VERSIONS
    """

    stub:
    def prefix = "${meta.id}"
    """
    echo "" | gzip > ${prefix}.vcf.gz
    touch ${prefix}.vcf.gz.tbi

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        gatk4: \$(echo \$(gatk --version 2>&1) | sed 's/^.*(GATK) v//; s/ .*\$//')
    END_VERSIONS
    """
}
