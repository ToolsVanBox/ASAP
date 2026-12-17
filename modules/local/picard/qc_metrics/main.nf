// Picard CollectMultipleMetrics and CollectWgsMetrics of ONE BAM in one task (2026-12-14; until then two tasks per sample).
// The two run side by side on the same staged BAM, so the BAM is copied to the VM once and the task takes about as long as the slower
// of the two (CollectWgsMetrics, ~1 h on a 15x cell). Commands and output names are those of the nf-core modules, so MultiQC and the
// QC report read the same files. task.ext.args_multiple / task.ext.args_wgs: extra arguments for each tool.
process PICARD_QC_METRICS {
    tag "$meta.id"
    label 'process_low'

    container "${ workflow.containerEngine == 'singularity' && !task.ext.singularity_pull_docker_container ?
        'https://depot.galaxyproject.org/singularity/' + params.containers.picard :
        'biocontainers/' + params.containers.picard }"

    input:
    tuple val(meta) , path(bam), path(bai)
    tuple val(meta2), path(fasta)
    tuple val(meta3), path(fai)

    output:
    tuple val(meta), path("*.CollectMultipleMetrics.*_metrics"), emit: multiple_metrics
    tuple val(meta), path("*.CollectMultipleMetrics.*.pdf")    , emit: pdf, optional: true
    tuple val(meta), path("*.CollectWgsMetrics.coverage_metrics"), emit: wgs_metrics
    path  "versions.yml"                                        , emit: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def args_multiple = task.ext.args_multiple ?: ''
    def args_wgs = task.ext.args_wgs ?: ''
    def prefix = task.ext.prefix ?: "${meta.id}"
    // two JVMs at once: each gets 40 % of the task memory
    def avail_mem = 1228
    if (!task.memory) {
        log.info '[Picard QC metrics] Available memory not known - defaulting to 1.2 GB per tool. Specify process memory requirements to change this.'
    } else {
        avail_mem = (task.memory.mega*0.4).intValue()
    }
    """
    picard -Xmx${avail_mem}M CollectMultipleMetrics \\
        $args_multiple \\
        --INPUT $bam \\
        --OUTPUT ${prefix}.CollectMultipleMetrics \\
        --REFERENCE_SEQUENCE ${fasta} &
    pid_multiple=\$!

    picard -Xmx${avail_mem}M CollectWgsMetrics \\
        $args_wgs \\
        --INPUT $bam \\
        --OUTPUT ${prefix}.CollectWgsMetrics.coverage_metrics \\
        --REFERENCE_SEQUENCE ${fasta} &
    pid_wgs=\$!

    # wait for each one separately: a failure of either fails the task (with its exit code, so an out-of-memory kill is recognised)
    wait \$pid_multiple
    wait \$pid_wgs

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        picard: \$(picard CollectWgsMetrics --version 2>&1 | grep -o 'Version.*' | cut -f2- -d:)
    END_VERSIONS
    """

    stub:
    def prefix = task.ext.prefix ?: "${meta.id}"
    """
    touch ${prefix}.CollectMultipleMetrics.alignment_summary_metrics
    touch ${prefix}.CollectWgsMetrics.coverage_metrics
    touch versions.yml
    """
}
