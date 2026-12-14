process PICARD_CROSSCHECKFINGERPRINTS {
    tag "$meta.id"
    label 'process_medium'

    // conda "bioconda::picard=3.0.0"
    container "${ workflow.containerEngine == 'singularity' && !task.ext.singularity_pull_docker_container ?
        'https://depot.galaxyproject.org/singularity/' + params.containers.picard :
        'biocontainers/' + params.containers.picard }"

    input:
    tuple val(meta), path(input1)
    path input2
    path haplotype_map

    output:
    tuple val(meta), path("*.crosscheck_metrics.txt"), emit: crosscheck_metrics
    tuple val(meta), path("*.crosscheck_metrics_matrix.txt"), emit: crosscheck_metrics_matrix
    path "versions.yml"                              , emit: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def args = task.ext.args ?: ''
    def prefix = task.ext.prefix ?: "${meta.id}"

    // ASAP: indexes staged next to VCF inputs (gVCF fingerprint route) are not inputs themselves
    def input1_string = [ input1 ].flatten().findAll{ f -> !( f.name.endsWith('.tbi') || f.name.endsWith('.bai') ) }.join(" --INPUT ")
    def input2_string = input2 ? "--SECOND_INPUT " + input2.join(" --SECOND_INPUT ") : ""

    def avail_mem = 3072
    if (!task.memory) {
        log.info '[Picard CrosscheckFingerprints] Available memory not known - defaulting to 3GB. Specify process memory requirements to change this.'
    } else {
        avail_mem = (task.memory.mega*0.8).intValue()
    }
    """
    picard \\
        -Xmx${avail_mem}M \\
        CrosscheckFingerprints \\
        $args \\
        --NUM_THREADS ${task.cpus} \\
        --INPUT $input1_string \\
        $input2_string \\
        --HAPLOTYPE_MAP ${haplotype_map} \\
        --MATRIX_OUTPUT ${prefix}.crosscheck_metrics_matrix.txt \\
        --OUTPUT ${prefix}.crosscheck_metrics.txt

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        picard: \$( picard CrosscheckFingerprints --version 2>&1 | grep -o 'Version:.*' | cut -f2- -d: )
    END_VERSIONS
    """
}
