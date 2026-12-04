process CALLABLE_STATES {
    // Callable-loci tables of one sample from its genome-wide gVCF (one pass over the gVCF, no BAM,
    // contigs processed in parallel on task.cpus): bp per state over all contigs, over the
    // autosomes (with fractions), and the BED of the states. Rules and the difference with GATK 3 CallableLoci: assets/callableloci/states.sh and states.awk.
    tag "$meta.sample"
    label 'process_low'

    container "${ workflow.containerEngine == 'singularity' && !task.ext.singularity_pull_docker_container ?
        'https://depot.galaxyproject.org/singularity/' + params.containers.bcftools :
        'biocontainers/' + params.containers.bcftools }"

    input:
    tuple val(meta), path(gvcf), path(tbi)
    tuple val(meta2), path(fai)
    path n_regions
    path states_sh
    path states_awk                  // used by states.sh and
    path tables_awk                  // staged next to it

    output:
    tuple val(meta), path("*.callableloci.txt")          , emit: summary
    tuple val(meta), path("*.callableloci.autosomal.txt"), emit: autosomal
    tuple val(meta), path("*.callableloci.bed.gz")       , emit: bed
    path "versions.yml"                                  , emit: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def prefix = task.ext.prefix ?: "${meta.sample}"
    def min_dp = params.callableloci.min_depth
    def max_dp = params.callableloci.max_depth
    """
    set -o pipefail

    bash $states_sh $gvcf $fai $n_regions $prefix $min_dp $max_dp $task.cpus
    gzip ${prefix}.callableloci.bed

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        bcftools: \$(bcftools --version | sed '1!d; s/^.*bcftools //')
    END_VERSIONS
    """

    stub:
    def prefix = task.ext.prefix ?: "${meta.sample}"
    """
    touch ${prefix}.callableloci.txt ${prefix}.callableloci.autosomal.txt ${prefix}.callableloci.bed.gz

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        bcftools: \$(bcftools --version | sed '1!d; s/^.*bcftools //')
    END_VERSIONS
    """
}
