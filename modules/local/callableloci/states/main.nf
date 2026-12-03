process CALLABLE_STATES {
    // Callable-loci tables of one sample from its genome-wide gVCF (one pass over the gVCF, no BAM): bp per state over all contigs, over the
    // autosomes (with fractions), and the BED of the states. Rules and the difference with GATK 3 CallableLoci: assets/callableloci/states.awk.
    tag "$meta.sample"
    label 'process_low'

    container "${ workflow.containerEngine == 'singularity' && !task.ext.singularity_pull_docker_container ?
        'https://depot.galaxyproject.org/singularity/' + params.containers.bcftools :
        'biocontainers/' + params.containers.bcftools }"

    input:
    tuple val(meta), path(gvcf), path(tbi)
    tuple val(meta2), path(fai)
    path n_regions
    path states_awk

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

    bcftools query -f '%CHROM\\t%POS0\\t%END[\\t%DP\\t%MIN_DP]\\n' $gvcf \\
        | awk -v min_dp=$min_dp -v max_dp=$max_dp \\
              -v bed=${prefix}.callableloci.bed -v summary=${prefix}.callableloci.txt -v autosomal=${prefix}.callableloci.autosomal.txt \\
              -f $states_awk $fai $n_regions -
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
