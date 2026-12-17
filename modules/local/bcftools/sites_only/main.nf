process BCFTOOLS_SITES_ONLY {
    // Drops the genotype columns of the joint VCF (bcftools view -G): VariantRecalibrator reads only the INFO annotations (QD, MQ, ...), not the
    // genotypes of the samples, so it can read this much smaller VCF (the same records, the same INFO) instead of the full one. ApplyVQSR still
    // runs on the full VCF and finds each record by position. Broad's joint-genotyping workflow does the same (MakeSitesOnlyVcf before VQSR).
    // The output name carries ".sites" and is not published.
    tag "$meta.id"
    label 'process_low'

    container "${ workflow.containerEngine == 'singularity' && !task.ext.singularity_pull_docker_container ?
        'https://depot.galaxyproject.org/singularity/' + params.containers.bcftools :
        'biocontainers/' + params.containers.bcftools }"

    input:
    tuple val(meta), path(vcf), path(tbi)

    output:
    tuple val(meta), path("*.sites.vcf.gz")    , emit: vcf
    tuple val(meta), path("*.sites.vcf.gz.tbi"), emit: tbi
    path "versions.yml"                        , emit: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def prefix = task.ext.prefix ?: "${meta.id}"
    """
    set -o pipefail
    bcftools view -G -Oz --threads ${task.cpus} -o ${prefix}.sites.vcf.gz $vcf
    bcftools index -t ${prefix}.sites.vcf.gz

    # the same records, only without genotypes: the record count must not change
    n_in=\$(bcftools view -H $vcf | wc -l)
    n_out=\$(bcftools view -H ${prefix}.sites.vcf.gz | wc -l)
    if [ "\$n_in" -ne "\$n_out" ]; then
        echo "ERROR: ${prefix}: \$n_in records in, \$n_out records out" >&2
        exit 1
    fi

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        bcftools: \$(bcftools --version | sed '1!d; s/^.*bcftools //')
    END_VERSIONS
    """

    stub:
    def prefix = task.ext.prefix ?: "${meta.id}"
    """
    touch ${prefix}.sites.vcf.gz
    touch ${prefix}.sites.vcf.gz.tbi

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        bcftools: \$(bcftools --version | sed '1!d; s/^.*bcftools //')
    END_VERSIONS
    """
}
