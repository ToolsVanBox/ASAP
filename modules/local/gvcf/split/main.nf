process GVCF_SPLIT {
    // Cuts an existing genome-wide per-sample gVCF (samplesheet rows gvcf + gvcf_tbi) into one gVCF per interval shard, so that it enters
    // each shard's GenomicsDBImport exactly like HaplotypeCaller's shard gVCFs and the whole file is read by one task only (not staged into
    // every import task). `--regions-overlap record` keeps the reference blocks and deletions that start before an interval and reach into
    // it (the bcftools default for -R would also do so in some versions only); each record comes out once.
    tag "$meta.sample"
    label 'process_low'

    container "${ workflow.containerEngine == 'singularity' && !task.ext.singularity_pull_docker_container ?
        'https://depot.galaxyproject.org/singularity/' + params.containers.bcftools :
        'biocontainers/' + params.containers.bcftools }"

    input:
    tuple val(meta), path(gvcf), path(tbi)
    path(interval_lists, stageAs: 'intervals/*')   // all shard interval lists, <shard>-scattered.interval_list

    output:
    tuple val(meta), path("slices/*.g.vcf.gz"), path("slices/*.g.vcf.gz.tbi"), emit: slices
    path "versions.yml"                                                      , emit: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def prefix = task.ext.prefix ?: "${meta.sample}"
    """
    set -o pipefail

    # one sample, named as in the samplesheet (a BAM given for the same sample is matched by this name), and a real gVCF
    bcftools view -h $gvcf > header.txt
    samples=\$(bcftools query -l $gvcf)
    if [ "\$samples" != "${meta.sample}" ]; then
        echo "ERROR: ${gvcf}: sample name(s) in the gVCF: '\$samples', in the samplesheet: '${meta.sample}'. They must be the same single sample." >&2
        exit 1
    fi
    if ! grep -q '^##ALT=<ID=NON_REF' header.txt; then
        echo "ERROR: ${gvcf} is not a gVCF (no <NON_REF> allele in its header; HaplotypeCaller -ERC GVCF writes one)" >&2
        exit 1
    fi

    mkdir slices
    for list in intervals/*-scattered.interval_list; do
        shard=\${list##*/}
        shard=\${shard%-scattered.interval_list}
        awk 'BEGIN { FS = OFS = "\\t" } !/^@/ { print \$1, \$2 - 1, \$3 }' "\$list" > shard.bed
        bcftools view -R shard.bed --regions-overlap record -Oz --threads ${task.cpus} -o slices/${prefix}.\${shard}.g.vcf.gz $gvcf
        bcftools index -t slices/${prefix}.\${shard}.g.vcf.gz
    done

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        bcftools: \$(bcftools --version | sed '1!d; s/^.*bcftools //')
    END_VERSIONS
    """

    stub:
    def prefix = task.ext.prefix ?: "${meta.sample}"
    """
    mkdir slices
    for list in intervals/*-scattered.interval_list; do
        shard=\${list##*/}
        shard=\${shard%-scattered.interval_list}
        touch slices/${prefix}.\${shard}.g.vcf.gz slices/${prefix}.\${shard}.g.vcf.gz.tbi
    done

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        bcftools: \$(bcftools --version | sed '1!d; s/^.*bcftools //')
    END_VERSIONS
    """
}
