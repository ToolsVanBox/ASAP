process BCFTOOLS_STRATIFICATION_SITES {
    // One BED line per VCF record, for the region overlap in the next step. Columns: CHROM, BED start (POS - 1), BED end
    // (POS - 1 + length(REF), so a record covers its whole REF span), then POS, REF and ALT as the key that the
    // annotation step matches the records on. Also lists the contig names of the VCF (header + records), for the
    // contig-name check of the region sets: a header lists contigs without records too (e.g. chrY in a female cohort).
    tag "$meta.id"
    label 'process_low'

    container "${ workflow.containerEngine == 'singularity' && !task.ext.singularity_pull_docker_container ?
        'https://depot.galaxyproject.org/singularity/' + params.containers.bcftools :
        'biocontainers/' + params.containers.bcftools }"

    input:
    tuple val(meta), path(vcf)

    output:
    tuple val(meta), path("*.sites.bed.gz"), path("*.contigs.txt"), emit: bed
    path "versions.yml"                    , emit: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def prefix = task.ext.prefix ?: "${meta.id}"
    """
    bcftools query -f '%CHROM\\t%POS\\t%REF\\t%ALT\\n' $vcf \\
        | awk 'BEGIN{FS=OFS="\\t"}{ print \$1, \$2 - 1, \$2 - 1 + length(\$3), \$2, \$3, \$4 }' \\
        | bgzip -c > ${prefix}.sites.bed.gz

    { bcftools view -h $vcf | sed -n 's/^##contig=<ID=\\([^,>]*\\).*/\\1/p'; zcat ${prefix}.sites.bed.gz | cut -f1 | uniq; } | sort -u > ${prefix}.contigs.txt

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        bcftools: \$(bcftools --version 2>&1 | head -n1 | sed 's/^.*bcftools //; s/ .*\$//')
    END_VERSIONS
    """

    stub:
    def prefix = task.ext.prefix ?: "${meta.id}"
    """
    echo | gzip > ${prefix}.sites.bed.gz
    touch ${prefix}.contigs.txt

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        bcftools: stub
    END_VERSIONS
    """
}
