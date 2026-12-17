process BCFTOOLS_CONCAT_VEP {
    // Puts the VEP-annotated chunks (given in genome order) back together into one bgzipped VCF with a tabix index, and checks
    // that no record was lost. The chunks come from consecutive record ranges of one sorted VCF, so a plain concatenation keeps
    // the order. (No --naive: the ##VEP header line carries a time stamp that differs between the chunks.)
    tag "$meta.id"
    label 'process_low'

    container "${ workflow.containerEngine == 'singularity' && !task.ext.singularity_pull_docker_container ?
        'https://depot.galaxyproject.org/singularity/' + params.containers.bcftools :
        'biocontainers/' + params.containers.bcftools }"

    input:
    tuple val(meta), path(vcfs)

    output:
    tuple val(meta), path("*.vcf.gz"), path("*.vcf.gz.tbi"), emit: vcf_tbi
    path "versions.yml"                                    , emit: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def prefix = task.ext.prefix ?: "${meta.id}"
    def files = [ vcfs ].flatten().collect{ f -> f.name }
    """
    bcftools concat --threads ${task.cpus} -Oz -o ${prefix}.vcf.gz ${files.join(' ')}
    bcftools index -t ${prefix}.vcf.gz

    # no record may be lost or added (count the records themselves, not the index)
    n_in=0
    for f in ${files.join(' ')}; do
        c=\$(bcftools view -H \$f | wc -l | tr -d ' ')
        n_in=\$(( n_in + c ))
    done
    n_out=\$(bcftools view -H ${prefix}.vcf.gz | wc -l | tr -d ' ')
    if [ "\$n_in" != "\$n_out" ]; then
        echo "ERROR: record count changed by the concatenation: \$n_in in, \$n_out out" >&2
        exit 1
    fi
    echo "concatenated ${files.size()} chunk(s), \$n_out records"

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        bcftools: \$(bcftools --version 2>&1 | head -n1 | sed 's/^.*bcftools //; s/ .*\$//')
    END_VERSIONS
    """

    stub:
    def prefix = task.ext.prefix ?: "${meta.id}"
    """
    touch ${prefix}.vcf.gz
    touch ${prefix}.vcf.gz.tbi
    touch versions.yml
    """
}
