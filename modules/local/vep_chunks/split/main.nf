process VCF_SPLIT_FOR_VEP {
    // Cuts a VCF into consecutive chunks of about equal record count, as PLAIN (uncompressed) VCFs with the full header each, so that
    // VEP can run on the chunks in parallel (VEP reads plain VCF: reading a gzipped one through a pipe gave "broken pipe" errors).
    // The chunks follow the record order, so concatenating them in chunk order gives back the original order. A VCF with fewer than
    // min_records records per chunk gets fewer chunks (one for a tiny VCF), never an empty chunk. The records are counted with
    // `bcftools view -H`, not from the index (GATK's tabix indexes carry no record counts).
    // Plain POSIX shell tools only (the bcftools container is busybox based).
    tag "$meta.id"
    label 'process_low'

    container "${ workflow.containerEngine == 'singularity' && !task.ext.singularity_pull_docker_container ?
        'https://depot.galaxyproject.org/singularity/' + params.containers.bcftools :
        'biocontainers/' + params.containers.bcftools }"

    input:
    tuple val(meta), path(vcf)
    val n_chunks
    val min_records

    output:
    tuple val(meta), path("*.chunk*.vcf"), emit: chunks
    path "versions.yml"                  , emit: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def prefix = task.ext.prefix ?: "${meta.id}"
    """
    bcftools view -h $vcf > header.txt
    n=\$(bcftools view -H $vcf | wc -l | tr -d ' ')
    k=${n_chunks}
    max_k=\$(( n / ${min_records} ))
    if [ "\$max_k" -lt 1 ]; then max_k=1; fi
    if [ "\$k" -gt "\$max_k" ]; then k=\$max_k; fi
    per=\$(( (n + k - 1) / k ))
    if [ "\$per" -lt 1 ]; then per=1; fi

    bcftools view -H $vcf | split -l \$per -a 2 - body_

    i=0; total=0
    for f in body_*; do
        [ -e "\$f" ] || continue
        i=\$(( i + 1 ))
        c=\$(printf '%02d' \$i)
        cnt=\$(wc -l < \$f | tr -d ' ')
        total=\$(( total + cnt ))
        cat header.txt \$f > ${prefix}.chunk\${c}.vcf
        rm \$f
    done
    if [ "\$i" -eq 0 ]; then
        # no records at all: one chunk with the header only
        cp header.txt ${prefix}.chunk01.vcf
        i=1
    fi
    if [ "\$total" != "\$n" ]; then
        echo "ERROR: the chunks hold \$total records, the VCF holds \$n" >&2
        exit 1
    fi
    echo "split \$n records into \$i chunk(s) of about \$per"

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        bcftools: \$(bcftools --version 2>&1 | head -n1 | sed 's/^.*bcftools //; s/ .*\$//')
    END_VERSIONS
    """

    stub:
    def prefix = task.ext.prefix ?: "${meta.id}"
    """
    touch ${prefix}.chunk01.vcf
    touch versions.yml
    """
}
