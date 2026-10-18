process BCFTOOLS_ANNOTATE_STRATIFICATION {
    // Writes INFO/STRATIFICATION (variable-length list of the region-set labels a record overlaps; absent when it overlaps none)
    // and INFO/GIAB_GC_BIN (one GC bin label) into the VCF. Records, FILTER and genotypes are not touched; the
    // record count is checked.
    // Key for INFO/STRATIFICATION: CHROM,POS,REF,ALT. ALT must be part of the key: bcftools (1.24 tested) crashes with
    // CHROM,POS,REF alone. With ALT, multi-allelic records, ALT '.' (reference-only) records and several records at one
    // position are matched exactly; the value only depends on CHROM, POS and REF, so every ALT of a position gets the same labels.
    tag "$meta.id"
    label 'process_low'

    container "${ workflow.containerEngine == 'singularity' && !task.ext.singularity_pull_docker_container ?
        'https://depot.galaxyproject.org/singularity/' + params.containers.bcftools :
        'biocontainers/' + params.containers.bcftools }"

    input:
    tuple val(meta), path(vcf), path(tbi), path(keys)
    val labels
    tuple path(gc_bins), path(gc_bins_tbi)   // [ [], [] ] = no GC bins for this genome (e.g. mm39): INFO/GIAB_GC_BIN is then not written

    output:
    tuple val(meta), path("*.vcf.gz")    , emit: vcf
    tuple val(meta), path("*.vcf.gz.tbi"), emit: tbi
    path "versions.yml"                  , emit: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def prefix = task.ext.prefix ?: "${meta.id}"
    def label_list = labels instanceof List ? labels : [ labels ]
    def has_gc = gc_bins ? true : false
    """
    echo '##INFO=<ID=STRATIFICATION,Number=.,Type=String,Description="Genomic stratification regions that the REF span of the record overlaps by at least one base. Possible values: ${label_list.join(', ')}. Absent if none.">' > header_stratification.txt
    ${ has_gc ? """echo '##INFO=<ID=GIAB_GC_BIN,Number=1,Type=String,Description="GC-content bin of the record (GIAB GRCh38_gc*_slop50 stratifications, overlaps between bins cut at the midpoint), e.g. gc30to55 = 30-55 percent GC. Absent if no bin covers it.">' > header_gc.txt""" : '' }

    # keys: one row per record with at least one label (CHROM, POS, REF, ALT, labels), in sorted order; tabix needs bgzip
    zcat $keys > stratification_keys.tsv

    if [ -s stratification_keys.tsv ]; then
        bgzip -c stratification_keys.tsv > stratification_keys.tsv.gz
        tabix -s1 -b2 -e2 stratification_keys.tsv.gz
        bcftools annotate -a stratification_keys.tsv.gz -h header_stratification.txt \\
            -c CHROM,POS,REF,ALT,INFO/STRATIFICATION --threads ${task.cpus} -Ou $vcf > step1.bcf
    else
        echo "WARNING: no record overlaps any stratification set" >&2
        bcftools annotate -h header_stratification.txt --threads ${task.cpus} -Ou $vcf > step1.bcf
    fi

    # (no --write-index: the bcftools 1.17 container's annotate does not accept it, so the index is made separately)
    ${ has_gc ? """bcftools annotate -a $gc_bins -h header_gc.txt -c CHROM,FROM,TO,GIAB_GC_BIN \\
        --threads ${task.cpus} -Oz -o ${prefix}.vcf.gz step1.bcf""" : """bcftools view --threads ${task.cpus} -Oz -o ${prefix}.vcf.gz step1.bcf""" }
    bcftools index -t ${prefix}.vcf.gz

    # count the records themselves: the input's index may carry no record counts (GATK's own tabix indexes do not), and then
    # "bcftools index -n" reports 0 ("0 in, 2095145 out" on the first HPC Discovery test)
    n_in=\$(bcftools view -H $vcf | wc -l | tr -d ' ')
    n_out=\$(bcftools view -H ${prefix}.vcf.gz | wc -l | tr -d ' ')
    if [ "\$n_in" != "\$n_out" ]; then
        echo "ERROR: record count changed by the annotation: \$n_in in, \$n_out out" >&2
        exit 1
    fi
    echo "annotated \$n_out records; \$(wc -l < stratification_keys.tsv) with at least one stratification label"

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        bcftools: \$(bcftools --version 2>&1 | head -n1 | sed 's/^.*bcftools //; s/ .*\$//')
    END_VERSIONS
    """

    stub:
    def prefix = task.ext.prefix ?: "${meta.id}"
    """
    echo | gzip > ${prefix}.vcf.gz
    touch ${prefix}.vcf.gz.tbi

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        bcftools: stub
    END_VERSIONS
    """
}
