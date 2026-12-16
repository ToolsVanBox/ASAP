process GVCF_TRIM {
    // Re-genotyping: keeps only the gVCF records that overlap a target position, so that the genome-wide gVCF (several GB) is read ONCE,
    // from start to end, by one task per sample. Without this every shard's GenomicsDBImport goes back to every whole gVCF for every target
    // interval (measured: about 11.5 MB read per sample and interval).
    // `--targets-overlap record` is essential: the default of -T looks at POS only, so a reference block (or deletion) that starts before a
    // target and reaches into it would be dropped without a message, and the cell would come out as ./. instead of 0/0.
    // -T (stream the file) and not -R (index jumps): with about 100,000 scattered targets the jumps touch most of the file anyway.
    tag "$meta.id"
    label 'process_low'

    container "${ workflow.containerEngine == 'singularity' && !task.ext.singularity_pull_docker_container ?
        'https://depot.galaxyproject.org/singularity/' + params.containers.bcftools :
        'biocontainers/' + params.containers.bcftools }"

    input:
    tuple val(meta), path(gvcf), path(tbi)
    path(interval_lists, stageAs: 'intervals/*')   // all shard interval lists, <shard>-scattered.interval_list

    output:
    tuple val(meta), path("${prefix}.trimmed.g.vcf.gz"), path("${prefix}.trimmed.g.vcf.gz.tbi"), emit: gvcf
    path "${prefix}.trim_summary.tsv"                                                          , emit: summary
    path "versions.yml"                                                                        , emit: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    prefix = task.ext.prefix ?: "${meta.id}"
    """
    set -o pipefail

    # one sample, named as in the samplesheet, and a real gVCF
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

    # all targets of the run, 0-based; single bases, so that overlapping entries cannot be counted twice
    cat intervals/*-scattered.interval_list | awk 'BEGIN { FS = OFS = "\\t" } !/^@/ { for (p = \$2; p <= \$3; p++) print \$1, p - 1, p }' \\
        | LC_ALL=C sort -u -k1,1 -k2,2n > targets.bed

    bcftools view --no-version -T targets.bed --targets-overlap record -Oz --threads ${task.cpus} -o ${prefix}.trimmed.g.vcf.gz $gvcf
    bcftools index -t ${prefix}.trimmed.g.vcf.gz

    # how many target bases have a record in this gVCF (a base without one becomes ./. in the joint VCF)
    bcftools query -f '%CHROM\\t%POS\\t%END\\n' ${prefix}.trimmed.g.vcf.gz > spans.txt
    awk -v sample="${meta.sample}" 'BEGIN { FS = OFS = "\\t" }
        NR == FNR { target[\$1, \$3] = 1; n++; next }
        { records++; from = (\$1 == chrom && \$2 <= last) ? last + 1 : \$2     # records are sorted; never count a base twice
          for (p = from; p <= \$3; p++) if ((\$1, p) in target) covered++
          if (\$1 != chrom || \$3 > last) last = \$3
          chrom = \$1 }
        END { print "sample", "target_bases", "target_bases_in_gvcf", "percent", "records_kept"
              print sample, n, covered + 0, sprintf("%.2f", 100 * covered / n), records + 0 }' targets.bed spans.txt > ${prefix}.trim_summary.tsv
    if [ "\$(awk 'NR == 2 { print \$3 }' ${prefix}.trim_summary.tsv)" -eq 0 ]; then
        echo "ERROR: ${gvcf} has no record at any target position: different contig names (chr1 / 1) or reference genome?" >&2
        exit 1
    fi

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        bcftools: \$(bcftools --version | sed '1!d; s/^.*bcftools //')
    END_VERSIONS
    """

    stub:
    prefix = task.ext.prefix ?: "${meta.id}"
    """
    touch ${prefix}.trimmed.g.vcf.gz ${prefix}.trimmed.g.vcf.gz.tbi
    printf 'sample\\ttarget_bases\\ttarget_bases_in_gvcf\\tpercent\\trecords_kept\\n${meta.sample}\\t1\\t1\\t100.00\\t1\\n' > ${prefix}.trim_summary.tsv

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        bcftools: \$(bcftools --version | sed '1!d; s/^.*bcftools //')
    END_VERSIONS
    """
}
