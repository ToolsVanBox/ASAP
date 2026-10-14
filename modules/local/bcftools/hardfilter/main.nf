process BCFTOOLS_HARDFILTER {
    // Hard filters of the joint VCF with bcftools + awk instead of GATK VariantFiltration (a single-threaded step that took about 30 min on
    // the GCP runs; this takes a few minutes). Same labels as GATK, checked on a whole-genome Discovery VCF of the 0.5x test (2,095,145 records):
    // 0 records with a different FILTER set, 0 with a different FORMAT/FT (audit/tools/vf_equiv). Labels only: no record is removed.
    //  - site filters: one `bcftools filter -m+ -s NAME -e EXPR` per filter (a call takes one expression), piped as uncompressed BCF.
    //    -m+ adds to the existing FILTER (the VQSR labels stay; PASS is replaced). A missing annotation does not fail a filter (as in GATK).
    //  - SnpCluster: bcftools has no such filter; assets/vcf_hardfilter/snpcluster_positions.awk applies GATK's rule (see that file).
    //  - genotype labels (FORMAT/FT): assets/vcf_hardfilter/apply_labels.awk. ft_mode "gatk" = exactly what GATK writes (PASS on no-calls);
    //    "humanreadable" = GT_NoCall on no-calls, PASS only on real calls, FT on every record.
    tag "$meta.id"
    label 'process_low'

    container "${ workflow.containerEngine == 'singularity' && !task.ext.singularity_pull_docker_container ?
        'https://depot.galaxyproject.org/singularity/' + params.containers.bcftools :
        'biocontainers/' + params.containers.bcftools }"

    input:
    tuple val(meta), path(vcf), path(tbi)
    path snpcluster_awk
    path labels_awk

    output:
    tuple val(meta), path("*.vcf.gz")    , emit: vcf
    tuple val(meta), path("*.vcf.gz.tbi"), emit: tbi
    path "versions.yml"                  , emit: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def cfg      = params.vcf_germline_short_variant_filtration
    def prefix   = task.ext.prefix ?: "${meta.id}"
    // name, expression: the same nine site filters as the GATK4_VARIANTFILTRATION arguments in modules.config
    // (removed in v1.1.0: HaplotypeScore and MQ0 - GATK4 does not emit those annotations)
    def site = [
        [ 'LowQualityDepth',   'INFO/QD<2.0' ],
        [ 'LowMappingQuality', 'INFO/MQ<40.0' ],
        [ 'StrandBias',        'INFO/FS>60.0' ],
        [ 'MQRankSumLow',      'INFO/MQRankSum<-12.5' ],
        [ 'ReadPosRankSumLow', 'INFO/ReadPosRankSum<-8.0' ],
        [ 'LowCoverage',       'INFO/DP<5' ],
        [ 'VeryLowQual',       'QUAL<30' ],
        [ 'LowQual',           'QUAL>=30 && QUAL<50' ],
        [ 'HighSOR',           'INFO/SOR>4.0' ]
    ]
    def site_cmds = cfg.site_filters ? site.collect{ f -> "| bcftools filter -m+ -s ${f[0]} -e '${f[1]}' -Ou" }.join(' \\\n        ') : ''
    def cluster   = cfg.site_filters ? "bcftools query -f '%CHROM\\t%POS\\t%REF\\t%ALT\\n' $vcf | awk -v N=3 -v W=10 -f $snpcluster_awk > snpcluster.tsv" : ": > snpcluster.tsv"
    def geno      = cfg.genotype_filters ? 1 : 0
    """
    set -o pipefail

    # SnpCluster candidates (GATK's rule; already filtered sites count)
    $cluster

    bcftools view -Ou $vcf \\
        $site_cmds \\
        | bcftools view -Ov \\
        | awk -v flags=snpcluster.tsv -v dp=${cfg.genotype_min_dp} -v gq=${cfg.genotype_min_gq} -v geno=$geno -v ft_mode=${cfg.genotype_flag_mode} -f $labels_awk \\
        | bcftools view -Oz --threads ${task.cpus} -o ${prefix}.vcf.gz
    bcftools index -t ${prefix}.vcf.gz

    # labels only: the record count must not change
    n_in=\$(bcftools view -H $vcf | wc -l)
    n_out=\$(bcftools view -H ${prefix}.vcf.gz | wc -l)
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
    touch ${prefix}.vcf.gz
    touch ${prefix}.vcf.gz.tbi

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        bcftools: \$(bcftools --version | sed '1!d; s/^.*bcftools //')
    END_VERSIONS
    """
}
