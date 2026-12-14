// Fingerprint genotypes of ONE sample from its gVCF (params.bam_fingerprint.source = "gvcf", 2026-12-14): GenotypeGVCFs at the fingerprint
// sites only - the Picard haplotype map and the 81-SNP panel of the heatmap - with --include-non-variant-sites, so a homozygous-reference
// site gets a 0/0 genotype from its reference block (as UnifiedGenotyper's EMIT_ALL_SITES did from the BAM).
// Outputs: <sample>.fingerprint_sites.vcf.gz (all sites; Picard CrosscheckFingerprints) and <sample>.gvcf_fingerprint.vcf.gz (the 81-SNP
// panel; heatmap). Replaces UnifiedGenotyper + bgzip per sample and lets Picard read small VCFs instead of every BAM.
// A site outside the gVCF's intervals (or without coverage) comes out as a no-call.
process GVCF_FINGERPRINT_GENOTYPES {
    tag "$meta.id"
    label 'process_low'

    container "${workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container
        ? params.containers.gatk4
        : params.containers.gatk4_registry}"

    input:
    tuple val(meta), path(gvcf), path(tbi)
    path  haplotype_map
    path  panel_vcf
    path  fasta
    path  fai
    path  dict

    output:
    tuple val(meta), path("${meta.id}.fingerprint_sites.vcf.gz"), path("${meta.id}.fingerprint_sites.vcf.gz.tbi"), emit: sites
    tuple val(meta), path("${meta.id}.gvcf_fingerprint.vcf.gz"), path("${meta.id}.gvcf_fingerprint.vcf.gz.tbi"), emit: panel
    path "versions.yml", emit: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def prefix = "${meta.id}"
    def avail_mem = 3072
    if (!task.memory) {
        log.info '[GVCF fingerprint genotypes] Available memory not known - defaulting to 3GB. Specify process memory requirements to change this.'
    } else {
        avail_mem = (task.memory.mega*0.8).intValue()
    }
    """
    # site lists as BED (0-based start): the haplotype map (SAM-style header lines @..., column header #...) and the panel VCF
    awk 'BEGIN{OFS="\\t"} /^[@#]/{next} NF>=2 {print \$1, \$2-1, \$2}' ${haplotype_map} > haplotype_sites.bed
    grep -v '^#' ${panel_vcf} | awk 'BEGIN{OFS="\\t"} {print \$1, \$2-1, \$2}' > panel_sites.bed
    cat haplotype_sites.bed panel_sites.bed > fingerprint_sites.bed

    gatk --java-options "-Xmx${avail_mem}M -XX:-UsePerfData" GenotypeGVCFs \\
        --variant ${gvcf} \\
        --reference ${fasta} \\
        --intervals fingerprint_sites.bed \\
        --include-non-variant-sites \\
        --output ${prefix}.fingerprint_sites.vcf.gz \\
        --tmp-dir .

    gatk --java-options "-Xmx${avail_mem}M -XX:-UsePerfData" SelectVariants \\
        --variant ${prefix}.fingerprint_sites.vcf.gz \\
        --reference ${fasta} \\
        --intervals panel_sites.bed \\
        --output ${prefix}.gvcf_fingerprint.vcf.gz \\
        --tmp-dir .

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        gatk4: \$(echo \$(gatk --version 2>&1) | sed 's/^.*(GATK) v//; s/ .*\$//')
    END_VERSIONS
    """

    stub:
    def prefix = "${meta.id}"
    """
    echo "" | gzip > ${prefix}.fingerprint_sites.vcf.gz; touch ${prefix}.fingerprint_sites.vcf.gz.tbi
    echo "" | gzip > ${prefix}.gvcf_fingerprint.vcf.gz; touch ${prefix}.gvcf_fingerprint.vcf.gz.tbi
    touch versions.yml
    """
}
