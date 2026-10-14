//
// VCF VARIANT FILTRATION WITH BCFTOOLS + AWK (same labels as the GATK4 route, a few minutes instead of about 30; see
// modules/local/bcftools/hardfilter/main.nf and audit/tools/vf_equiv for the check against GATK)

include { BCFTOOLS_HARDFILTER } from '../../../modules/local/bcftools/hardfilter/main'

workflow VCF_GERMLINE_SHORT_VARIANT_FILTRATION_BCFTOOLS {
  take:
    ch_vcf_tbi  // channel: [ meta, path(vcf), path(tbi) ]

  main:
    ch_versions = Channel.empty()

    // the awk scripts travel as input files, so a changed script changes the task hash (-resume stays correct)
    def snpcluster_awk = file( "${moduleDir}/../../../assets/vcf_hardfilter/snpcluster_positions.awk", checkIfExists: true )
    def labels_awk = file( "${moduleDir}/../../../assets/vcf_hardfilter/apply_labels.awk", checkIfExists: true )

    BCFTOOLS_HARDFILTER( ch_vcf_tbi, snpcluster_awk, labels_awk )
    ch_versions = ch_versions.mix( BCFTOOLS_HARDFILTER.out.versions )

  emit:
    vcf = BCFTOOLS_HARDFILTER.out.vcf // channel: [ meta, vcf ]
    tbi = BCFTOOLS_HARDFILTER.out.tbi // channel: [ meta, tbi ]
    versions = ch_versions // channel: [ versions.yml ]
}
