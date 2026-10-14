//
// VCF VARIANT FILTRATION

// Include local subworkflows
include { VCF_GERMLINE_SHORT_VARIANT_FILTRATION_GATK4 } from '../../../subworkflows/local/vcf_germline_short_variant_filtration_gatk4/main'
include { VCF_GERMLINE_SHORT_VARIANT_FILTRATION_BCFTOOLS } from '../../../subworkflows/local/vcf_germline_short_variant_filtration_bcftools/main'

// Include nf-core modules

workflow VCF_GERMLINE_SHORT_VARIANT_FILTRATION {
  take:
    ch_vcf_tbi  // channel: [ meta, path(vcf), path(tbi) ]
    ch_fasta // channel: [ val(meta), path(fasta) ]
    ch_fai // channel: [ val(meta), path(fai) ]
    ch_dict // channel: [ val(meta), path(dict) ]

  main:
    ch_versions = Channel.empty()
    ch_vcfs = Channel.empty()
    ch_tbi = Channel.empty()

    def tool = params.vcf_germline_short_variant_filtration.tool.toLowerCase()
    def flag_mode = params.vcf_germline_short_variant_filtration.genotype_flag_mode
    if ( !( flag_mode in ['gatk', 'humanreadable'] ) ) {
      error "vcf_germline_short_variant_filtration.genotype_flag_mode must be 'gatk' or 'humanreadable', not '${flag_mode}'"
    }
    if ( flag_mode == 'humanreadable' && tool != 'bcftools' ) {
      error "vcf_germline_short_variant_filtration.genotype_flag_mode = 'humanreadable' (GT_NoCall, no PASS on no-calls) needs tool = 'bcftools'; GATK4 cannot write it. With tool = 'GATK4' also set genotype_flag_mode = 'gatk'"
    }

    if ( tool == "gatk4" ) {

      VCF_GERMLINE_SHORT_VARIANT_FILTRATION_GATK4( ch_vcf_tbi, ch_fasta, ch_fai, ch_dict )
      ch_versions = ch_versions.mix( VCF_GERMLINE_SHORT_VARIANT_FILTRATION_GATK4.out.versions )

      ch_vcfs = ch_vcfs.mix( VCF_GERMLINE_SHORT_VARIANT_FILTRATION_GATK4.out.vcf )
      ch_tbi = ch_tbi.mix( VCF_GERMLINE_SHORT_VARIANT_FILTRATION_GATK4.out.tbi )
    }

    else if ( tool == "bcftools" ) {

      VCF_GERMLINE_SHORT_VARIANT_FILTRATION_BCFTOOLS( ch_vcf_tbi )
      ch_versions = ch_versions.mix( VCF_GERMLINE_SHORT_VARIANT_FILTRATION_BCFTOOLS.out.versions )

      ch_vcfs = ch_vcfs.mix( VCF_GERMLINE_SHORT_VARIANT_FILTRATION_BCFTOOLS.out.vcf )
      ch_tbi = ch_tbi.mix( VCF_GERMLINE_SHORT_VARIANT_FILTRATION_BCFTOOLS.out.tbi )
    }

    else {
      println ("WARNING: Skip ${tool}, because it's not known as a vcf variant filtration tool, this tool is not build in (yet).")
    }

  emit:
    vcf = ch_vcfs // channel: [ meta, vcf ]
    tbi = ch_tbi // channel: [ meta, tbi ]
    versions = ch_versions // channel: [ versions.yml ]
}
