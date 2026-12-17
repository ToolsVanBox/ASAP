//
// VCF GNOMAD ANNOTATION
// Marks alleles that are in the gnomAD v4.1.1 resource of common alleles (faf95_grpmax >= 0.001) with INFO/GNOMAD_COMMON
// (Number=A). Annotation only. Resource: params.genomes.<genome>.gnomad_common, the marker-only file made by
// prepare_gnomad_common_resource.sh.

include { BCFTOOLS_ANNOTATE_GNOMAD } from '../../../modules/local/gnomad/annotate/main'

workflow VCF_GNOMAD_ANNOTATION {
  take:
    ch_vcf_tbi  // channel: [ meta, path(vcf), path(tbi) ]

  main:
    ch_versions = Channel.empty()

    def gnomad = params.genomes[params.genome].gnomad_common
    if ( !gnomad ) {
      error "vcf_gnomad_annotation is on, but genomes.${params.genome}.gnomad_common is not set (see configs/genomic_resources.config and prepare_gnomad_common_resource.sh)"
    }
    // fail at start-up, with the file name, if the resource is missing
    def gnomad_file = file( gnomad, checkIfExists: true )
    def gnomad_tbi = file( "${gnomad}.tbi", checkIfExists: true )

    BCFTOOLS_ANNOTATE_GNOMAD( ch_vcf_tbi, Channel.value( [ gnomad_file, gnomad_tbi ] ) )
    ch_versions = ch_versions.mix( BCFTOOLS_ANNOTATE_GNOMAD.out.versions.first() )

  emit:
    vcf = BCFTOOLS_ANNOTATE_GNOMAD.out.vcf   // channel: [ meta, vcf ]
    tbi = BCFTOOLS_ANNOTATE_GNOMAD.out.tbi   // channel: [ meta, tbi ]
    versions = ch_versions                   // channel: [ versions.yml ]
}
