//
// VCF STRATIFICATION ANNOTATION
// Labels every record of the run VCF with the genomic stratification regions (GATK-excluded, ENCODE blacklist,
// GIAB / GEM sets, ...) it overlaps (INFO/STRATIFICATION) and its GC bin (INFO/GIAB_GC_BIN). Annotation only: no record is
// removed or changed otherwise. Resource files: see prepare_stratification_resources.sh and
// params.genomes.<genome>.stratification_sets / stratification_gc_bins (configs/genomic_resources.config).

include { BCFTOOLS_STRATIFICATION_SITES } from '../../../modules/local/stratification/sites/main'
include { BEDTOOLS_INTERSECT_STRATIFICATION } from '../../../modules/local/stratification/bedtools_intersect/main'
include { BCFTOOLS_ANNOTATE_STRATIFICATION } from '../../../modules/local/stratification/annotate/main'

workflow VCF_STRATIFICATION_ANNOTATION {
  take:
    ch_vcf_tbi  // channel: [ meta, path(vcf), path(tbi) ]

  main:
    ch_versions = Channel.empty()

    def sets = params.genomes[params.genome].stratification_sets
    def gc_bins = params.genomes[params.genome].stratification_gc_bins
    // stratification_gc_bins is optional (human has GIAB's GC bins, mm39 has none): without it INFO/GIAB_GC_BIN is not written
    if ( !sets ) {
      error "vcf_stratification_annotation is on, but genomes.${params.genome}.stratification_sets is not set (see configs/genomic_resources.config and prepare_stratification_resources.sh)"
    }
    def labels = sets.collect{ pair -> pair[0] }
    if ( labels.unique().size() != labels.size() ) {
      error "genomes.${params.genome}.stratification_sets: duplicate labels in ${labels}"
    }
    // fail at start-up, with the file name, if a resource is missing
    def set_files = sets.collect{ pair -> file( pair[1], checkIfExists: true ) }
    def gc_bins_file = gc_bins ? file( gc_bins, checkIfExists: true ) : []
    def gc_bins_tbi = gc_bins ? file( "${gc_bins}.tbi", checkIfExists: true ) : []

    ch_sets = Channel.value( [ labels, set_files ] )
    ch_gc_bins = Channel.value( [ gc_bins_file, gc_bins_tbi ] )

    BCFTOOLS_STRATIFICATION_SITES( ch_vcf_tbi.map{ meta, vcf, tbi -> [ meta, vcf ] } )
    ch_versions = ch_versions.mix( BCFTOOLS_STRATIFICATION_SITES.out.versions.first() )

    BEDTOOLS_INTERSECT_STRATIFICATION( BCFTOOLS_STRATIFICATION_SITES.out.bed, ch_sets )
    ch_versions = ch_versions.mix( BEDTOOLS_INTERSECT_STRATIFICATION.out.versions.first() )

    ch_annotate = ch_vcf_tbi.join( BEDTOOLS_INTERSECT_STRATIFICATION.out.keys )

    BCFTOOLS_ANNOTATE_STRATIFICATION( ch_annotate, labels, ch_gc_bins )
    ch_versions = ch_versions.mix( BCFTOOLS_ANNOTATE_STRATIFICATION.out.versions.first() )

  emit:
    vcf = BCFTOOLS_ANNOTATE_STRATIFICATION.out.vcf   // channel: [ meta, vcf ]
    tbi = BCFTOOLS_ANNOTATE_STRATIFICATION.out.tbi   // channel: [ meta, tbi ]
    versions = ch_versions                           // channel: [ versions.yml ]
}
