//
// CALLABLE LOCI FROM PER-SAMPLE gVCFs
// Per sample: bp per callable state (all contigs and autosomes) and the state BED, from the genome-wide gVCF. Published to <out_dir>/callableloci.

include { CALLABLE_N_REGIONS } from '../../../modules/local/callableloci/n_regions/main'
include { CALLABLE_STATES } from '../../../modules/local/callableloci/states/main'

workflow GVCF_CALLABLE_LOCI {
  take:
    ch_gvcf_tbi // channel: [ meta, path(gvcf), path(tbi) ]  genome-wide per-sample gVCFs
    ch_fasta // channel: [ val(meta), path(fasta) ]
    ch_fai // channel: [ val(meta), path(fai) ]

  main:
    ch_versions = Channel.empty()

    CALLABLE_N_REGIONS( ch_fasta, file("${projectDir}/assets/callableloci/n_regions.awk", checkIfExists: true) )
    ch_versions = ch_versions.mix( CALLABLE_N_REGIONS.out.versions )

    CALLABLE_STATES( ch_gvcf_tbi, ch_fai, CALLABLE_N_REGIONS.out.bed, file("${projectDir}/assets/callableloci/states.awk", checkIfExists: true) )
    ch_versions = ch_versions.mix( CALLABLE_STATES.out.versions.first() )

  emit:
    summary = CALLABLE_STATES.out.summary // channel: [ meta, txt ]
    autosomal = CALLABLE_STATES.out.autosomal // channel: [ meta, txt ]
    bed = CALLABLE_STATES.out.bed // channel: [ meta, bed.gz ]
    versions = ch_versions // channel: [ versions.yml ]
}
