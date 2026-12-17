//
// CALLABLE LOCI FROM PER-SAMPLE gVCFs
// Per sample: bp per callable state (all contigs and autosomes) from the genome-wide gVCF; per cell also the autosomal table corrected for the
// germline control (the one sample with sample_type normal) and the mutation blacklist
// (genomes.<genome>.callable_blacklist). Published to <out_dir>/callableloci.

include { CALLABLE_N_REGIONS } from '../../../modules/local/callableloci/n_regions/main'
include { CALLABLE_STATES } from '../../../modules/local/callableloci/states/main'
include { CALLABLE_BLACKLIST } from '../../../modules/local/callableloci/blacklist/main'
include { CALLABLE_GERMLINE_CORRECTED } from '../../../modules/local/callableloci/germline_corrected/main'

workflow GVCF_CALLABLE_LOCI {
  take:
    ch_gvcf_tbi // channel: [ meta, path(gvcf), path(tbi) ]  genome-wide per-sample gVCFs
    ch_fasta // channel: [ val(meta), path(fasta) ]
    ch_fai // channel: [ val(meta), path(fai) ]
    ch_normals // value channel: list of the sample names with sample_type normal

  main:
    ch_versions = Channel.empty()

    CALLABLE_N_REGIONS( ch_fasta, file("${projectDir}/assets/callableloci/n_regions.awk", checkIfExists: true) )
    ch_versions = ch_versions.mix( CALLABLE_N_REGIONS.out.versions )

    CALLABLE_STATES( ch_gvcf_tbi, ch_fai, CALLABLE_N_REGIONS.out.bed, file("${projectDir}/assets/callableloci/states.sh", checkIfExists: true),
        file("${projectDir}/assets/callableloci/states.awk", checkIfExists: true), file("${projectDir}/assets/callableloci/tables.awk", checkIfExists: true) )
    ch_versions = ch_versions.mix( CALLABLE_STATES.out.versions.first() )

    // with exactly one germline control: every other sample's table restricted to what is also callable in the control
    ch_control = ch_normals.filter{ it.size() == 1 }.map{ it[0] }
    ch_by_role = CALLABLE_STATES.out.bed
        .combine( ch_control )
        .branch{ meta, bed, control ->
            control: meta.sample == control
                return bed
            cell: true
                return [ meta, bed ]
        }
    // the mutation blacklist(s), prepared once; [] = none for this genome
    def blacklists = ( params.genomes[params.genome].callable_blacklist ?: [] ).collect{ f -> file( f, checkIfExists: true ) }
    ch_blacklist_bed = Channel.value( [] )
    if ( blacklists ) {
        CALLABLE_BLACKLIST( blacklists, ch_fai, file("${projectDir}/assets/callableloci/prepare_blacklist.sh", checkIfExists: true) )
        ch_versions = ch_versions.mix( CALLABLE_BLACKLIST.out.versions )
        ch_blacklist_bed = CALLABLE_BLACKLIST.out.bed
    } else {
        log.warn "Callable loci: no callable_blacklist for genome ${params.genome}; nothing is subtracted as blacklisted in the germline-corrected tables"
    }

    CALLABLE_GERMLINE_CORRECTED( ch_by_role.cell.combine( ch_by_role.control ), ch_blacklist_bed,
        file("${projectDir}/assets/callableloci/germline_corrected.sh", checkIfExists: true) )
    ch_versions = ch_versions.mix( CALLABLE_GERMLINE_CORRECTED.out.versions.first() )

  emit:
    summary = CALLABLE_STATES.out.summary // channel: [ meta, txt ]
    autosomal = CALLABLE_STATES.out.autosomal // channel: [ meta, txt ]
    bed = CALLABLE_STATES.out.bed // channel: [ meta, bed.gz ]
    corrected = CALLABLE_GERMLINE_CORRECTED.out.corrected // channel: [ meta, txt ]  cells only
    versions = ch_versions // channel: [ versions.yml ]
}
