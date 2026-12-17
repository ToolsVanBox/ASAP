//
// Run SAMtools stats, flagstat and idxstats
//

// Include nf-core modules

// ASAP (2026-12-14): stats, flagstat and idxstats in ONE task per BAM (SAMTOOLS_STATS_FLAGSTAT_IDXSTATS); same files, same emits.
include { SAMTOOLS_STATS_FLAGSTAT_IDXSTATS } from '../../../modules/local/samtools/stats_flagstat_idxstats/main'

workflow BAM_STATS_SAMTOOLS {
    take:
    ch_bam_bai // channel: [ val(meta), path(bam), path(bai) ]
    ch_fasta   // channel: [ val(meta), path(fasta) ]

    main:
    
    ch_versions = Channel.empty()
    SAMTOOLS_STATS_FLAGSTAT_IDXSTATS ( ch_bam_bai, ch_fasta )
    ch_versions = ch_versions.mix(SAMTOOLS_STATS_FLAGSTAT_IDXSTATS.out.versions)

    emit:
    stats    = SAMTOOLS_STATS_FLAGSTAT_IDXSTATS.out.stats       // channel: [ val(meta), path(stats) ]
    flagstat = SAMTOOLS_STATS_FLAGSTAT_IDXSTATS.out.flagstat // channel: [ val(meta), path(flagstat) ]
    idxstats = SAMTOOLS_STATS_FLAGSTAT_IDXSTATS.out.idxstats // channel: [ val(meta), path(idxstats) ]

    versions = ch_versions                    // channel: [ path(versions.yml) ]
}
