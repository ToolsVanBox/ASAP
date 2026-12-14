//
// BAM MARKDUPLICATES GATK4 Spark

// Include nf-core modules
include { GATK4_MARKDUPLICATES_SPARK } from '../../../modules/nf-core/gatk4/markduplicatesspark/main'        

// Include nf-core subworkflows
include { BAM_STATS_SAMTOOLS } from '../../../subworkflows/nf-core/bam_stats_samtools/main'

workflow BAM_MARKDUPLICATES_GATK4SPARK {
  take:
    ch_bams   // channel: [ val(meta), path(bam) ]
    ch_fasta // channel: [ val(meta), path(fasta) ]
    ch_fai // channel: [ val(meta), path(fai) ]
    ch_dict // channel: [ val(meta), path(dict) ]

  main:
    ch_versions = Channel.empty()
    
    fasta = ch_fasta.map{ meta, fasta -> [ fasta ] } 
    fai = ch_fai.map{ meta, fai -> [ fai ] } 
    dict = ch_dict.map{ meta, dict -> [ dict ] } 

    GATK4_MARKDUPLICATES_SPARK( ch_bams, fasta, fai, dict )
    ch_versions = ch_versions.mix(GATK4_MARKDUPLICATES_SPARK.out.versions)

    // The BAM index is written by MarkDuplicatesSpark itself (2026-12-14; until then a separate samtools index task per sample, ~6 min).
    // join without remainder: a BAM without an index stops here instead of failing later in BQSR.
    ch_bam_bai = GATK4_MARKDUPLICATES_SPARK.out.output
      .join(GATK4_MARKDUPLICATES_SPARK.out.bam_index, by: [0], failOnMismatch: true)

    BAM_STATS_SAMTOOLS ( ch_bam_bai, ch_fasta )
    ch_versions = ch_versions.mix(BAM_STATS_SAMTOOLS.out.versions)
  
  emit:
    bam      = GATK4_MARKDUPLICATES_SPARK.out.output        // channel: [ val(meta), path(bam) ]
    bai      = GATK4_MARKDUPLICATES_SPARK.out.bam_index   // channel: [ val(meta), path(bai) ]
    csi      = channel.empty()                            // channel: [ val(meta), path(csi) ] (none: BAI only)

    stats    = BAM_STATS_SAMTOOLS.out.stats      // channel: [ val(meta), path(stats) ]
    flagstat = BAM_STATS_SAMTOOLS.out.flagstat   // channel: [ val(meta), path(flagstat) ]
    idxstats = BAM_STATS_SAMTOOLS.out.idxstats   // channel: [ val(meta), path(idxstats) ]

    versions = ch_versions                       // channel: [ versions.yml ]
}


