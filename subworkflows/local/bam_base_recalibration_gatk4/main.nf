//
// BAM BASE RECALIBRATION (BQSR) WITH GATK4
//
// BaseRecalibrator runs per interval shard (scatter); the per-shard tables are gathered into ONE
// table per sample (GatherBQSRReports). Each shard is handed on WITH that table: ApplyBQSR runs in the same task
// as HaplotypeCaller (GATK4_APPLYBQSR_HAPLOTYPECALLER, in the calling subworkflow; since 2026-12-14). The optional
// merged genome-wide BQSR BAM (params.publish_bqsr_bam) is made there too.

// Include nf-core modules
include { GATK4_BASERECALIBRATOR } from '../../../modules/nf-core/gatk4/baserecalibrator/main'
include { GATK4_GATHERBQSRREPORTS } from '../../../modules/nf-core/gatk4/gatherbqsrreports/main'

workflow BAM_BASE_RECALIBRATION_GATK4 {
  take:
    ch_bam_interval   // channel: [ val(meta), path(bam), path(bai), path(interval) ]
    ch_shard_count   // channel (value): number of interval shards; lets a sample's tables be gathered when ITS shards are done
    ch_fasta   // channel: [ val(meta), path(fasta) ]
    ch_fai   // channel: [ val(meta), path(fai) ]
    ch_dict   // channel: [ val(meta), path(dict) ]

  main:
    ch_versions = channel.empty()

    fasta = ch_fasta.map{ meta, fasta -> [ fasta ] }
    fai = ch_fai.map{ meta, fai -> [ fai ] }
    dict = ch_dict.map{ meta, dict -> [ dict ] }

    def known_sites = []
    def known_sites_tbi = []

    params.genomes[params.genome].known_sites_bqsr.each { known_site_file ->
      def known_site_tbi_file = known_site_file+".tbi"
      // a known-sites VCF without its index (or the reverse) used to be kept and fail later, or be
      // dropped silently; recalibrating without the requested known sites is not acceptable either
      if ( !file(known_site_file).exists() || !file(known_site_tbi_file).exists() ) {
        error "BQSR known-sites file ${known_site_file} and/or its index ${known_site_tbi_file} does not exist (params.genomes.${params.genome}.known_sites_bqsr)"
      }
      known_sites.add( known_site_file )
      known_sites_tbi.add( known_site_tbi_file )
    }

    // 1. per-shard tables
    GATK4_BASERECALIBRATOR( ch_bam_interval, fasta, fai, dict, known_sites, known_sites_tbi )
    ch_versions = ch_versions.mix( GATK4_BASERECALIBRATOR.out.versions )

    // 2. one table per sample. Shard ids are "<sample...>.<shard number>".
    // groupKey(sample, number of shards) releases a sample's tables as soon as ITS shards are done. A plain groupTuple() would hold
    // every sample back until the last BaseRecalibrator task of the whole batch had finished.
    ch_shard_tables = GATK4_BASERECALIBRATOR.out.table
      .combine( ch_shard_count )
      .map{ meta, table, n_shards ->
        [ groupKey( meta.id.replaceAll(/\.\d+$/, ""), n_shards ), table ]
      }
      .groupTuple()
      .map{ sample_key, tables ->
        [ [ id: sample_key.getGroupTarget() ], tables ]
      }

    GATK4_GATHERBQSRREPORTS( ch_shard_tables )
    ch_versions = ch_versions.mix( GATK4_GATHERBQSRREPORTS.out.versions )

    ch_sample_table = GATK4_GATHERBQSRREPORTS.out.table
      .map{ meta, table ->
        [ meta.id, table ]
      }

    // 3. each shard with its sample's single table (applied by ApplyBQSR in the calling task)
    ch_bam_bai_table_interval = ch_bam_interval
      .map{ meta, bam, bai, interval ->
        [ meta.id.replaceAll(/\.\d+$/, ""), meta, bam, bai, interval ]
      }
      .combine( ch_sample_table, by: 0 )
      .map{ _sample_key, meta, bam, bai, interval, table ->
        [ meta + [ bqsr: "gatk" ], bam, bai, table, interval ]
      }

  emit:
    bam_bai_table_interval = ch_bam_bai_table_interval  // channel: [ meta, bam, bai, table, interval ] (one per shard; the BAM is NOT recalibrated yet)
    versions = ch_versions // channel: [ versions.yml ]

}
