//
// BAM BASE RECALIBRATION (BQSR) WITH GATK4
//
// BaseRecalibrator runs per interval shard (scatter); the per-shard tables are gathered into ONE
// table per sample (GatherBQSRReports) and that single table is applied to every shard
// (ApplyBQSR). The recalibrated shard BAMs go straight to the caller - no merge and re-scatter.
// A merged genome-wide BQSR BAM is only produced when params.publish_bqsr_bam is set (debugging).

// Include nf-core modules
include { GATK4_BASERECALIBRATOR } from '../../../modules/nf-core/gatk4/baserecalibrator/main'
include { GATK4_GATHERBQSRREPORTS } from '../../../modules/nf-core/gatk4/gatherbqsrreports/main'
include { GATK4_APPLYBQSR } from '../../../modules/nf-core/gatk4/applybqsr/main'

// Include local subworkflows
include { BAM_MERGE } from '../../../subworkflows/local/bam_merge/main.nf'

workflow BAM_BASE_RECALIBRATION_GATK4 {
  take:
    ch_bam_interval   // channel: [ val(meta), path(bam), path(bai), path(interval) ]
    ch_shard_count   // channel (value): number of interval shards; lets a sample's tables be gathered when ITS shards are done
    ch_fasta   // channel: [ val(meta), path(fasta) ]
    ch_fai   // channel: [ val(meta), path(fai) ]
    ch_dict   // channel: [ val(meta), path(dict) ]

  main:
    ch_versions = channel.empty()
    ch_bqsr_bam = channel.empty()
    ch_bqsr_bai = channel.empty()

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

    // 3. apply the sample's single table to each of its shards
    ch_bam_interval_bqsrtable = ch_bam_interval
      .map{ meta, bam, bai, interval ->
        [ meta.id.replaceAll(/\.\d+$/, ""), meta, bam, bai, interval ]
      }
      .combine( ch_sample_table, by: 0 )
      .map{ _sample_key, meta, bam, bai, interval, table ->
        [ meta + [ bqsr: "gatk", id: meta.id+".bqsr" ], bam, bai, table, interval ]
      }

    GATK4_APPLYBQSR( ch_bam_interval_bqsrtable, fasta, fai, dict )
    ch_versions = ch_versions.mix( GATK4_APPLYBQSR.out.versions )

    // recalibrated shard BAMs with their interval, in the shard's original id
    ch_shard_intervals = ch_bam_interval_bqsrtable
      .map{ meta, _bam, _bai, _table, interval ->
        [ meta, interval ]
      }

    ch_bam_bai_interval = GATK4_APPLYBQSR.out.bam
      .join( GATK4_APPLYBQSR.out.bai )
      .join( ch_shard_intervals )
      .map{ meta, bam, bai, interval ->
        [ meta + [ id: meta.id.replaceAll(/\.bqsr$/, "") ], bam, bai, interval ]
      }

    // optional: merged genome-wide BQSR BAM, not used downstream (see params.publish_bqsr_bam)
    if ( params.publish_bqsr_bam ) {
      ch_bqsr_interval_bams = GATK4_APPLYBQSR.out.bam
        .combine( ch_shard_count )
        .map{ meta, bam, n_shards ->
          [ groupKey( meta - meta.subMap("interval") + [ id: meta.id.replaceAll(/\.\d+\.bqsr$/, ".bqsr") ], n_shards ), bam ]
        }
        .groupTuple()
        .map{ key, bams ->
          [ key.getGroupTarget(), bams ]
        }

      BAM_MERGE( ch_bqsr_interval_bams, ch_fasta, ch_fai )
      ch_versions = ch_versions.mix( BAM_MERGE.out.versions )

      ch_bqsr_bam = ch_bqsr_bam.mix( BAM_MERGE.out.bam )
      ch_bqsr_bai = ch_bqsr_bai.mix( BAM_MERGE.out.bai )
    }

  emit:
    bam_bai_interval = ch_bam_bai_interval  // channel: [ meta, bam, bai, interval ] (one recalibrated BAM per shard)
    bam = ch_bqsr_bam  // channel: [ meta, bam ]  merged BQSR BAM, only when params.publish_bqsr_bam
    bai = ch_bqsr_bai  // channel: [ meta, bai ]
    versions = ch_versions // channel: [ versions.yml ]

}
