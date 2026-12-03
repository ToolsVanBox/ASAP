//
// BAM GERMLINE SHORT VARIANT DISCOVERY

// Include local subworkflows
include { BAM_GERMLINE_SHORT_VARIANT_DISCOVERY_GATK4HAPLOTYPECALLER } from '../../../subworkflows/local/bam_germline_short_variant_discovery_gatk4haplotypecaller/main'
include { BAM_BASE_RECALIBRATION_GATK4 } from '../../../subworkflows/local/bam_base_recalibration_gatk4/main'
include { GVCF_SPLIT } from '../../../modules/local/gvcf/split/main'

workflow BAM_GERMLINE_SHORT_VARIANT_DISCOVERY {
  take:
    ch_bam_bai  // channel: [ meta, path(bam), path(bai) ]
    ch_extra_gvcf // channel: [ meta, path(gvcf), path(tbi) ]  existing genome-wide per-sample gVCFs: sliced per shard, joined at genotyping
    ch_intervals // channel: [ val(meta), path(interval_list) ]
    ch_fasta // channel: [ val(meta), path(fasta) ]
    ch_fai // channel: [ val(meta), path(fai) ]
    ch_dict // channel: [ val(meta), path(dict) ]

  main:
     ch_versions = Channel.empty()
     ch_germline_vcfs = Channel.empty()
     ch_germline_tbi = Channel.empty()
     ch_germline_gvcf = Channel.empty()
     ch_germline_gvcf_tbi = Channel.empty()

    def tool = params.bam_germline_short_variant_discovery.tool.toLowerCase()

    if ( tool == "gatk4haplotypecaller" ) {

      // How many shards a sample has and how many samples the batch has. groupKey needs them to release a group (the shards of ONE
      // sample, or the samples of ONE shard) as soon as it is complete. A plain groupTuple() releases nothing until every task
      // upstream of it, for all samples and shards, has finished (found in the Google Cloud run of 2026-10-11, notes section AAB).
      // Both are counted from the channels themselves, so they cannot disagree with the work that really exists. They travel as
      // their own value channels and NOT inside meta: meta is part of every task's cache hash, so a changed meta would stop -resume
      // from reusing the work of a run made before this change.
      ch_shard_count = ch_intervals.count()
      // samples per shard = those that go through HaplotypeCaller + those given as a gVCF (either may be none)
      ch_sample_count = ch_bam_bai.count()
        .combine( ch_extra_gvcf.count() )
        .map{ n_called, n_given -> n_called + n_given }

      // Existing genome-wide gVCFs (samplesheet rows gvcf + gvcf_tbi) are cut into the same shards as HaplotypeCaller's output
      GVCF_SPLIT( ch_extra_gvcf, ch_intervals.map{ meta, interval_file -> interval_file }.collect() )
      ch_versions = ch_versions.mix( GVCF_SPLIT.out.versions.first() )

      ch_gvcf_slices = GVCF_SPLIT.out.slices
        .flatMap{ meta, gvcfs, tbis ->
          def tbi_by_name = [ tbis ].flatten().collectEntries{ tbi -> [ tbi.name, tbi ] }
          [ gvcfs ].flatten().collect{ gvcf ->
            def shard = ( gvcf.name =~ /\.(\d+)\.g\.vcf\.gz$/ )[0][1]
            [ [ id: "${meta.sample}.${shard}", sample: meta.sample, run_id: meta.run_id, interval: shard ], gvcf, tbi_by_name["${gvcf.name}.tbi".toString()] ]
          }
        }

      ch_bam_bai_interval = ch_bam_bai
        .combine( ch_intervals )
        .map{ meta, bam, bai, meta2, interval_file ->
            meta = meta + [ calling_type: "germline" ]
            meta = meta + [ short_variant_caller: "gatk4haplotypecaller" ]
            meta = meta + [ interval: meta2.id ]
            meta.id = meta.id+".germline.gatk4haplotypecaller."+meta2.id
            [ meta, bam, bai, interval_file ]
          }

      BAM_BASE_RECALIBRATION_GATK4( ch_bam_bai_interval, ch_shard_count, ch_fasta, ch_fai, ch_dict )
      ch_versions = ch_versions.mix( BAM_BASE_RECALIBRATION_GATK4.out.versions )

      // one recalibrated BAM per interval shard, straight into HaplotypeCaller (no merge + re-scatter)
      ch_bam_bai_interval_bqsr = BAM_BASE_RECALIBRATION_GATK4.out.bam_bai_interval
        .map{ meta, bam, bai, interval_file ->
            [ meta, bam, bai, interval_file, [] ]
          }

      BAM_GERMLINE_SHORT_VARIANT_DISCOVERY_GATK4HAPLOTYPECALLER( ch_bam_bai_interval_bqsr, ch_gvcf_slices, ch_intervals, ch_shard_count, ch_sample_count, ch_fasta, ch_fai, ch_dict )
      ch_versions = ch_versions.mix( BAM_GERMLINE_SHORT_VARIANT_DISCOVERY_GATK4HAPLOTYPECALLER.out.versions )

      ch_germline_vcfs = ch_germline_vcfs.mix( BAM_GERMLINE_SHORT_VARIANT_DISCOVERY_GATK4HAPLOTYPECALLER.out.vcf )
      ch_germline_tbi = ch_germline_tbi.mix( BAM_GERMLINE_SHORT_VARIANT_DISCOVERY_GATK4HAPLOTYPECALLER.out.tbi )
      ch_germline_gvcf = ch_germline_gvcf.mix( BAM_GERMLINE_SHORT_VARIANT_DISCOVERY_GATK4HAPLOTYPECALLER.out.gvcf )
      ch_germline_gvcf_tbi = ch_germline_gvcf_tbi.mix( BAM_GERMLINE_SHORT_VARIANT_DISCOVERY_GATK4HAPLOTYPECALLER.out.gvcf_tbi )
    }

    else {
      println ("WARNING: Skip ${tool}, because it's not known as a bam germline short variant discovery tool, this tool is not build in (yet).")
    }

  emit:
    vcf = ch_germline_vcfs // channel: [ meta, vcf ]
    tbi = ch_germline_tbi // channel: [ meta, tbi ]
    gvcf = ch_germline_gvcf // channel: [ meta, gvcf ]
    gvcf_tbi = ch_germline_gvcf_tbi // channel: [ meta, tbi ]
    versions = ch_versions // channel: [ versions.yml ]
}
