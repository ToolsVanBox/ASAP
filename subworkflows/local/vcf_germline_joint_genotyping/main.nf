//
// VCF GERMLINE JOINT GENOTYPING (pass 2)
//
// Joint-genotypes the per-sample gVCFs published by pass 1 (samplesheet rows with gvcf + gvcf_tbi):
// GenomicsDBImport + GenotypeGVCFs per interval shard of the genotyping target list, then sort and merge.
// No BQSR and no HaplotypeCaller here.
//
// The processes are aliased (..._JOINT_GENOTYPING) so that the flags below can only ever reach THIS call:
// pass 1's GATK4_GENOTYPEGVCFS keeps its plain arguments because it is a different process name in
// configs/modules.config. The flags (--include-non-variant-sites, threshold 0,
// --only-output-calls-starting-in-intervals) are only safe with a small target list; asap.nf refuses to start
// if the genotyping interval list covers more than params.joint_genotyping.max_target_bases.

// Include nf-core modules
include { GATK4_GENOMICSDBIMPORT as GATK4_GENOMICSDBIMPORT_JOINT_GENOTYPING } from '../../../modules/nf-core/gatk4/genomicsdbimport/main'
include { GATK4_GENOTYPEGVCFS as GATK4_GENOTYPEGVCFS_JOINT_GENOTYPING } from '../../../modules/nf-core/gatk4/genotypegvcfs/main'
include { BCFTOOLS_SORT as BCFTOOLS_SORT_JOINT_GENOTYPING } from '../../../modules/nf-core/bcftools/sort/main'
include { GATK4_MERGEVCFS as GATK4_MERGEVCFS_JOINT_GENOTYPING } from '../../../modules/nf-core/gatk4/mergevcfs/main'

workflow VCF_GERMLINE_JOINT_GENOTYPING {
  take:
    ch_gvcf_tbi   // channel: [ val(meta), path(gvcf), path(tbi) ]   one row per sample
    ch_intervals  // channel: [ val(meta), path(interval_list) ]     scattered genotyping targets, meta.id = shard number
    ch_fasta      // channel: [ val(meta), path(fasta) ]
    ch_fai        // channel: [ val(meta), path(fai) ]
    ch_dict       // channel: [ val(meta), path(dict) ]

  main:
    ch_versions = channel.empty()

    fasta = ch_fasta.map{ meta, fasta -> [ fasta ] }
    fai = ch_fai.map{ meta, fai -> [ fai ] }
    dict = ch_dict.map{ meta, dict -> [ dict ] }

    def dbsnp = []
    def dbsnp_tbi = []

    // dbSNP (rsIDs in the VCF, used by PTATO); a missing VCF or index is an error, as in pass 1
    if ( params.genomes[params.genome].dbsnp.isEmpty() ) {
      println ">>> WARNING: params.genomes.${params.genome}.dbsnp is empty: no dbSNP will be used, so the VCF will have no rsIDs"
    }
    params.genomes[params.genome].dbsnp.each { dbsnp_file ->
      def dbsnp_tbi_file = dbsnp_file+".tbi"
      if ( !file(dbsnp_file).exists() || !file(dbsnp_tbi_file).exists() ) {
        error "dbSNP file ${dbsnp_file} and/or its index ${dbsnp_tbi_file} does not exist (params.genomes.${params.genome}.dbsnp)"
      }
      dbsnp.add( dbsnp_file )
      dbsnp_tbi.add( dbsnp_tbi_file )
    }

    // all samples of the run together, once per interval shard
    ch_genomicsdbimport = ch_gvcf_tbi
      .map{ meta, gvcf, tbi ->
        [ meta.run_id, gvcf, tbi ]
      }
      .groupTuple()
      .combine( ch_intervals )
      .map{ run_id, gvcfs, tbis, meta2, interval_file ->
        [ [ id: "${run_id}.${meta2.id}", run_id: run_id, interval: meta2.id ], gvcfs, tbis, interval_file, [], [] ]
      }

    GATK4_GENOMICSDBIMPORT_JOINT_GENOTYPING( ch_genomicsdbimport, false, false, false )
    ch_versions = ch_versions.mix( GATK4_GENOMICSDBIMPORT_JOINT_GENOTYPING.out.versions )

    // GenotypeGVCFs gets the same shard as -L (needed by --only-output-calls-starting-in-intervals)
    ch_shard_interval = ch_genomicsdbimport
      .map{ meta, _gvcfs, _tbis, interval_file, _interval_value, _wspace ->
        [ meta, interval_file ]
      }

    ch_genotypegvcfs = GATK4_GENOMICSDBIMPORT_JOINT_GENOTYPING.out.genomicsdb
      .join( ch_shard_interval )
      .map{ meta, genomicsdb, interval_file ->
        [ meta, genomicsdb, [], interval_file, [] ]
      }

    GATK4_GENOTYPEGVCFS_JOINT_GENOTYPING( ch_genotypegvcfs, fasta, fai, dict, dbsnp, dbsnp_tbi )
    ch_versions = ch_versions.mix( GATK4_GENOTYPEGVCFS_JOINT_GENOTYPING.out.versions )

    BCFTOOLS_SORT_JOINT_GENOTYPING( GATK4_GENOTYPEGVCFS_JOINT_GENOTYPING.out.vcf )
    ch_versions = ch_versions.mix( BCFTOOLS_SORT_JOINT_GENOTYPING.out.versions )

    // same meta as pass 1's run-level VCF, so annotation / filtration treat it the same way
    ch_mergevcfs = BCFTOOLS_SORT_JOINT_GENOTYPING.out.vcf
      .map{ meta, vcf ->
        [ [ id: meta.run_id, calling_type: "germline", short_variant_caller: "gatk4haplotypecaller" ], vcf ]
      }
      .groupTuple()

    GATK4_MERGEVCFS_JOINT_GENOTYPING( ch_mergevcfs, ch_dict )
    ch_versions = ch_versions.mix( GATK4_MERGEVCFS_JOINT_GENOTYPING.out.versions )

  emit:
    vcf = GATK4_MERGEVCFS_JOINT_GENOTYPING.out.vcf // channel: [ meta, vcf ]
    tbi = GATK4_MERGEVCFS_JOINT_GENOTYPING.out.tbi // channel: [ meta, tbi ]
    versions = ch_versions // channel: [ versions.yml ]
}
