//
// VCF GERMLINE RE-GENOTYPING
//
// Stage 3 of the three-stage framework (1. Discovery, 2. Filtration [PTATO, external], 3. Re-genotyping):
// re-genotypes the per-sample gVCFs published by Discovery (samplesheet rows with gvcf + gvcf_tbi), at a
// small, curated list of positions, across the whole cohort: GenomicsDBImport + GenotypeGVCFs per interval
// shard of the re-genotyping target list, then merge. No BQSR and no HaplotypeCaller here.
//
// The processes are aliased (..._REGENOTYPING) so that the flags below can only ever reach THIS call:
// Discovery's GATK4_GENOTYPEGVCFS keeps its plain arguments because it is a different process name in
// configs/modules.config. The flags (--include-non-variant-sites, threshold 0,
// --only-output-calls-starting-in-intervals) are only safe with a small target list; asap.nf refuses to start
// if the re-genotyping interval list covers more than params.regenotyping.max_target_bases.

// params.regenotyping.trim_gvcfs (default true): each gVCF is first cut down to the records that overlap a target (GVCF_TRIM, one task per
// sample), and the import reads those small files. false = the import reads the genome-wide gVCFs in every shard (the route before 2026-12-16).

// Include local modules
include { GVCF_TRIM } from '../../../modules/local/gvcf/trim/main'

// Include nf-core modules
include { GATK4_GENOMICSDBIMPORT as GATK4_GENOMICSDBIMPORT_REGENOTYPING } from '../../../modules/nf-core/gatk4/genomicsdbimport/main'
include { GATK4_GENOTYPEGVCFS as GATK4_GENOTYPEGVCFS_REGENOTYPING } from '../../../modules/nf-core/gatk4/genotypegvcfs/main'
include { GATK4_MERGEVCFS as GATK4_MERGEVCFS_REGENOTYPING } from '../../../modules/nf-core/gatk4/mergevcfs/main'

workflow VCF_GERMLINE_REGENOTYPING {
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

    // dbSNP (rsIDs in the VCF, used by PTATO); a missing VCF or index is an error, as in Discovery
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

    ch_import_gvcf_tbi = ch_gvcf_tbi
    if ( params.regenotyping.trim_gvcfs ) {
      GVCF_TRIM( ch_gvcf_tbi, ch_intervals.map{ _meta, interval_file -> interval_file }.toSortedList{ a, b -> a.name <=> b.name } )
      ch_versions = ch_versions.mix( GVCF_TRIM.out.versions )
      ch_import_gvcf_tbi = GVCF_TRIM.out.gvcf

      // one table for the run: target bases that each sample's gVCF covers
      GVCF_TRIM.out.summary
        .collectFile( name: 'gvcf_trim_summary.tsv', storeDir: "${params.out_dir}/regenotyping", keepHeader: true, skip: 1, sort: { f -> f.name } )
    }

    // all samples of the run together, once per interval shard; sorted by file name, so that -resume does not depend on which sample was ready first
    ch_genomicsdbimport = ch_import_gvcf_tbi
      .map{ meta, gvcf, tbi ->
        [ meta.run_id, gvcf, tbi ]
      }
      .groupTuple()
      .map{ run_id, gvcfs, tbis -> [ run_id, gvcfs.sort( false ){ f -> f.name }, tbis.sort( false ){ f -> f.name } ] }
      .combine( ch_intervals )
      .map{ run_id, gvcfs, tbis, meta2, interval_file ->
        [ [ id: "${run_id}.${meta2.id}", run_id: run_id, interval: meta2.id ], gvcfs, tbis, interval_file, [], [] ]
      }

    GATK4_GENOMICSDBIMPORT_REGENOTYPING( ch_genomicsdbimport, false, false, false )
    ch_versions = ch_versions.mix( GATK4_GENOMICSDBIMPORT_REGENOTYPING.out.versions )

    // GenotypeGVCFs gets the same shard as -L (needed by --only-output-calls-starting-in-intervals)
    ch_shard_interval = ch_genomicsdbimport
      .map{ meta, _gvcfs, _tbis, interval_file, _interval_value, _wspace ->
        [ meta, interval_file ]
      }

    ch_genotypegvcfs = GATK4_GENOMICSDBIMPORT_REGENOTYPING.out.genomicsdb
      .join( ch_shard_interval )
      .map{ meta, genomicsdb, interval_file ->
        [ meta, genomicsdb, [], interval_file, [] ]
      }

    GATK4_GENOTYPEGVCFS_REGENOTYPING( ch_genotypegvcfs, fasta, fai, dict, dbsnp, dbsnp_tbi )
    ch_versions = ch_versions.mix( GATK4_GENOTYPEGVCFS_REGENOTYPING.out.versions )

    // Each shard's VCF is sorted inside the GenotypeGVCFs task (ext.sort_output; see the note in the Discovery subworkflow).
    // Same meta as the Discovery run-level VCF, so annotation / filtration treat it the same way.
    ch_mergevcfs = GATK4_GENOTYPEGVCFS_REGENOTYPING.out.vcf
      .map{ meta, vcf ->
        [ [ id: meta.run_id, calling_type: "germline", short_variant_caller: "gatk4haplotypecaller" ], vcf ]
      }
      .groupTuple()

    GATK4_MERGEVCFS_REGENOTYPING( ch_mergevcfs, ch_dict )
    ch_versions = ch_versions.mix( GATK4_MERGEVCFS_REGENOTYPING.out.versions )

  emit:
    vcf = GATK4_MERGEVCFS_REGENOTYPING.out.vcf // channel: [ meta, vcf ]
    tbi = GATK4_MERGEVCFS_REGENOTYPING.out.tbi // channel: [ meta, tbi ]
    versions = ch_versions // channel: [ versions.yml ]
}
