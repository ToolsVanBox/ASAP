//
// BAM GERMLINE SHORT VARIANT DISCOVERY HAPLOTYPECALLER

// Include nf-core modules
include { GATK4_HAPLOTYPECALLER } from '../../../modules/nf-core/gatk4/haplotypecaller/main'
include { GATK4_MERGEVCFS as GATK4_MERGEVCFS_GENOTYPEGVCFS} from '../../../modules/nf-core/gatk4/mergevcfs/main'
include { GATK4_MERGEVCFS as GATK4_MERGEVCFS_GVCF } from '../../../modules/nf-core/gatk4/mergevcfs/main'
include { GATK4_COMBINEGVCFS } from '../../../modules/nf-core/gatk4/combinegvcfs/main'                                                
include { GATK4_GENOTYPEGVCFS } from '../../../modules/nf-core/gatk4/genotypegvcfs/main'                                              
include { GATK4_GENOMICSDBIMPORT } from '../../../modules/nf-core/gatk4/genomicsdbimport/main'
include { BCFTOOLS_SORT } from '../../../modules/nf-core/bcftools/sort/main'
include { BCFTOOLS_SITES_ONLY } from '../../../modules/local/bcftools/sites_only/main'
include { GATK4_VARIANTRECALIBRATOR as GATK4_VARIANTRECALIBRATOR_INDEL } from '../../../modules/nf-core/gatk4/variantrecalibrator/main'
include { GATK4_VARIANTRECALIBRATOR as GATK4_VARIANTRECALIBRATOR_SNP } from '../../../modules/nf-core/gatk4/variantrecalibrator/main'
include { GATK4_APPLYVQSR as GATK4_APPLYVQSR_INDEL } from '../../../modules/nf-core/gatk4/applyvqsr/main'
include { GATK4_APPLYVQSR as GATK4_APPLYVQSR_SNP } from '../../../modules/nf-core/gatk4/applyvqsr/main'

workflow BAM_GERMLINE_SHORT_VARIANT_DISCOVERY_GATK4HAPLOTYPECALLER {
  take:
    ch_bam_interval   // channel: [ val(meta), path(bam), path(bai), path(interval), path(dragstr_model) ]
    ch_extra_gvcf   // channel: [ val(meta), path(gvcf), path(tbi) ]  existing genome-wide gVCFs (no BQSR / HaplotypeCaller), added to every shard's import
    ch_shard_count   // channel (value): number of interval shards; lets a sample's gVCFs be merged when ITS shards are done
    ch_sample_count   // channel (value): number of samples that go through HaplotypeCaller; lets a shard's import start when ITS gVCFs are done
    ch_fasta   // channel: [ val(meta), path(fasta) ]
    ch_fai   // channel: [ val(meta), path(fai) ]
    ch_dict   // channel: [ val(meta), path(dict) ]

  main:
    ch_versions = Channel.empty()
    ch_vcf = Channel.empty()
    ch_tbi = Channel.empty()
    
    fasta = ch_fasta.map{ meta, fasta -> [ fasta ] }
    fai = ch_fai.map{ meta, fai -> [ fai ] }
    dict = ch_dict.map{ meta, dict -> [ dict ] }
    
    def dbsnp = []
    def dbsnp_tbi = []

    // dbSNP is passed to GenotypeGVCFs so that rsIDs end up in the VCF; PTATO's germline
    // extraction relies on them. A missing VCF or index is an error (this used to warn and carry on, and
    // the `|` test only caught the case where BOTH were missing).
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

    // No --dbsnp here: in HaplotypeCaller it only annotates the gVCF records (ID / DB) and does not affect the calls;
    // the rsIDs in the VCF come from GenotypeGVCFs below. Keeps the (large) dbSNP file out of every per-shard HC task.
    GATK4_HAPLOTYPECALLER( ch_bam_interval, fasta, fai, dict, [], [] )
    ch_versions = ch_versions.mix( GATK4_HAPLOTYPECALLER.out.versions )  

    // One genome-wide gVCF per sample, published to <out_dir>/gvcf. Re-genotyping (stage 3) starts from these.
    // HaplotypeCaller runs per interval shard, so the shard gVCFs of a sample are merged back together.
    ch_sample_gvcf = channel.empty()
    ch_sample_gvcf_tbi = channel.empty()
    if ( params.bam_germline_short_variant_discovery.publish_gvcf ) {
      // groupKey(sample, number of shards): a sample's gVCF is merged when ITS shards are done, not when the whole batch is
      ch_shard_gvcfs = GATK4_HAPLOTYPECALLER.out.vcf
        .combine( ch_shard_count )
        .map{ meta, gvcf, n_shards ->
          [ groupKey( meta.id.replaceAll(/\.\d+$/, ""), n_shards ), meta, gvcf ]
        }
        .groupTuple()
        .map{ _key, metas, gvcfs ->
          [ [ id: metas[0].sample, sample: metas[0].sample, run_id: metas[0].run_id, calling_type: "germline", short_variant_caller: "gatk4haplotypecaller" ], gvcfs ]
        }

      GATK4_MERGEVCFS_GVCF( ch_shard_gvcfs, ch_dict )
      ch_versions = ch_versions.mix( GATK4_MERGEVCFS_GVCF.out.versions )

      ch_sample_gvcf = GATK4_MERGEVCFS_GVCF.out.vcf
      ch_sample_gvcf_tbi = GATK4_MERGEVCFS_GVCF.out.tbi
    }

    // Existing genome-wide gVCFs (samplesheet rows with gvcf + gvcf_tbi, typically the germline control called once in an earlier
    // run) go into every shard's import next to the batch's own shard gVCFs; GenomicsDBImport reads only the shard (-L) from them.
    // A map is combined (not a list), so combine does not flatten it. Without any such row the lists are empty.
    ch_extra = ch_extra_gvcf
      .toList()
      .map{ rows -> [ extra: [ gvcfs: rows.collect{ it[1] }, tbis: rows.collect{ it[2] }, samples: rows.collect{ it[0].sample } ] ] }
      .ifEmpty( [ extra: [ gvcfs: [], tbis: [], samples: [] ] ] )

    // One group per shard: all the samples' gVCFs of that shard. groupKey(shard, number of samples) starts a shard's import as soon as
    // every sample has finished THAT shard; a plain groupTuple( by: 5 ) waited for every shard of every sample.
    ch_genomicsdbimport = GATK4_HAPLOTYPECALLER.out.vcf
      .join( GATK4_HAPLOTYPECALLER.out.tbi )
      .join( ch_bam_interval )
      .combine( ch_sample_count )
      .map{ meta, gvcf, tbi, bam, bai, interval, dragstr, n_samples ->
        [ groupKey( meta.interval, n_samples ), meta, gvcf, tbi, interval ]
      }
      .groupTuple()
      .map{ _shard, meta, gvcf, tbi, intervals ->
        def m = meta[0].id =~ /.(\d+)$/
        def interval_id = m[0][1]
        [ [id: "${meta[0].run_id}.${interval_id}", run_id: meta[0].run_id ], gvcf, tbi, intervals[0], [], [] ]
      }
      .combine( ch_extra )
      .map{ meta, gvcf, tbi, intervals, v, w, extra ->
        [ meta, gvcf + extra.extra.gvcfs, tbi + extra.extra.tbis, intervals, v, w ]
      }
      GATK4_GENOMICSDBIMPORT( ch_genomicsdbimport, false, false, false )

    ch_versions = ch_versions.mix( GATK4_GENOMICSDBIMPORT.out.versions )  

    ch_genotypegvcfs = GATK4_GENOMICSDBIMPORT.out.genomicsdb
      .map{ meta, genomicsdb -> 
        [ meta, genomicsdb, [], [], [] ] 
      }
    
    GATK4_GENOTYPEGVCFS( ch_genotypegvcfs, fasta, fai, dict, dbsnp, dbsnp_tbi )
    ch_versions = ch_versions.mix( GATK4_GENOTYPEGVCFS.out.versions )

    // Sort each shard's VCF before merging. GenotypeGVCFs' per-shard output is NOT reliably coordinate-sorted: without
    // this, Picard MergeVcfs stops with "The elements of the input Iterators are not sorted" (first HPC Discovery run,
    // 2026-09-24). This is the step that was briefly removed on the assumption that the output is already sorted.
    BCFTOOLS_SORT( GATK4_GENOTYPEGVCFS.out.vcf )
    ch_versions = ch_versions.mix( BCFTOOLS_SORT.out.versions )

    ch_mergevcfs_genotypegvcfs = BCFTOOLS_SORT.out.vcf
      .map{ meta, vcf -> 
        [ [ id:meta.run_id, calling_type:"germline", short_variant_caller:"gatk4haplotypecaller" ], vcf ]
      }
      .groupTuple()

    GATK4_MERGEVCFS_GENOTYPEGVCFS( ch_mergevcfs_genotypegvcfs, ch_dict )
    ch_versions = ch_versions.mix( GATK4_MERGEVCFS_GENOTYPEGVCFS.out.versions )
    
    if ( params.bam_germline_short_variant_discovery.vqsr ) {
      // VQSR training resources
      ch_resources_snp = channel.fromList(params.genomes[params.genome].known_vqsr_snp)
      .multiMap { name, label, vcf_path ->
          vcfs:   file(vcf_path)
          tbis:   file("${vcf_path}.tbi")
          labels: "--resource:${name},${label} ${file(vcf_path).name}"   // the staged copy (a bare file name in the task dir): a gs:// path is not readable by GATK inside the container
      }

      known_snps   = ch_resources_snp.vcfs.toList()
      known_snps_tbi   = ch_resources_snp.tbis.toList()
      known_snps_labels = ch_resources_snp.labels.toList()

      ch_resources_indel = channel.fromList(params.genomes[params.genome].known_vqsr_indel)
      .multiMap { name, label, vcf_path ->
          vcfs:   file(vcf_path)
          tbis:   file("${vcf_path}.tbi")
          labels: "--resource:${name},${label} ${file(vcf_path).name}"   // the staged copy (a bare file name in the task dir): a gs:// path is not readable by GATK inside the container
      }

      known_indels   = ch_resources_indel.vcfs.toList()
      known_indels_tbi   = ch_resources_indel.tbis.toList()
      known_indels_labels = ch_resources_indel.labels.toList()

      ch_vqsr = GATK4_MERGEVCFS_GENOTYPEGVCFS.out.vcf
        .join( GATK4_MERGEVCFS_GENOTYPEGVCFS.out.tbi )

      // VariantRecalibrator reads only the INFO annotations, so it gets the VCF without genotypes (much less to parse); ApplyVQSR below
      // still takes the full VCF (ch_vqsr). Switch: params.bam_germline_short_variant_discovery.vqsr_sites_only.
      ch_vqsr_train = ch_vqsr
      if ( params.bam_germline_short_variant_discovery.vqsr_sites_only ) {
        BCFTOOLS_SITES_ONLY( ch_vqsr )
        ch_versions = ch_versions.mix( BCFTOOLS_SITES_ONLY.out.versions )
        ch_vqsr_train = BCFTOOLS_SITES_ONLY.out.vcf.join( BCFTOOLS_SITES_ONLY.out.tbi )
      }

      GATK4_VARIANTRECALIBRATOR_INDEL( ch_vqsr_train, known_indels, known_indels_tbi, known_indels_labels, fasta, fai, dict )
      ch_versions = ch_versions.mix( GATK4_VARIANTRECALIBRATOR_INDEL.out.versions )

      GATK4_VARIANTRECALIBRATOR_SNP( ch_vqsr_train, known_snps, known_snps_tbi, known_snps_labels, fasta, fai, dict )
      ch_versions = ch_versions.mix( GATK4_VARIANTRECALIBRATOR_SNP.out.versions )

      ch_applyvqsr_snp = ch_vqsr
        .join( GATK4_VARIANTRECALIBRATOR_SNP.out.recal )
        .join( GATK4_VARIANTRECALIBRATOR_SNP.out.idx )
        .join( GATK4_VARIANTRECALIBRATOR_SNP.out.tranches )

      GATK4_APPLYVQSR_SNP( ch_applyvqsr_snp, fasta, fai, dict )
      ch_versions = ch_versions.mix( GATK4_APPLYVQSR_SNP.out.versions )

      ch_applyvqsr_indel = GATK4_APPLYVQSR_SNP.out.vcf
        .join( GATK4_APPLYVQSR_SNP.out.tbi )
        .join( GATK4_VARIANTRECALIBRATOR_INDEL.out.recal )
        .join( GATK4_VARIANTRECALIBRATOR_INDEL.out.idx )
        .join( GATK4_VARIANTRECALIBRATOR_INDEL.out.tranches )

      GATK4_APPLYVQSR_INDEL( ch_applyvqsr_indel, fasta, fai, dict )
      ch_versions = ch_versions.mix( GATK4_APPLYVQSR_INDEL.out.versions )

      // VQSR runs on the run-level merged VCF, so its output is already a single VCF per run
      // (the former GATK4_MERGEVCFS_VQSR only re-merged that one file)
      ch_vcf = ch_vcf.mix( GATK4_APPLYVQSR_INDEL.out.vcf )
      ch_tbi = ch_tbi.mix( GATK4_APPLYVQSR_INDEL.out.tbi )
    }
    else {
      // VQSR switched off: the run-level genotyped VCF goes on unrecalibrated
      ch_vcf = ch_vcf.mix( GATK4_MERGEVCFS_GENOTYPEGVCFS.out.vcf )
      ch_tbi = ch_tbi.mix( GATK4_MERGEVCFS_GENOTYPEGVCFS.out.tbi )
    }

  emit:
    vcf = ch_vcf // channel: [ meta, vcf ] 
    tbi = ch_tbi // channel: [ meta, tbi ]
    gvcf = ch_sample_gvcf // channel: [ meta, gvcf ]  one genome-wide gVCF per sample (params...publish_gvcf)
    gvcf_tbi = ch_sample_gvcf_tbi // channel: [ meta, tbi ]
    versions = ch_versions // channel: [ versions.yml ]
}


