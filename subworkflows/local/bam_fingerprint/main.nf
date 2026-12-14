//
// BAM FINGERPRINT
//
// Two routes (params.bam_fingerprint.source, decided in workflows/asap.nf - fingerprintFromGvcf()):
//   gVCF (default when Discovery makes per-sample gVCFs, 2026-12-14): one short GenotypeGVCFs task per sample at the fingerprint sites;
//        Picard CrosscheckFingerprints compares those small VCFs and the heatmap gets the 81-SNP panel. No BAM is read.
//   BAM:  Picard CrosscheckFingerprints reads every BAM; UnifiedGenotyper genotypes the 81-SNP panel per BAM for the heatmap.

// Include local subworkflows
include { BAM_FINGERPRINT_PICARD } from '../../../subworkflows/local/bam_fingerprint_picard/main'
include { BAM_FINGERPRINT_GATK } from '../../../subworkflows/local/bam_fingerprint_gatk/main'
include { GVCF_FINGERPRINT_GENOTYPES } from '../../../modules/local/gvcf/fingerprint_genotypes/main'
include { FINGERPRINT_HEATMAP } from '../../../modules/local/fingerprint/heatmap/main'

workflow BAM_FINGERPRINT {
  take:
    ch_bam_bai  // channel: [ meta, path(bam), path(bai) ]
    ch_gvcf_tbi // channel: [ meta, path(gvcf), path(tbi) ]  one genome-wide gVCF per sample (used by the gVCF route)
    from_gvcf   // boolean: true = gVCF route
    ch_fasta    // channel: [ val(meta), path(fasta) ]
    ch_fai      // channel: [ val(meta), path(fai) ]
    ch_dict     // channel: [ val(meta), path(dict) ]

  main:
    ch_versions = Channel.empty()

    def haplotype_file = file( params.genomes[params.genome].haplotype, checkIfExists: true )
    ch_haplotype = Channel.value( haplotype_file )

    if ( from_gvcf ) {
        def panel_file = file( params.genomes[params.genome].gatk_fingerprint_vcf, checkIfExists: true )

        GVCF_FINGERPRINT_GENOTYPES( ch_gvcf_tbi, haplotype_file, panel_file,
            ch_fasta.map{ _meta, f -> f }, ch_fai.map{ _meta, f -> f }, ch_dict.map{ _meta, f -> f } )
        ch_versions = ch_versions.mix( GVCF_FINGERPRINT_GENOTYPES.out.versions.first() )

        if ( params.bam_fingerprint.picard ) {
            // one task for the run: every sample's site VCF (+ index; the module passes only the VCFs as --INPUT)
            ch_vcfs_picard = GVCF_FINGERPRINT_GENOTYPES.out.sites
                .map{ meta, vcf, tbi -> [ [ id: meta.run_id ], [ vcf, tbi ] ] }
                .groupTuple()
                .map{ meta, files -> [ meta, files.flatten() ] }

            BAM_FINGERPRINT_PICARD( ch_vcfs_picard, [], ch_haplotype )
            ch_versions = ch_versions.mix( BAM_FINGERPRINT_PICARD.out.versions )
        }

        if ( params.bam_fingerprint.gatk_unifiedgenotyper ) {
            FINGERPRINT_HEATMAP( GVCF_FINGERPRINT_GENOTYPES.out.panel
                .map{ meta, vcf, tbi -> [ [ id: meta.run_id ], vcf, tbi ] }
                .groupTuple() )
        }
    }
    else {
        // Run Picard Fingerprint
        if ( params.bam_fingerprint.picard ) {
            ch_bam_bai_picard = ch_bam_bai.map{ meta, bam, _bai -> [ [ id:meta.run_id ], bam ] }.groupTuple()

            BAM_FINGERPRINT_PICARD( ch_bam_bai_picard, [], ch_haplotype )
            ch_versions = ch_versions.mix( BAM_FINGERPRINT_PICARD.out.versions )
        }

        // Run GATKunifiedgenotyper
        if ( params.bam_fingerprint.gatk_unifiedgenotyper ) {
            BAM_FINGERPRINT_GATK( ch_bam_bai, ch_fasta, ch_fai, ch_dict )
        }
    }

  emit:
    versions = ch_versions // channel: [ versions.yml ]
}
