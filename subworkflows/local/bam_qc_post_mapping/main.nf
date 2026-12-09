//
// PRE MAPPING QC

// Include nf-core subworkflows
include { BAM_QC_PICARD } from '../../../subworkflows/nf-core/bam_qc_picard/main.nf'

workflow BAM_QC_POST_MAPPING {
  take:
    ch_bam_bai // channel: [ meta, path(bam), path(bai) ]
    ch_fasta // channel: [ val(meta), path(fasta) ]
    ch_fai // channel: [ val(meta), path(fai) ]
    ch_dict // channel: [ val(meta), path(dict) ]

  main:
    ch_versions = Channel.empty()

    def tool = params.bam_qc_post_mapping.tool.toLowerCase()
    ch_alignment_summary = Channel.empty()
    ch_wgs_metrics       = Channel.empty()

    // Run Picard
    if ( tool  == "picard" ) {
        ch_bam_bai_picard = ch_bam_bai.map{ meta, bam, bai -> [ meta, bam, bai, [], [] ] }

        BAM_QC_PICARD( ch_bam_bai_picard, ch_fasta, ch_fai, ch_dict )
        ch_versions = ch_versions.mix( BAM_QC_PICARD.out.versions.first() )

        // The two Picard files of the QC report: the alignment summary of CollectMultipleMetrics, and CollectWgsMetrics
        ch_alignment_summary = BAM_QC_PICARD.out.multiple_metrics
            .map{ meta, files -> [ meta, [ files ].flatten().find{ it.getName().endsWith('.alignment_summary_metrics') } ] }
            .filter{ _meta, f -> f }
        ch_wgs_metrics = BAM_QC_PICARD.out.coverage_metrics
            .map{ meta, files -> [ meta, [ files ].flatten().find{ it.getName().endsWith('.CollectWgsMetrics.coverage_metrics') } ] }
            .filter{ _meta, f -> f }
    }

    else {
      println ("WARNING: Skip ${tool}, because it's not known as a QC post mapping tool, this tool is not build in (yet).")
    }

  emit:
    alignment_summary = ch_alignment_summary // channel: [ meta, alignment_summary_metrics ]
    wgs_metrics       = ch_wgs_metrics       // channel: [ meta, CollectWgsMetrics.coverage_metrics ]
    versions = ch_versions // channel: [ versions.yml ]

}
