//
// MERGE THE LANE BAMS OF A SAMPLE
//
// One BAM comes out of alignment per FASTQ pair (lane). A sample with a single pair needs no merge, so its BAM
// is passed straight through; only samples with several pairs go through SAMTOOLS_MERGE. Merging coordinate-sorted
// BAMs gives a coordinate-sorted BAM, so nothing is re-sorted, re-indexed or re-counted here (stats and index of
// these intermediate BAMs were never published or used; the deduplicated BAM gets its own index and stats later).
//
// Downstream ids and meta are the same as before this subworkflow existed: "<sample>.<aligner>.samtools".

// Include nf-core modules
include { SAMTOOLS_MERGE } from '../../../modules/nf-core/samtools/merge/main'

workflow BAM_MERGE_LANES {
    take:
    ch_bams          // channel: [ val(meta), path(bam) ]   one per FASTQ pair; meta.sample and meta.align set
    ch_lane_counts   // value channel: Map  sample name -> number of FASTQ pairs of that sample
    ch_fasta         // channel: [ val(meta), path(fasta) ]
    ch_fai           // channel: [ val(meta), path(fai) ]

    main:
    ch_versions = channel.empty()
    ch_merged_bam = channel.empty()

    def tool = params.bam_merge.tool.toLowerCase()

    if ( tool == "samtools" ) {

        // wait for exactly as many BAMs as the sample has FASTQ pairs, then decide
        ch_by_sample = ch_bams
            .combine( ch_lane_counts )
            .map{ meta, bam, counts ->
                def sample_meta = ( meta - meta.subMap('read_group') ) + [ id: "${meta.sample}.${meta.align}".toString(), merge: "samtools" ]
                [ groupKey( sample_meta, counts[meta.sample] ?: 1 ), bam ]
            }
            .groupTuple()
            .map{ key, bams ->
                [ key.getGroupTarget(), bams ]
            }
            .branch{ meta, bams ->
                single: bams.size() == 1
                multi: true
            }

        // one lane: pass through under the id a merge would have given it
        ch_single_bam = ch_by_sample.single
            .map{ meta, bams ->
                [ meta + [ id: "${meta.id}.samtools".toString() ], bams[0] ]
            }

        // several lanes: merge
        ch_multi_bams = ch_by_sample.multi
            .map{ meta, bams ->
                [ meta + [ id: "${meta.id}.samtools".toString() ], bams ]
            }

        SAMTOOLS_MERGE( ch_multi_bams, ch_fasta, ch_fai )
        ch_versions = ch_versions.mix( SAMTOOLS_MERGE.out.versions.first() )

        ch_merged_bam = ch_single_bam.mix( SAMTOOLS_MERGE.out.bam )
    }

    else {
        println ("WARNING: Skip ${tool}, because it's not known as a merge bam tool, this tool is not build in (yet).")
    }

    emit:
    bam      = ch_merged_bam   // channel: [ val(meta), path(bam) ]   coordinate-sorted, not indexed
    versions = ch_versions     // channel: [ path(versions.yml) ]
}
