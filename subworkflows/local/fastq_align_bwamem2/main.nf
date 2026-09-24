//
// Alignment with BWAMEM2
//

// Include nf-core modules
include { BWAMEM2_MEM } from '../../../modules/nf-core/bwamem2/mem/main'

include { SAMTOOLS_SORT } from '../../../modules/nf-core/samtools/sort/main'

workflow FASTQ_ALIGN_BWAMEM2 {
    take:
        ch_reads        // channel (mandatory): [ val(meta), [ path(reads) ] ]
        ch_index        // channel (mandatory): [ val(meta2), path(index) ]
        val_sort_bam    // boolean (mandatory): true or false
        ch_fasta        // channel (optional) : [ path(fasta) ]

    main:
        ch_versions = Channel.empty()

        //
        // Map reads with BWAMEM2
        //

        BWAMEM2_MEM ( ch_reads, ch_index, val_sort_bam )
        ch_versions = ch_versions.mix(BWAMEM2_MEM.out.versions.first())

        //
        // The aligner already sorts when val_sort_bam is true (the default, params.fastq_align.bam_sort). Only sort here if it
        // did not. No index and no samtools stats: these intermediate BAMs are merged / deduplicated next, and stats are
        // published for the deduplicated BAM only.
        //

        ch_bam = BWAMEM2_MEM.out.bam
        if ( !val_sort_bam ) {
            SAMTOOLS_SORT ( BWAMEM2_MEM.out.bam )
            ch_versions = ch_versions.mix(SAMTOOLS_SORT.out.versions)
            ch_bam = SAMTOOLS_SORT.out.bam
        }

    emit:
        bam_orig = BWAMEM2_MEM.out.bam   // channel: [ val(meta), path(bam) ]  as the aligner wrote it
        bam      = ch_bam                 // channel: [ val(meta), path(bam) ]  coordinate-sorted

        versions = ch_versions         // channel: [ path(versions.yml) ]
    }
