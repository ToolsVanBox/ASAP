//
// Alignment with BWA
//

// Include nf-core modules
include { BWA_MEM                 } from '../../../modules/nf-core/bwa/mem/main'

include { SAMTOOLS_SORT } from '../../../modules/nf-core/samtools/sort/main'

workflow FASTQ_ALIGN_BWA {
    take:
    ch_reads        // channel (mandatory): [ val(meta), [ path(reads) ] ]
    ch_index        // channel (mandatory): [ val(meta2), path(index) ]
    val_sort_bam    // boolean (mandatory): true or false
    ch_fasta        // channel (optional) : [ path(fasta) ]

    main:
    ch_versions = Channel.empty()

    //
    // Map reads with BWA
    //

    BWA_MEM ( ch_reads, ch_index, val_sort_bam )
    ch_versions = ch_versions.mix(BWA_MEM.out.versions.first())

    //
    // The aligner already sorts when val_sort_bam is true (the default, params.fastq_align.bam_sort). Only sort here if it
    // did not. No index and no samtools stats: these intermediate BAMs are merged / deduplicated next, and stats are
    // published for the deduplicated BAM only.
    //

    ch_bam = BWA_MEM.out.bam
    if ( !val_sort_bam ) {
        SAMTOOLS_SORT ( BWA_MEM.out.bam )
        ch_versions = ch_versions.mix(SAMTOOLS_SORT.out.versions)
        ch_bam = SAMTOOLS_SORT.out.bam
    }

    emit:
    bam_orig = BWA_MEM.out.bam   // channel: [ val(meta), path(bam) ]  as the aligner wrote it
    bam      = ch_bam                 // channel: [ val(meta), path(bam) ]  coordinate-sorted

    versions = ch_versions         // channel: [ path(versions.yml) ]
}
