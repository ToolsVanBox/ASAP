//
// BAM SOMATIC SHORT VARIANT DISCOVERY

// Include local subworkflows
include { BAM_SOMATIC_COPY_NUMBER_DISCOVERY_CONTROLFREEC } from '../../../subworkflows/local/bam_somatic_copy_number_discovery_controlfreec/main'

// Include nf-core modules

workflow BAM_SOMATIC_COPY_NUMBER_DISCOVERY {
  take:
    ch_bam_bai_normal  // channel: [ meta, path(normal_bam), path(normal_bai) ]
    ch_bam_bai_tumor // channel: [ meta,  path(tumor_bam), path(tumor_bai) ]
    ch_fasta // channel: [ val(meta), path(fasta) ]
  main:
    ch_versions = Channel.empty()

    def dbsnp = []
    def dbsnp_tbi = []

    params.genomes[params.genome].dbsnp.each { dbsnp_file ->
      def dbsnp_tbi_file = dbsnp_file+".tbi"
      def file_exists = file(dbsnp_file).exists()
      def tbi_exists = file(dbsnp_tbi_file).exists()
      if (! (file_exists | tbi_exists) ) {
        println ">>> WARNING: DBSNP file ${dbsnp_file} and/or ${dbsnp_tbi_file} does not exist and will not be included"
      }
      else {
        dbsnp.add( dbsnp_file )
        dbsnp_tbi.add( dbsnp_tbi_file )
      }
    }

    // NOTE: preserved as-is (item 19, behaviour-preserving) - this reads the GERMLINE tool
    // namespace, not SOMATIC, same as the pre-existing code. Currently harmless because both
    // list the same tool ("ControlFREEC") in tools.config, but flagged as a pre-existing bug
    // to fix separately (not in this phase) if the two ever diverge.
    def tool = params.bam_germline_copy_number_discovery.tool.toLowerCase()

    if ( tool == "controlfreec" ) {

      BAM_SOMATIC_COPY_NUMBER_DISCOVERY_CONTROLFREEC( ch_bam_bai_normal, ch_bam_bai_tumor, ch_fasta, dbsnp, dbsnp_tbi )
      ch_versions = ch_versions.mix( BAM_SOMATIC_COPY_NUMBER_DISCOVERY_CONTROLFREEC.out.versions )
    }

    else {
      println ("WARNING: Skip ${tool}, because it's not known as a bam somatic short variant discovery tool, this tool is not build in (yet).")
    }

  emit:
    versions = ch_versions // channel: [ versions.yml ]
}
