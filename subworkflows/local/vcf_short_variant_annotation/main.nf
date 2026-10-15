//
// VCF VARIANT ANNOTATION

// Include nf-core subworkflows
include { VCF_ANNOTATE_SNPEFF } from '../../../subworkflows/nf-core/vcf_annotate_snpeff/main'

// Include nf-core modules
include { ENSEMBLVEP_VEP } from '../../../modules/nf-core/ensemblvep/vep/main'

// Include local modules
include { VCF_SPLIT_FOR_VEP } from '../../../modules/local/vep_chunks/split/main'
include { BCFTOOLS_CONCAT_VEP } from '../../../modules/local/vep_chunks/concat/main'

workflow VCF_SHORT_VARIANT_ANNOTATION {
  take:
    ch_vcf  // channel: [ meta, path(vcf) ]
    ch_fasta // channel: [ meta, path(fasta) ]
  main:
    ch_versions = Channel.empty()
    ch_annotated_vcf_tbi = Channel.empty()

    def tool = params.vcf_short_variant_annotation.tool.toLowerCase()
    def genome_resources = params.genomes[params.genome]

    // Germline VCFs are named after the file they come from (<run>.vqsr.hardfiltered.vcf.gz -> id <run>.vqsr.hardfiltered), so
    // the annotated file's name keeps the list of stages applied so far (<run>.vqsr.hardfiltered.vep.vcf.gz), and so do the
    // SMuRF files made from it. Somatic VCFs keep their id.
    ch_vcf_named = ch_vcf.map{ meta, vcf ->
      meta.calling_type == 'germline' ? [ meta + [ id: vcf.name.replaceFirst(/\.vcf\.gz$/, '') ], vcf ] : [ meta, vcf ]
    }

    if ( tool == "snpeff" ) {
      // only read when SnpEff is the tool (a genome without a SnpEff resource, e.g. mm39, does not have to define these keys)
      def snpeff_db = genome_resources.snpeff_db
      def snpeff_cache = file( genome_resources.snpeff_cache, checkIfExists: true )
      def ch_snpeff_cache = Channel.value( snpeff_cache )
        .map{ cache -> [ [ id:'snpeff_cache' ], cache ] }

      ch_snpeff_vcf = ch_vcf_named.map{ meta, vcf ->
        meta = meta + [ann: "snpeff" ]
        meta.id = meta.id+".snpeff"
        [ meta, vcf ]
      }
      VCF_ANNOTATE_SNPEFF( ch_snpeff_vcf, snpeff_db, ch_snpeff_cache )
      ch_versions = ch_versions.mix( VCF_ANNOTATE_SNPEFF.out.versions )
      ch_annotated_vcf_tbi = ch_annotated_vcf_tbi.mix( VCF_ANNOTATE_SNPEFF.out.vcf_tbi )
    }

    else if ( tool == "vep" ) {
      def vep_species = genome_resources.vep_species
      def vep_assembly = genome_resources.vep_assembly ?: params.genome   // VEP --assembly; defaults to the genome name (GRCh38)
      def vep_cache_version = genome_resources.vep_cache_version
      def vep_cache_dir = file( genome_resources.vep_cache_dir, checkIfExists: true )
      def ch_vep_cache_dir = Channel.value( vep_cache_dir )
        .map{ vep_cache -> [ [ id:'vep_cache_dir' ], vep_cache ] }

      // VEP is slow (every transcript of every record), so the VCF is cut into vep_chunks consecutive chunks, the chunks are
      // annotated in parallel and then concatenated again in the original order. The chunks are plain VCFs (also avoids VEP's
      // broken-pipe error on gzipped input). A small VCF gets fewer chunks (vep_min_chunk_records per chunk at least).
      def n_chunks = params.vcf_short_variant_annotation.vep_chunks
      def min_records = params.vcf_short_variant_annotation.vep_min_chunk_records
      VCF_SPLIT_FOR_VEP( ch_vcf_named, n_chunks, min_records )
      ch_versions = ch_versions.mix( VCF_SPLIT_FOR_VEP.out.versions )

      ch_vep_chunks = VCF_SPLIT_FOR_VEP.out.chunks.flatMap{ item ->
        def meta = item[0]
        def files = ( item[1] instanceof List ? item[1] : [ item[1] ] ).sort{ f -> f.name }
        files.withIndex().collect{ f, i ->
          def chunk_id = String.format( '%02d', i + 1 )
          [ meta + [ ann: "vep", base_id: meta.id + ".vep", chunk: i + 1, n_chunks: files.size(), id: meta.id + ".vep.chunk" + chunk_id ], f, [] ]
        }
      }
      ch_vep_cache = ch_vep_cache_dir.map{ meta, cache_dir -> cache_dir }
      ch_plugin_files = Channel.value( files("${genome_resources.vep_cache_dir}/*") )

      ENSEMBLVEP_VEP( ch_vep_chunks, vep_assembly, vep_species, vep_cache_version, ch_vep_cache, ch_fasta, ch_plugin_files )
      ch_versions = ch_versions.mix( ENSEMBLVEP_VEP.out.versions )

      // all chunks of one VCF together (groupKey knows how many to wait for), in chunk order
      ch_vep_grouped = ENSEMBLVEP_VEP.out.vcf
        .map{ item -> [ groupKey( item[0].base_id, item[0].n_chunks ), item[0], item[1] ] }
        .groupTuple()
        .map{ item ->
          def pairs = [ item[1], item[2] ].transpose().sort{ p -> p[0].chunk }
          def meta = pairs[0][0].findAll{ k, _v -> !( k in [ 'chunk', 'n_chunks', 'base_id' ] ) } + [ id: pairs[0][0].base_id ]
          [ meta, pairs.collect{ p -> p[1] } ]
        }
      BCFTOOLS_CONCAT_VEP( ch_vep_grouped )
      ch_versions = ch_versions.mix( BCFTOOLS_CONCAT_VEP.out.versions )
      ch_annotated_vcf_tbi = ch_annotated_vcf_tbi.mix( BCFTOOLS_CONCAT_VEP.out.vcf_tbi )
    }

    else {
      println ("WARNING: Skip ${tool}, because it's not known as a vcf variant annotation tool, this tool is not build in (yet).")
    }

  emit:
    versions = ch_versions // channel: [ versions.yml ]
    vcf_tbi = ch_annotated_vcf_tbi // channel: [ meta, vcf, tbi ]
}
