//
// VCF SOMATIC FILTRATION SMURF
// SMuRF v5 on the whole run VCF in ONE task, with the BAMs of all samples (SMuRF runs the contigs in parallel itself).
// Until SMuRF 3.0.4 the VCF was cut into chunks of 5000 records (SnpSift split, one task each, every task staging all BAMs) and joined again.

include { SMURF } from '../../../modules/local/SMuRF/main.nf'

workflow VCF_GERMLINE_SHORT_VARIANT_SOMATIC_FILTRATION_SMURF {
  take:
    ch_vcf_tbi  // channel: [ meta, path(vcf), path(tbi) ]
    ch_bam_bai  // channel: [ meta, path(bam), path(bai) ]

  main:
    ch_versions = channel.empty()

    // '15x' / '30x' = a config inside the SMuRF image; anything else = the path of an own ini (checked at start-up in workflows/asap.nf)
    def setting = params.vcf_germline_short_variant_somatic_filtration.config.toString().trim()
    def preset = setting.toLowerCase() in [ '15x', '30x' ] ? setting.toLowerCase() : 'file'
    def own_config = preset == 'file' ? file( setting, checkIfExists: true ) : []
    def blacklist_files = ( params.genomes[params.genome].smurf_blacklist ?: [] ).collect{ f -> file( f, checkIfExists: true ) }

    // all BAMs of the run, and the names of the normals (sample_type normal) for -n
    ch_bams = ch_bam_bai
      .toList()
      .map{ rows ->
        def sorted = rows.sort{ row -> row[0].sample }
        [ sorted.collect{ row -> row[1] }, sorted.collect{ row -> row[2] },
          sorted.findAll{ row -> row[0].sample_type == 'normal' }.collect{ row -> row[0].sample }.unique() ]
      }

    ch_smurf = ch_vcf_tbi
      .combine( ch_bams )
      .map{ meta, vcf, tbi, bams, bais, normals -> [ meta + [ bulk_names: normals ], vcf, tbi, bams, bais ] }

    SMURF( ch_smurf, preset, own_config, blacklist_files )
    ch_versions = ch_versions.mix( SMURF.out.versions )

  emit:
    versions = ch_versions                                                    // channel: [ versions.yml ]
    filtered_vcf = SMURF.out.filtered_vcf.map{ meta, vcf, _tbi -> [ meta, vcf ] }   // channel: [ meta, filtered_vcf ]
    filtered_tbi = SMURF.out.filtered_vcf.map{ meta, _vcf, tbi -> [ meta, tbi ] }   // channel: [ meta, filtered_tbi ]
    vcf = SMURF.out.vcf.map{ meta, vcf, _tbi -> [ meta, vcf ] }                     // channel: [ meta, vcf ]
    tbi = SMURF.out.vcf.map{ meta, _vcf, tbi -> [ meta, tbi ] }                     // channel: [ meta, tbi ]
}
