// SMuRF v5 (pysam) on the whole run VCF in one task: SMuRF processes the contigs in parallel itself (-t), as in PTATO.
// Settings: one of the two configs inside the SMuRF image (config_15cov.ini: 15X PTA cells, the [SMuRF] values of PTATO's thresholds.ini;
// config_30cov.ini: 30X bulk / clonal expansions), or an own ini (read on top of config_30cov.ini, SMuRF's defaults).
// The blacklist comes from the genome resources (--blacklist, overrides the ini's HPC paths).
process SMURF {
  tag "$meta.id"
  label 'process_medium'

  container "${ workflow.containerEngine == 'singularity' && !task.ext.singularity_pull_docker_container ?
        'docker://vanboxtelbioinformatics/' + params.containers.smurf :
        params.artifact_registry_path + '/' + params.containers.smurf }"

  input:
    tuple val(meta), path(vcf), path(tbi), path(bams), path(bais)   // meta.bulk_names: the samples with sample_type normal
    val(preset)              // '15x', '30x' or 'file'
    path(own_config)         // the ini when preset == 'file', else []
    path(blacklist_files)    // genomes.<genome>.smurf_blacklist; [] = the ini's own blacklist line

  output:
    tuple val(meta), path("*.SMuRF.vcf.gz"), path("*.SMuRF.vcf.gz.tbi"),                   emit: vcf
    tuple val(meta), path("*.SMuRF.filtered.vcf.gz"), path("*.SMuRF.filtered.vcf.gz.tbi"), emit: filtered_vcf
    tuple val(meta), path("per_sample/*.SMuRF.filtered.vcf.gz"), path("per_sample/*.SMuRF.filtered.vcf.gz.tbi"), emit: per_sample, optional: true
    tuple val(meta), path("*.SMuRF.vafplot.pdf"), path("*.SMuRF_config.ini"),              emit: qc, optional: true
    path "versions.yml",                                                                   emit: versions

  when:
    task.ext.when == null || task.ext.when

  script:
    // SMuRF names its outputs after the input file
    def prefix = vcf.name.replaceAll(/\.vcf\.gz$/, '')
    def smurf_dir  = task.ext.smurf_dir ?: '/smurf'   // where the image keeps SMuRF.py and the configs (tests point it elsewhere)
    def config     = preset == 'file' ? own_config : "${smurf_dir}/config_${preset.replace('x', '')}cov.ini"
    def bam_args   = bams.collect{ f -> "-b ${f}" }.join(' ')
    def normal_args = ( meta.bulk_names ?: [] ).collect{ n -> "-n ${n}" }.join(' ')
    def blacklist  = blacklist_files ? "--blacklist ${[ blacklist_files ].flatten().join(',')}" : ''
    def split      = params.vcf_germline_short_variant_somatic_filtration.split_samples != false ? '--split_samples' : ''
    """
    python ${smurf_dir}/SMuRF.py \\
        -i ${vcf} \\
        ${bam_args} \\
        ${normal_args} \\
        -t ${task.cpus} \\
        -c ${config} \\
        ${blacklist} \\
        ${split}

    # the filtered VCFs are written uncompressed: bgzip + tabix them (pysam, in the image)
    python -c 'import glob, pysam; [ pysam.tabix_index(f, preset="vcf", force=True) for f in glob.glob("${prefix}.SMuRF.filtered.vcf") + glob.glob("${prefix}_*.SMuRF.filtered.vcf") ]'
    if ls ${prefix}_*.SMuRF.filtered.vcf.gz > /dev/null 2>&1; then mkdir per_sample && mv ${prefix}_*.SMuRF.filtered.vcf.gz* per_sample/; fi
    if [ -f SMuRF_config.ini ]; then mv SMuRF_config.ini ${prefix}.SMuRF_config.ini; fi

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        SMuRF: \$(python ${smurf_dir}/SMuRF.py --version 2>&1)
    END_VERSIONS
    """

  stub:
    def prefix = vcf.name.replaceAll(/\.vcf\.gz$/, '')
    """
    touch ${prefix}.SMuRF.vcf.gz ${prefix}.SMuRF.vcf.gz.tbi ${prefix}.SMuRF.filtered.vcf.gz ${prefix}.SMuRF.filtered.vcf.gz.tbi versions.yml
    """
}
