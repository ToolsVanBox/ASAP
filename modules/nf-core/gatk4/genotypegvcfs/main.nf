process GATK4_GENOTYPEGVCFS {
    tag "$meta.id"
    label 'process_high'

    // conda "bioconda::gatk4=4.6.2.0"
    container "${workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container
        ? params.containers.gatk4
        : params.containers.gatk4_registry}"

    input:
    tuple val(meta), path(gvcf), path(gvcf_index), path(intervals), path(intervals_index)
    path  fasta
    path  fai
    path  dict
    path  dbsnp
    path  dbsnp_tbi

    output:
    tuple val(meta), path("*.vcf.gz"), emit: vcf
    tuple val(meta), path("*.tbi")   , emit: tbi
    path  "versions.yml"             , emit: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def args = task.ext.args ?: ''
    def prefix = task.ext.prefix ?: "${meta.id}"
    def is_genomicsdb = !( gvcf.name.endsWith(".vcf") || gvcf.name.endsWith(".vcf.gz") )
    // ASAP: ext.local_genomicsdb = true copies the GenomicsDB workspace into the task folder first. GATK queries it once per ~100 kb and opens its
    // files hundreds of times per query: slow when the workspace is a link to a mounted bucket. Only for small workspaces (Re-genotyping).
    def copy_genomicsdb = is_genomicsdb && task.ext.local_genomicsdb ? true : false
    def copy_command = copy_genomicsdb ? "cp -rL $gvcf local_genomicsdb" : ""
    def remove_copy_command = copy_genomicsdb ? "rm -rf local_genomicsdb" : ""
    def gvcf_command = is_genomicsdb ? "gendb://${copy_genomicsdb ? 'local_genomicsdb' : gvcf}" : "$gvcf"
    def dbsnp_command = dbsnp ? "--dbsnp $dbsnp" : ""
    def interval_command = intervals ? "--intervals $intervals" : ""
    // ASAP: ext.sort_output = true sorts the shard VCF in this task (GATK SortVcf, same image) instead of a separate sort task:
    // GenotypeGVCFs' per-shard output is not reliably coordinate-sorted, and MergeVcfs needs sorted input.
    def sort_output = task.ext.sort_output ? true : false
    def out_name = sort_output ? "${prefix}.unsorted.vcf.gz" : "${prefix}.vcf.gz"

    def avail_mem = 3072
    if (!task.memory) {
        log.info '[GATK GenotypeGVCFs] Available memory not known - defaulting to 3GB. Specify process memory requirements to change this.'
    } else {
        avail_mem = (task.memory.mega*0.8).intValue()
    }
    def sort_command = sort_output ? "gatk --java-options \"-Xmx${avail_mem}M -XX:-UsePerfData\" SortVcf --INPUT ${prefix}.unsorted.vcf.gz --OUTPUT ${prefix}.vcf.gz --CREATE_INDEX true --TMP_DIR . && rm ${prefix}.unsorted.vcf.gz ${prefix}.unsorted.vcf.gz.tbi" : ""
    """
    ${copy_command}

    gatk --java-options "-Xmx${avail_mem}M -XX:-UsePerfData" GenotypeGVCFs \\
        --variant $gvcf_command \\
        --output ${out_name} \\
        --reference $fasta \\
        $interval_command \\
        $dbsnp_command \\
        --tmp-dir . \\
        $args

    ${remove_copy_command}

    ${sort_command}

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        gatk4: \$(echo \$(gatk --version 2>&1) | sed 's/^.*(GATK) v//; s/ .*\$//')
    END_VERSIONS
    """

    stub:
    def prefix = task.ext.prefix ?: "${meta.id}"

    """
    touch ${prefix}.vcf.gz
    touch ${prefix}.vcf.gz.tbi

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        gatk4: \$(echo \$(gatk --version 2>&1) | sed 's/^.*(GATK) v//; s/ .*\$//')
    END_VERSIONS
    """
}
