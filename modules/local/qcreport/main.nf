process QCREPORT {
    // One PDF + TSV per run from the Picard metrics of all cells: PTATO's PTA_QC_report.R, byte-identical to PTATO_v2/bin/PTA_QC_report.R
    // (coverage curves, % of the genome >0X and >=5X, mean coverage, heterozygous SNP sensitivity, excluded bases, read counts, error rates).
    tag "$run_id"
    label 'process_single'

    // same image as PTATO's QC report (R with ggplot2, cowplot, scales)
    container "${ workflow.containerEngine == 'singularity' && !task.ext.singularity_pull_docker_container ?
        'docker://vanboxtelbioinformatics/' + params.containers.ptato_r :
        params.artifact_registry_path + '/' + params.containers.ptato_r }"

    input:
    tuple val(run_id), val(sample_ids), path(alignment_summary_metrics, stageAs: 'alignment/*'), path(wgs_metrics, stageAs: 'wgs/*')

    output:
    tuple val(run_id), path("${run_id}.qcreport.pdf"), path("${run_id}.qcreport.txt"), emit: report

    when:
    task.ext.when == null || task.ext.when

    script:
    // PTA_QC_report.R takes: samples, alignment files, wgs files (comma separated, same order), output pdf
    def samples   = sample_ids.join(',')
    def alignment = alignment_summary_metrics.collect{ it.toString() }.join(',')
    def wgs       = wgs_metrics.collect{ it.toString() }.join(',')
    """
    PTA_QC_report.R ${samples} ${alignment} ${wgs} ${run_id}.qcreport.pdf
    """

    stub:
    """
    touch ${run_id}.qcreport.pdf ${run_id}.qcreport.txt
    """
}
