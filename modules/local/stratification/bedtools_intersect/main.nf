process BEDTOOLS_INTERSECT_STRATIFICATION {
    // Which region sets does each site overlap? One sorted sweep (`bedtools intersect -sorted`) of the sites against all sets
    // together, then the labels of each site are collected, in the order of `labels` (= params.genomes.<genome>.stratification_sets),
    // into one row per site: CHROM, POS, REF, ALT, comma-joined labels. Sites in no set have no row.
    // (`bedtools annotate` was tried first and abandoned: it slows down non-linearly with the number of sites - 20,000 sites took
    // 155 s of work, so 5 M sites would take hours; the sorted sweep takes seconds.)
    // `labels` and `sets` come in the same order. Stops if a set shares no contig name with the VCF header (typically chr1 vs 1),
    // because that would annotate nothing, silently. Plain POSIX tools only (the bioconda images are busybox based).
    tag "$meta.id"
    label 'process_low'

    container "${ workflow.containerEngine == 'singularity' && !task.ext.singularity_pull_docker_container ?
        'https://depot.galaxyproject.org/singularity/' + params.containers.bedtools :
        'biocontainers/' + params.containers.bedtools }"

    input:
    tuple val(meta), path(sites), path(contigs)
    tuple val(labels), path(sets)

    output:
    tuple val(meta), path("*.keys.tsv.gz"), emit: keys
    path "versions.yml"                   , emit: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def prefix = task.ext.prefix ?: "${meta.id}"
    def set_files = sets instanceof List ? sets : [ sets ]
    def label_list = labels instanceof List ? labels : [ labels ]
    if ( set_files.size() != label_list.size() ) {
        error "BEDTOOLS_INTERSECT_STRATIFICATION: ${label_list.size()} labels but ${set_files.size()} set files"
    }
    def checks = [ label_list, set_files ].transpose().collect { label, f ->
        "n=\$(zcat -f ${f} | cut -f1 | uniq | sort -u | comm -12 - contigs_sorted.txt | wc -l); " +
        "if [ \"\$n\" -eq 0 ]; then echo \"ERROR: stratification set ${label} (${f}) shares no contig name with the VCF. VCF contigs e.g. \$(head -3 contigs_sorted.txt | tr '\\n' ' '); set contigs e.g. \$(zcat -f ${f} | cut -f1 | uniq | head -3 | tr '\\n' ' ')\" >&2; exit 1; fi"
    }.join('\n    ')
    def combine = [ label_list, set_files ].transpose().collect { label, f ->
        "zcat -f ${f} | cut -f1-3 | awk -v l=${label} 'BEGIN{FS=OFS=\"\\t\"}{ print \$1, \$2, \$3, l }'"
    }.join('\n        ')
    """
    export LC_ALL=C
    sort -u $contigs > contigs_sorted.txt
    $checks

    # all sets in one file, label in column 4; sites and sets sorted in the same (C-locale) order, as -sorted requires
    {
        $combine
    } | sort -k1,1 -k2,2n > sets_combined.bed
    zcat $sites | sort -k1,1 -k2,2n > sites_sorted.bed

    # sites: CHROM, start, end, POS, REF, ALT; the overlapping set follows as CHROM, start, end, label
    bedtools intersect -a sites_sorted.bed -b sets_combined.bed -sorted -wa -wb \\
        | awk -v labels="${label_list.join(',')}" 'BEGIN{FS=OFS="\\t"; n = split(labels, name, ","); for (i = 1; i <= n; i++) idx[name[i]] = i; key = ""}
            function flush(   i, out) { if (key == "") return; out = ""
                for (i = 1; i <= n; i++) if (i in seen) out = out (out == "" ? "" : ",") name[i]
                print chrom, pos, ref, alt, out; for (i in seen) delete seen[i] }
            { k = \$1 FS \$2 FS \$3 FS \$4 FS \$5 FS \$6
              if (k != key) { flush(); key = k; chrom = \$1; pos = \$4; ref = \$5; alt = \$6 }
              seen[idx[\$10]] = 1 }
            END { flush() }' \\
        | gzip > ${prefix}.keys.tsv.gz

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        bedtools: \$(bedtools --version | sed 's/^.*bedtools v//')
    END_VERSIONS
    """

    stub:
    def prefix = task.ext.prefix ?: "${meta.id}"
    """
    echo | gzip > ${prefix}.keys.tsv.gz

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        bedtools: stub
    END_VERSIONS
    """
}
