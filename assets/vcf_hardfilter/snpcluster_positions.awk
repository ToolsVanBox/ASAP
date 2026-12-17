# snpcluster_positions.awk - which SNP records would GATK VariantFiltration label SnpCluster (-cluster N -window W)?
# stdin (position-sorted): CHROM POS REF ALT   (bcftools query -f '%CHROM\t%POS\t%REF\t%ALT\n'; further columns are ignored)
# stdout: CHROM POS REF ALT of every flagged record.        -v N=3 -v W=10
# Rule = GATK VariantFiltration.areClusteredSNPs (GATK master source, read 2026-10-14):
#   the current record must be a SNP; V = all SNP records with start in [pos-W, pos+W] (already filtered or not); |V| must be >= N;
#   scan V from its first record: while V[first].pos <= pos and first+N-1 < |V|: if V[first+N-1].pos - V[first].pos < W -> flagged.
#   (The run of N SNPs need not contain the current record: a lone SNP next to a cluster is flagged too, exactly as GATK does.)
# A record is a SNP (htsjdk isSNP) when REF is one base and every ALT allele is one base, the spanning-deletion allele '*' included.
# A reference-only record (ALT '.', as in Re-genotyping with --include-non-variant-sites) is no variant and no SNP.
# bcftools %TYPE is not used: it calls 'C,*' SNP,OVERLAP. Checked on a whole-genome Discovery VCF: 0 differences to GATK
# (audit/tools/vf_equiv). Plain awk only (the bcftools container's awk is busybox).
BEGIN { FS = OFS = "\t"; if (N == "") N = 3; if (W == "") W = 10; n = 0; chrom = "" }
function flush(   i, lo, hi, first, p, cnt, ok) {
    lo = 1
    for (i = 1; i <= n; i++) {
        p = P[i]
        while (P[lo] < p - W) lo++
        hi = i
        while (hi < n && P[hi + 1] <= p + W) hi++
        cnt = hi - lo + 1
        if (cnt < N) continue
        ok = 0
        for (first = lo; first + N - 1 <= hi && P[first] <= p; first++) {
            if (P[first + N - 1] - P[first] < W) { ok = 1; break }
        }
        if (ok) print C, p, R[i], A[i]
    }
    n = 0
}
{
    if ($1 != chrom) { if (n) flush(); chrom = $1 }
    C = $1
    na = split($4, alt, ",")
    snp = 0
    if (length($3) == 1 && $4 != ".") snp = 1
    for (k = 1; k <= na && snp; k++) { if (length(alt[k]) != 1) snp = 0 }
    if (snp) { n++; P[n] = $2 + 0; R[n] = $3; A[n] = $4 }
}
END { if (n) flush() }
