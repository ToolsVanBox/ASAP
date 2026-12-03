# Callable-loci states of one sample from its gVCF.
# usage: bcftools query -f '%CHROM\t%POS0\t%END[\t%DP\t%MIN_DP]\n' sample.g.vcf.gz |
#        awk -v min_dp=5 -v max_dp=100 -v bed=s.bed -v summary=s.txt -v autosomal=s.autosomal.txt -f states.awk genome.fai n_regions.bed -
# State of a record (a reference block or a variant site), as in GATK 3 CallableLoci, from HaplotypeCaller's depth:
#   NO_COVERAGE         DP is 0 or missing; also every base without a record
#   LOW_COVERAGE        lowest depth (MIN_DP of a block, DP of a site) below min_dp
#   EXCESSIVE_COVERAGE  DP (the median of a block) of max_dp or more (>=, as in GATK 3)
#   CALLABLE            otherwise
#   REF_N               the reference base is N (overrides the above)
# POOR_MAPPING_QUALITY of GATK 3 cannot be derived: the gVCF depth counts only the reads HaplotypeCaller uses (MAPQ >= 20).
# Every base of every contig of the .fai gets exactly one state; a record that overlaps an earlier one (a deletion and the next block) is
# clipped to what is left. Autosomes are the contigs named by a number, with or without "chr".
BEGIN { FS = OFS = "\t"; i = 1; pos = 0; p = 1 }
FILENAME == ARGV[1] { contig[++nc] = $1; len[$1] = $2 + 0; idx[$1] = nc; next }
FILENAME == ARGV[2] { n = ++nn[$1]; ns[$1, n] = $2 + 0; ne[$1, n] = $3 + 0; next }
{
    c = $1
    if (!(c in idx)) fail("contig " c " of the gVCF is not in the reference index")
    if (idx[c] < i) fail("the gVCF's contigs are not in the order of the reference index (at " c ")")
    while (i < idx[c]) finish_contig()
    s = $2 + 0; e = $3 + 0
    if (s < pos) s = pos
    if (e > len[c]) e = len[c]
    if (s > pos) { emit(pos, s, "NO_COVERAGE"); pos = s }
    if (e > s) {
        low = ($5 == "." || $5 == "") ? $4 : $5
        if ($4 == "." || $4 + 0 == 0) st = "NO_COVERAGE"
        else if (low + 0 < min_dp) st = "LOW_COVERAGE"
        else if ($4 + 0 >= max_dp) st = "EXCESSIVE_COVERAGE"
        else st = "CALLABLE"
        emit(s, e, st); pos = e
    }
    records++
}
END {
    if (failed) exit 1
    if (!records) fail("no records read from the gVCF")
    while (i <= nc) finish_contig()
    printf "%30s %s\n", "state", "nBases" > summary
    k = split("REF_N CALLABLE NO_COVERAGE LOW_COVERAGE EXCESSIVE_COVERAGE", order, " ")
    for (j = 1; j <= k; j++) printf "%30s %.0f\n", order[j], tot[order[j]] > summary
    nonN = atot["CALLABLE"] + atot["NO_COVERAGE"] + atot["LOW_COVERAGE"] + atot["EXCESSIVE_COVERAGE"]
    print "State", "nBases", "Freq" > autosomal
    k = split("CALLABLE EXCESSIVE_COVERAGE LOW_COVERAGE NO_COVERAGE REF_N", order, " ")
    for (j = 1; j <= k; j++)
        printf "%s\t%.0f\t%.15g\n", order[j], atot[order[j]], (nonN ? atot[order[j]] / nonN : 0) > autosomal
}
function fail(msg) { print "ERROR: " msg > "/dev/stderr"; failed = 1; exit 1 }
function finish_contig(    c) {
    c = contig[i]
    if (pos < len[c]) emit(pos, len[c], "NO_COVERAGE")
    flush()
    i++; pos = 0; p = 1
}
# [a, b) of the current contig, split at the reference-N runs
function emit(a, b, st,    c, q, x) {
    c = contig[i]
    while (p <= nn[c] && ne[c, p] <= a) p++
    q = p
    while (a < b) {
        if (q <= nn[c] && ns[c, q] < b) {
            if (ns[c, q] > a) { add(a, ns[c, q], st); a = ns[c, q] }
            x = (ne[c, q] < b) ? ne[c, q] : b
            add(a, x, "REF_N"); a = x; q++
        } else { add(a, b, st); a = b }
    }
}
# count the bases and merge neighbouring intervals of the same state
function add(a, b, st) {
    if (b <= a) return
    tot[st] += b - a
    if (contig[i] ~ /^(chr)?[0-9]+$/) atot[st] += b - a
    if (st == run_st && a == run_e) { run_e = b; return }
    flush()
    run_c = contig[i]; run_s = a; run_e = b; run_st = st
}
function flush() {
    if (run_st != "") print run_c, run_s, run_e, run_st > bed
    run_st = ""
}
