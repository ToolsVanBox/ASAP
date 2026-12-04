# The two callable-loci tables from the state BED of states.awk: bp per state over all contigs, and over the autosomes (contigs named by a
# number, with or without "chr") with Freq = share of the non-N bases.
# usage: awk -v summary=s.txt -v autosomal=s.autosomal.txt -f tables.awk s.callableloci.bed
BEGIN { FS = OFS = "\t" }
{
    if (!($1 in auto)) auto[$1] = ($1 ~ /^(chr)?[0-9]+$/)
    tot[$4] += $3 - $2
    if (auto[$1]) atot[$4] += $3 - $2
}
END {
    if (tot["CALLABLE"] + tot["LOW_COVERAGE"] + tot["EXCESSIVE_COVERAGE"] == 0) {
        print "ERROR: not one covered base: no records read from the gVCF?" > "/dev/stderr"; exit 1
    }
    printf "%30s %s\n", "state", "nBases" > summary
    k = split("REF_N CALLABLE NO_COVERAGE LOW_COVERAGE EXCESSIVE_COVERAGE", order, " ")
    for (j = 1; j <= k; j++) printf "%30s %.0f\n", order[j], tot[order[j]] > summary
    nonN = atot["CALLABLE"] + atot["NO_COVERAGE"] + atot["LOW_COVERAGE"] + atot["EXCESSIVE_COVERAGE"]
    print "State", "nBases", "Freq" > autosomal
    k = split("CALLABLE EXCESSIVE_COVERAGE LOW_COVERAGE NO_COVERAGE REF_N", order, " ")
    for (j = 1; j <= k; j++)
        printf "%s\t%.0f\t%.15g\n", order[j], atot[order[j]], (nonN ? atot[order[j]] / nonN : 0) > autosomal
}
