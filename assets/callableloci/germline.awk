# Autosomal callable table of a cell, corrected for the germline control: a base counts as CALLABLE only if it is CALLABLE in the cell AND in
# the control (a somatic call needs both). Cell-CALLABLE bases that are not callable in the control become GERMLINE_NOT_CALLABLE; the other
# states stay those of the cell. Freq = share of the non-N autosomal bases, as in the uncorrected table.
# usage: awk -f germline.awk control.callableloci.bed cell.callableloci.bed > cell.callableloci.autosomal.germline.corrected.txt
# Both BEDs are those of states.awk: sorted, without overlaps, the same reference.
BEGIN { FS = OFS = "\t" }
$1 !~ /^(chr)?[0-9]+$/ { next }
FILENAME == ARGV[1] {
    if ($4 == "CALLABLE") { n = ++cnt[$1]; from[$1, n] = $2 + 0; to[$1, n] = $3 + 0 }
    next
}
{
    records++
    a = $2 + 0; b = $3 + 0
    if ($4 != "CALLABLE") { tot[$4] += b - a; next }
    if ($1 != c) { c = $1; p = 1 }
    while (p <= cnt[c] && to[c, p] <= a) p++
    shared = 0
    for (q = p; q <= cnt[c] && from[c, q] < b; q++)
        shared += (to[c, q] < b ? to[c, q] : b) - (from[c, q] > a ? from[c, q] : a)
    tot["CALLABLE"] += shared
    tot["GERMLINE_NOT_CALLABLE"] += b - a - shared
}
END {
    if (!records) { print "ERROR: no autosomal records in the cell's callable BED" > "/dev/stderr"; exit 1 }
    nonN = tot["CALLABLE"] + tot["GERMLINE_NOT_CALLABLE"] + tot["NO_COVERAGE"] + tot["LOW_COVERAGE"] + tot["EXCESSIVE_COVERAGE"]
    print "State", "nBases", "Freq"
    k = split("CALLABLE GERMLINE_NOT_CALLABLE EXCESSIVE_COVERAGE LOW_COVERAGE NO_COVERAGE REF_N", order, " ")
    for (j = 1; j <= k; j++) printf "%s\t%.0f\t%.15g\n", order[j], tot[order[j]], (nonN ? tot[order[j]] / nonN : 0)
}
