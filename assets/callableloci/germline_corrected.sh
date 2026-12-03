#!/bin/bash
# Autosomal callable table of a cell, corrected for what a somatic call also needs. A cell-CALLABLE base is
#   GERMLINE_NOT_CALLABLE  if it is not CALLABLE in the germline control,
#   BLACKLISTED            else if it is on the mutation blacklist,
#   CALLABLE               otherwise.
# The other states are those of the cell. Freq = share of the non-N autosomal bases, as in the uncorrected table.
# usage: germline_corrected.sh cell.callableloci.bed.gz control.callableloci.bed.gz [blacklist.autosomal.bed] > table.txt
# The state BEDs are those of states.awk; the blacklist is the output of prepare_blacklist.sh. bedtools streams the sorted files.
set -euo pipefail
cell=$1; control=$2; blacklist=${3:-}
export LC_ALL=C
autosomal_callable() { gzip -dc "$1" | awk 'BEGIN { FS = OFS = "\t" } $1 ~ /^(chr)?[0-9]+$/ && $4 == "CALLABLE" { print $1, $2, $3 }' | sort -k1,1 -k2,2n; }
bp() { awk -F'\t' '{ n += $3 - $2 } END { printf "%.0f\n", n }' "$@"; }

autosomal_callable "$cell" > cell.callable.tmp.bed
autosomal_callable "$control" > control.callable.tmp.bed
: > shared.tmp.bed
if [ -s cell.callable.tmp.bed ] && [ -s control.callable.tmp.bed ]; then
    bedtools intersect -sorted -a cell.callable.tmp.bed -b control.callable.tmp.bed > shared.tmp.bed
fi
blacklisted=0
if [ -n "$blacklist" ] && [ -s shared.tmp.bed ]; then
    blacklisted=$(bedtools intersect -sorted -a shared.tmp.bed -b "$blacklist" | bp)
fi
gzip -dc "$cell" | awk -v shared="$(bp shared.tmp.bed)" -v black="$blacklisted" 'BEGIN { FS = OFS = "\t" }
    $1 ~ /^(chr)?[0-9]+$/ { tot[$4] += $3 - $2; records++ }
    END {
        if (!records) { print "ERROR: no autosomal records in the callable BED of the cell" > "/dev/stderr"; exit 1 }
        tot["GERMLINE_NOT_CALLABLE"] = tot["CALLABLE"] - shared
        tot["BLACKLISTED"] = black
        tot["CALLABLE"] = shared - black
        nonN = tot["CALLABLE"] + tot["GERMLINE_NOT_CALLABLE"] + tot["BLACKLISTED"] + tot["NO_COVERAGE"] + tot["LOW_COVERAGE"] + tot["EXCESSIVE_COVERAGE"]
        print "State", "nBases", "Freq"
        k = split("CALLABLE GERMLINE_NOT_CALLABLE BLACKLISTED EXCESSIVE_COVERAGE LOW_COVERAGE NO_COVERAGE REF_N", order, " ")
        for (j = 1; j <= k; j++) printf "%s\t%.0f\t%.15g\n", order[j], tot[order[j]], (nonN ? tot[order[j]] / nonN : 0)
    }'
rm cell.callable.tmp.bed control.callable.tmp.bed shared.tmp.bed
