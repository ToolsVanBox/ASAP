#!/bin/bash
# Callable-loci BED and tables of one sample from its gVCF, with the contigs processed in parallel.
# usage: states.sh sample.g.vcf.gz reference.fai n_regions.bed prefix min_dp max_dp cpus      (the gVCF needs its index)
# Writes <prefix>.callableloci.bed, <prefix>.callableloci.txt and <prefix>.callableloci.autosomal.txt. states.awk and tables.awk are
# expected next to this script. Contigs of 20 Mb or more are one group each; runs of smaller contigs share one. The groups are spread over
# `cpus` workers by length, and their BEDs are joined in the order of the .fai, so the output does not depend on `cpus`.
set -euo pipefail
gvcf=$1; fai=$2; n_regions=$3; prefix=$4; min_dp=$5; max_dp=$6; cpus=$7
here=$(dirname "$0")
tmp=callable_tmp
rm -rf $tmp; mkdir $tmp

# one .fai per group (group_0001.fai ...) and its length
awk -F'\t' -v dir=$tmp 'BEGIN { OFS = "\t" }
    { big = ($2 >= 20000000)
      if (NR == 1 || big || prev_big) { if (n) print name, size[n] > (dir "/sizes"); n++; name = sprintf("group_%04d", n) }
      print > (dir "/" name ".fai"); size[n] += $2; prev_big = big }
    END { print name, size[n] > (dir "/sizes") }' "$fai"

# longest group first, each to the worker with the least to do so far
sort -k2,2nr $tmp/sizes | awk -v w="$cpus" -v dir=$tmp '{ best = 1; for (k = 2; k <= w; k++) if (load[k] < load[best]) best = k
    load[best] += $2; print $1 > (dir "/worker_" best) }'

one_group() {
    local g=$tmp/$1
    awk -F'\t' 'BEGIN { OFS = "\t" } { print $1, 0, $2 }' $g.fai > $g.regions.bed
    bcftools query -R $g.regions.bed -f '%CHROM\t%POS0\t%END[\t%DP\t%MIN_DP]\n' "$gvcf" \
        | awk -v min_dp="$min_dp" -v max_dp="$max_dp" -v bed=$g.states.bed -f "$here/states.awk" $g.fai "$n_regions" -
}

pids=()
for list in $tmp/worker_*; do
    ( set -e; while read -r group; do one_group "$group"; done < "$list" ) &
    pids+=($!)
done
failed=0
for pid in "${pids[@]}"; do wait "$pid" || failed=1; done
[ $failed = 0 ] || { echo "ERROR: callable-loci states failed for at least one group of contigs" >&2; exit 1; }

cat $tmp/group_*.states.bed > "$prefix.callableloci.bed"
awk -v summary="$prefix.callableloci.txt" -v autosomal="$prefix.callableloci.autosomal.txt" -f "$here/tables.awk" "$prefix.callableloci.bed"
rm -rf $tmp
