#!/bin/bash
# The mutation blacklist(s) as one BED of autosomal positions, named like the reference, sorted and merged. Read the way SMuRF reads them: tab
# separated, '#' lines skipped, only columns 1 (contig, with or without "chr") and 2 used; column 2 is the 0-based position in a file named
# *.bed and the 1-based position otherwise (VCF). One position per line, whatever column 3 says.
# usage: prepare_blacklist.sh reference.fai blacklist [blacklist ...] > blacklist.autosomal.bed
set -euo pipefail
fai=$1; shift
for f in "$@"; do
    case $f in
        *.gz) echo "ERROR: blacklist $f: give it uncompressed (.bed or .vcf)" >&2; exit 1 ;;
        *.bed) shift_pos=0 ;;
        *) shift_pos=1 ;;
    esac
    awk -v d=$shift_pos -v name="$f" 'BEGIN { FS = OFS = "\t" }
        function key(c) { c = tolower(c); sub(/^chr/, "", c); return c }
        FILENAME == ARGV[1] { if ($1 ~ /^(chr)?[0-9]+$/) ref[key($1)] = $1; next }
        /^#/ || NF < 2 { next }
        { k = key($1); if (k in ref) { p = $2 - d; printf "%s\t%d\t%d\n", ref[k], p, p + 1; n++ } }
        END { if (!n) { print "ERROR: no autosomal position of the reference found in blacklist " name > "/dev/stderr"; exit 1 } }' "$fai" "$f"
done | LC_ALL=C sort -k1,1 -k2,2n | bedtools merge -i -
