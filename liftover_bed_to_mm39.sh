#!/usr/bin/env bash
#
# liftover_bed_to_mm39.sh - lift a BED file from mouse mm10 (GRCm38) to GRCm39 (mm39), for a stratification set of ASAP's mm39 genome.
# Made for the ENCODE blacklist v2 (mm10-blacklist.v2.bed.gz, Boyle lab), but works for any mm10 BED.
#
# What it does: UCSC liftOver with the mm10ToMm39 chain (mm10 chr1 -> mm39 chr1 ...), then the contigs are renamed to the reference's spelling
# (the Ensembl-style mm39 fasta: 1-19, X, Y, MT; chrM -> MT) and anything on a contig that is not in the .fai (chrUn, *_random ...) is dropped;
# the result is sorted (C locale, as the stratification stage needs), overlaps are merged, bgzipped and tabix-indexed.
# It prints only counts: regions in, lifted, unmapped, dropped, bases before and after.
#
# Needs: liftOver (UCSC kent tools, on PATH, or set LIFTOVER=...; the current UCSC binary needs glibc 2.34 - on an older system use the bioconda build, see below), bedtools, bgzip, tabix, awk. Download once (needs internet; do this where you have it):
#   chain:    https://hgdownload.soe.ucsc.edu/goldenPath/mm10/liftOver/mm10ToMm39.over.chain.gz
#   liftOver: https://hgdownload.soe.ucsc.edu/admin/exe/linux.x86_64/liftOver   (chmod +x)
#   blacklist: https://github.com/Boyle-Lab/Blacklist/blob/master/lists/mm10-blacklist.v2.bed.gz.   Use the file from the repository's lists/ folder.
#
# Usage (edit the CONFIG block or set the variables in the environment):
#   INPUT=mm10-blacklist.v2.bed.gz CHAIN=mm10ToMm39.over.chain.gz \
#   OUTPUT=gs://pmc-box-pip-resources/resources/mm39/stratifications/ENCODE_blacklist.bed.gz bash liftover_bed_to_mm39.sh
# Local paths or gs:// (via gcloud storage) for INPUT, FAI and OUTPUT (the .tbi is written next to OUTPUT).

#### CONFIG - edit before running ####
INPUT=${INPUT:-mm10-blacklist.v2.bed.gz}          # mm10 BED (chr-style contig names), plain or gzipped
CHAIN=${CHAIN:-mm10ToMm39.over.chain.gz}          # local file
FAI=${FAI:-gs://pmc-box-pip-resources/resources/mm39/Mus_musculus.GRCm39.dna.primary_assembly.fa.fai}
OUTPUT=${OUTPUT:-ENCODE_blacklist.bed.gz}         # local path or gs://
MIN_MATCH=${MIN_MATCH:-0.5}                       # liftOver -minMatch: fraction of bases that must remap (liftOver's own default is 0.95). 0.5 for the
                                                  # ENCODE mm10 blacklist v2: at 0.95, 75 big blocks (76 Mb of 239 Mb) did not lift; at 0.5 46 (53 Mb); at 0.1 41 (54 Mb)
UNMAPPED_OUT=${UNMAPPED_OUT:-}                  # optional: where to keep the regions liftOver could not map (local path), for inspection
LIFTOVER=${LIFTOVER:-liftOver}                    # the liftOver command; may be several words, e.g. "singularity exec /path/ucsc-liftover.sif liftOver"
#### end CONFIG ####

fail() { echo "FAILED: $*" >&2; exit 1; }
for t in ${LIFTOVER%% *} bedtools bgzip tabix awk; do command -v "$t" >/dev/null 2>&1 || fail "$t not found on PATH"; done
TMP=$(mktemp -d "${TMPDIR:-/tmp}/liftover.XXXXXX") || fail "cannot make a temp directory"
trap 'rm -rf "$TMP"' EXIT

fetch() {   # fetch <path-or-gs> <local file>
  case "$1" in
    gs://*) command -v gcloud >/dev/null 2>&1 || fail "gcloud not found (needed for $1)"
            gcloud storage cp "$1" "$2" >/dev/null || fail "could not copy $1" ;;
    *)      cp "$1" "$2" || fail "could not read $1" ;;
  esac
}
fetch "$INPUT" "$TMP/in"; fetch "$FAI" "$TMP/ref.fai"
[ -r "$CHAIN" ] || fail "cannot read the chain file $CHAIN"
[ -s "$TMP/in" ] && [ -s "$TMP/ref.fai" ] || fail "the input or the .fai is empty"

zcat -f "$TMP/in" | grep -v -e '^#' -e '^track' -e '^browser' | cut -f1-3 > "$TMP/mm10.bed"
N_IN=$(wc -l < "$TMP/mm10.bed" | tr -d ' ')
[ "$N_IN" -gt 0 ] || fail "no regions in $INPUT"
BASES_IN=$(awk 'BEGIN{FS=OFS="\t"}{s+=$3-$2}END{print s+0}' "$TMP/mm10.bed")
grep -q '^chr' "$TMP/mm10.bed" || fail "$INPUT does not use chr-style contig names (chr1 ...): the mm10ToMm39 chain needs them"

$LIFTOVER -minMatch="$MIN_MATCH" "$TMP/mm10.bed" "$CHAIN" "$TMP/lifted.bed" "$TMP/unmapped.bed" 2> "$TMP/liftover.err" \
  || { head -5 "$TMP/liftover.err" >&2; fail "liftOver failed (message above)"; }
N_LIFT=$(wc -l < "$TMP/lifted.bed" | tr -d ' ')
N_UNMAPPED=$(grep -vc '^#' "$TMP/unmapped.bed" || true)
BASES_UNMAPPED=$(grep -v '^#' "$TMP/unmapped.bed" | awk 'BEGIN{FS=OFS="\t"}{s+=$3-$2}END{print s+0}')
[ -n "$UNMAPPED_OUT" ] && cp "$TMP/unmapped.bed" "$UNMAPPED_OUT"

# contig names -> the reference's spelling; drop contigs the reference does not have
cut -f1 "$TMP/ref.fai" > "$TMP/contigs.txt"
awk 'BEGIN{FS=OFS="\t"} FILENAME==ARGV[1] { known[$1]=1; next }
  { c=$1; s=c; sub(/^chr/, "", s); if (s=="M") s="MT"
    if (c in known) out=c; else if (s in known) out=s; else { dropped++; next }
    $1=out; print }
  END { print dropped+0 > "/dev/stderr" }' "$TMP/contigs.txt" "$TMP/lifted.bed" 2> "$TMP/dropped.n" > "$TMP/renamed.bed"
N_DROPPED=$(cat "$TMP/dropped.n")
[ -s "$TMP/renamed.bed" ] || fail "no region left after renaming the contigs - is the .fai the mm39 reference?"

LC_ALL=C sort -k1,1 -k2,2n "$TMP/renamed.bed" | bedtools merge -i - > "$TMP/out.bed"
N_OUT=$(wc -l < "$TMP/out.bed" | tr -d ' ')
BASES_OUT=$(awk 'BEGIN{FS=OFS="\t"}{s+=$3-$2}END{print s+0}' "$TMP/out.bed")
bgzip -c "$TMP/out.bed" > "$TMP/out.bed.gz" && tabix -f -p bed "$TMP/out.bed.gz" || fail "bgzip / tabix failed"

echo "mm10 regions in            : $N_IN ($BASES_IN bases)"
echo "lifted to mm39             : $N_LIFT   (unmapped: $N_UNMAPPED regions, $BASES_UNMAPPED bases)"
echo "dropped (contig not in .fai): $N_DROPPED"
echo "written (merged)           : $N_OUT regions, $BASES_OUT bases"
case "$OUTPUT" in
  gs://*) gcloud storage cp "$TMP/out.bed.gz" "$OUTPUT" >/dev/null && gcloud storage cp "$TMP/out.bed.gz.tbi" "${OUTPUT}.tbi" >/dev/null || fail "could not write $OUTPUT" ;;
  *)      cp "$TMP/out.bed.gz" "$OUTPUT" && cp "$TMP/out.bed.gz.tbi" "${OUTPUT}.tbi" || fail "could not write $OUTPUT" ;;
esac
echo "wrote $OUTPUT (+ .tbi)"
