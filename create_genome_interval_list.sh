#!/usr/bin/env bash
#
# create_genome_interval_list.sh - build genome.interval_list (the whole-genome target list of ASAP Discovery: shards for BQSR and
# HaplotypeCaller are cut from it) from a reference's .dict and .fai. Works for any genome; made for GRCm39 (mm39).
#
# Output = the .dict header (@HD / @SQ lines, as GATK / Picard interval_lists need) followed by one interval per kept contig:
#   contig <TAB> 1 <TAB> length <TAB> + <TAB> contig
# Contigs are kept in .dict order. Default: the primary contigs only (1-22, X, Y, MT or, for mouse, 1-19, X, Y, MT), i.e. no
# unlocalized / unplaced scaffolds and no decoys, the same rule as the human list (25 contigs, 50 shards). Change CONTIG_REGEX to keep more.
#
# Run it where gcloud is logged in (or with local paths); nothing else is needed (awk, grep). Prints only contig counts and bases.
#   bash create_genome_interval_list.sh
# Edit the CONFIG block, or set the variables in the environment:
#   DICT         the reference .dict            (local path or gs://)
#   FAI          the reference .fai             (local path or gs://)
#   CONTIG_REGEX extended regex a contig NAME must match completely to be kept
#   OUTPUT       where to write the list        (local path or gs://)

#### CONFIG - edit before running ####
DICT=${DICT:-gs://pmc-box-pip-resources/resources/mm39/Mus_musculus.GRCm39.dna.primary_assembly.dict}
FAI=${FAI:-gs://pmc-box-pip-resources/resources/mm39/Mus_musculus.GRCm39.dna.primary_assembly.fa.fai}
CONTIG_REGEX=${CONTIG_REGEX:-'([0-9]+|X|Y|MT)'}      # human GRCh38 (UCSC style) would be 'chr([0-9]+|X|Y|M)'
OUTPUT=${OUTPUT:-genome.interval_list}                # e.g. gs://pmc-box-pip-resources/resources/mm39/genome.interval_list
#### end CONFIG ####

fail() { echo "FAILED: $*" >&2; exit 1; }

TMP=$(mktemp -d "${TMPDIR:-/tmp}/intervals.XXXXXX") || fail "cannot make a temp directory"
trap 'rm -rf "$TMP"' EXIT

fetch() {   # fetch <path-or-gs> <local file>
  case "$1" in
    gs://*) command -v gcloud >/dev/null 2>&1 || fail "gcloud not found (needed for $1)"
            gcloud storage cp "$1" "$2" >/dev/null || fail "could not copy $1" ;;
    *)      cp "$1" "$2" || fail "could not read $1" ;;
  esac
}

fetch "$DICT" "$TMP/ref.dict"
fetch "$FAI"  "$TMP/ref.fai"
[ -s "$TMP/ref.dict" ] || fail "$DICT is empty"
[ -s "$TMP/ref.fai" ]  || fail "$FAI is empty"

# the lengths come from the .dict (LN:), the order from the .dict; the .fai is used to check that both describe the same reference
awk -F'\t' -v re="^(${CONTIG_REGEX})\$" '
  FNR==NR { fai_len[$1] = $2; next }                       # .fai: name, length
  /^@SQ/  {
    name = ""; len = ""
    for (i = 2; i <= NF; i++) { if ($i ~ /^SN:/) name = substr($i, 4); if ($i ~ /^LN:/) len = substr($i, 4) }
    if (name == "" || len == "") { print "bad @SQ line: " $0 > "/dev/stderr"; bad = 1; next }
    if (!(name in fai_len)) { print "contig " name " is in the .dict but not in the .fai" > "/dev/stderr"; bad = 1 }
    else if (fai_len[name] != len) { print "contig " name ": length " len " in the .dict, " fai_len[name] " in the .fai" > "/dev/stderr"; bad = 1 }
    n_all++
    if (name ~ re) { printf "%s\t1\t%s\t+\t%s\n", name, len, name >> body; n_kept++; bases += len }
  }
  END {
    printf "%d contigs in the reference, %d kept, %.0f bases\n", n_all, n_kept, bases > "/dev/stderr"
    if (bad) exit 1
    if (n_kept == 0) { print "no contig matches CONTIG_REGEX" > "/dev/stderr"; exit 1 }
  }' body="$TMP/body.tsv" "$TMP/ref.fai" "$TMP/ref.dict" || fail "the .dict and .fai do not agree, or nothing was kept (see above)"

{ grep '^@' "$TMP/ref.dict"; cat "$TMP/body.tsv"; } > "$TMP/genome.interval_list"
KEPT=$(cut -f1 "$TMP/body.tsv" | tr '\n' ' ')
echo "kept contigs: $KEPT"

case "$OUTPUT" in
  gs://*) gcloud storage cp "$TMP/genome.interval_list" "$OUTPUT" >/dev/null || fail "could not write $OUTPUT" ;;
  *)      cp "$TMP/genome.interval_list" "$OUTPUT" || fail "could not write $OUTPUT" ;;
esac
echo "wrote $OUTPUT ($(grep -vc '^@' "$TMP/genome.interval_list") intervals)"
