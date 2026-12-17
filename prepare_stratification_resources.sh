#!/bin/bash
#
# prepare_stratification_resources.sh - build the resource files for the VCF_STRATIFICATION_ANNOTATION
# module (INFO/STRATIFICATION and INFO/GIAB_GC_BIN) from the GATK / ENCODE / GIAB / GEM source files.
# Run once; copy the output directory to <resource_dir>/stratifications/ on the HPC and in the GCS bucket.
#
# Copy this script and edit the CONFIG block below before running (or pass the variables in the
# environment), so the run stays documented alongside the copy that produced it.
#
# What it does:
#   1. Renames the contigs of every input to the naming of the reference (FAI), whatever the source
#      style: chr1 <-> 1, chrM <-> MT, taken from the FAI itself. Lines on contigs that are not in the FAI
#      are dropped and counted (printed per file).
#   2. Sorts + bgzips each region set to <label>.bed.gz (the label is the name that ends up in
#      INFO/STRATIFICATION; the file name equals the label, so nothing has to be looked up).
#   3. Inverts the GATK calling regions (interval_list -> BED, then complement against the FAI) -> GATK_excluded.bed.gz.
#   4. Combines the fine GC bins into one 4-column BED (chrom, start, end, bin label) + tabix index -> GIAB_GC_bins.bed.gz.
#      The slop50 bins overlap at their boundaries; the overlaps are cut at the midpoint so every base has one bin.
#   5. Writes stratifications_manifest.tsv (label, file, source, records, bases, md5) and
#      stratifications_config_snippet.txt (the lines to paste into configs/genomic_resources.config).
#
# Needs bedtools, bgzip and tabix (htslib) on PATH. Local paths only.

set -eo pipefail
# (not `set -u`: bash 3.2, the macOS default, treats a declared-but-empty array as unset under nounset.)

#### CONFIG - edit before running (or set in the environment) ####

# Reference .fai: defines the contig names and lengths of the output. Required.
FAI="${FAI:-}"

# Directory holding the source files (GATK/, ENCODE/, GIAB/ below it). Required.
SRC_DIR="~/Variant_calling_workflow/genomic_resources/GATK_ENCODE_GIAB_stratifications/"

# Output directory (created). Required.
OUTPUT_DIR="~/Variant_calling_workflow/genomic_resources/GATK_ENCODE_GIAB_stratifications/stratifications_ASAP/"

# Source files, relative to SRC_DIR.
GATK_CALLING_REGIONS="${GATK_CALLING_REGIONS:-GATK/hg38_v0_wgs_calling_regions.hg38.handcurated.noCentromeres.noTelomeres.interval_list}"
GC_DIR="${GC_DIR:-GIAB/GC_content}"    # the 12 fine GC bins: GRCh38_gc<range>_slop50.bed.gz (the redundant coarse ones live in misc/)

# Region sets: "<label>|<source file relative to SRC_DIR>". The label is what appears in INFO/STRATIFICATION
# and is the output file name. The GATK set is added separately (inverted calling regions).
SETS=(
  "ENCODE_blacklist|ENCODE/ENCODE-hg38-blacklist.v2.bed.gz"
  "GIAB_segdups|GIAB/GRCh38_segdups.bed.gz"
  "GEM_lowmappability_150bp|GIAB/GEM_hg38_nonunique_l150_m2_e1.bed.gz"
  "GIAB_MHC|GIAB/GRCh38_MHC.bed.gz"
  "GIAB_AllTandemRepeatsandHomopolymers_slop5|GIAB/GRCh38_AllTandemRepeatsandHomopolymers_slop5.bed.gz"
  "GIAB_satellites_slop5|GIAB/GRCh38_satellites_slop5.bed.gz"
  "GIAB_AllTandemRepeats|GIAB/GRCh38_AllTandemRepeats.bed.gz"
  "GIAB_chrX_PAR|GIAB/GRCh38_chrX_PAR.bed.gz"
  "GIAB_chrY_PAR|GIAB/GRCh38_chrY_PAR.bed.gz"
  "GIAB_chrX_ampliconic|GIAB/GRCh38_chrX_ampliconic.bed.gz"
  "GIAB_chrY_ampliconic|GIAB/GRCh38_chrY_ampliconic.bed.gz"
)

#### END CONFIG ####

if [[ -z "${FAI}" || -z "${SRC_DIR}" || -z "${OUTPUT_DIR}" ]]; then
    echo "Set FAI, SRC_DIR and OUTPUT_DIR (CONFIG block or environment) before running $0" >&2
    exit 1
fi
for tool in bedtools bgzip tabix; do
    command -v "${tool}" >/dev/null 2>&1 || { echo "${tool} not found on PATH" >&2; exit 1; }
done
[[ -s "${FAI}" ]] || { echo "FAI not found or empty: ${FAI}" >&2; exit 1; }
SRC_DIR="${SRC_DIR%/}"; OUTPUT_DIR="${OUTPUT_DIR%/}"
mkdir -p "${OUTPUT_DIR}"
TMP=$(mktemp -d "${TMPDIR:-/tmp}/strat_resources.XXXXXX")
trap 'rm -rf "${TMP}"' EXIT

# Genome file (contig, length) from the FAI; the contig list drives the renaming.
cut -f1,2 "${FAI}" > "${TMP}/genome.txt"

# rename_contigs: stdin = BED-like lines (any number of columns, tab-separated), stdout = same with the
# contig renamed to the FAI's spelling; lines on unknown contigs go to ${TMP}/dropped (one per line).
# Candidates tried in order: as is, without "chr", with "chr", M <-> MT.
rename_contigs() {
    awk -v genome="${TMP}/genome.txt" -v dropped="${TMP}/dropped" 'BEGIN{FS=OFS="\t"
        while ((getline line < genome) > 0) { split(line, g, "\t"); known[g[1]] = 1 } }
    { c = $1; out = ""
      if (c in known) out = c
      else {
        s = c; sub(/^chr/, "", s)
        if (s in known) out = s
        else if (("chr" s) in known) out = "chr" s
        else if (s == "M" && ("MT" in known)) out = "MT"
        else if (s == "M" && ("chrM" in known)) out = "chrM"
        else if (s == "MT" && ("chrM" in known)) out = "chrM"
        else if (s == "MT" && ("M" in known)) out = "M"
      }
      if (out == "") { print c >> dropped; next }
      $1 = out; print }'
}

MANIFEST="${OUTPUT_DIR}/stratifications_manifest.tsv"
SNIPPET="${OUTPUT_DIR}/stratifications_config_snippet.txt"
printf 'label\tfile\tsource\trecords\tbases\tmd5\n' > "${MANIFEST}"

md5_of() { if command -v md5sum >/dev/null 2>&1; then md5sum "$1" | cut -d' ' -f1; else md5 -q "$1"; fi; }

# finish_set LABEL SOURCE SORTED_BED: bgzip to <label>.bed.gz, tabix, manifest row
finish_set() {
    local label="$1" source="$2" bed="$3" out="${OUTPUT_DIR}/${1}.bed.gz"
    bgzip -c "${bed}" > "${out}"
    tabix -f -p bed "${out}"
    local records bases
    records=$(wc -l < "${bed}" | tr -d ' ')
    bases=$(bedtools merge -i "${bed}" | awk 'BEGIN{s=0}{s+=$3-$2}END{print s}')
    printf '%s\t%s\t%s\t%s\t%s\t%s\n' "${label}" "${label}.bed.gz" "${source}" "${records}" "${bases}" "$(md5_of "${out}")" >> "${MANIFEST}"
    echo "  ${label}: ${records} records, ${bases} bases"
}

report_dropped() {
    if [[ -s "${TMP}/dropped" ]]; then
        echo "    dropped $(wc -l < "${TMP}/dropped" | tr -d ' ') lines on contigs not in the FAI (e.g. $(sort -u "${TMP}/dropped" | head -3 | tr '\n' ' '))"
    fi
    : > "${TMP}/dropped"
}
: > "${TMP}/dropped"

echo "== Region sets"
for entry in "${SETS[@]}"; do
    label="${entry%%|*}"; src="${SRC_DIR}/${entry#*|}"
    [[ -s "${src}" ]] || { echo "missing source file for ${label}: ${src}" >&2; exit 1; }
    zcat -f "${src}" | grep -v -e '^#' -e '^track' -e '^browser' | cut -f1-3 | rename_contigs | sort -k1,1 -k2,2n > "${TMP}/${label}.bed" || true
    [[ -s "${TMP}/${label}.bed" ]] || { echo "${label}: no records left after renaming contigs - is ${FAI} the right reference?" >&2; exit 1; }
    report_dropped
    finish_set "${label}" "${entry#*|}" "${TMP}/${label}.bed"
done

echo "== GATK_excluded (inverted calling regions)"
gatk="${SRC_DIR}/${GATK_CALLING_REGIONS}"
[[ -s "${gatk}" ]] || { echo "missing GATK calling regions: ${gatk}" >&2; exit 1; }
# interval_list: '@' header lines, then contig start end strand name; 1-based inclusive -> BED start - 1
grep -v '^@' "${gatk}" | awk 'BEGIN{FS=OFS="\t"}{print $1, $2-1, $3}' | rename_contigs | sort -k1,1 -k2,2n > "${TMP}/gatk_callable.bed" || true
[[ -s "${TMP}/gatk_callable.bed" ]] || { echo "GATK calling regions: no records left after renaming contigs" >&2; exit 1; }
report_dropped
sort -k1,1 "${TMP}/genome.txt" > "${TMP}/genome.sorted.txt"
bedtools complement -i "${TMP}/gatk_callable.bed" -g "${TMP}/genome.sorted.txt" | sort -k1,1 -k2,2n > "${TMP}/GATK_excluded.bed"
finish_set "GATK_excluded" "${GATK_CALLING_REGIONS} (complement against the FAI)" "${TMP}/GATK_excluded.bed"

echo "== GC bins"
: > "${TMP}/gc.unsorted"
nbins=0
for f in "${SRC_DIR}/${GC_DIR}"/GRCh38_gc*_slop50.bed.gz; do
    [[ -e "${f}" ]] || { echo "no GC bin files in ${SRC_DIR}/${GC_DIR}" >&2; exit 1; }
    b=$(basename "${f}" .bed.gz); b=${b#GRCh38_}; b=${b%_slop50}    # GRCh38_gc15to20_slop50 -> gc15to20
    zcat -f "${f}" | cut -f1-3 | rename_contigs | awk -v b="${b}" 'BEGIN{FS=OFS="\t"}{print $1, $2, $3, b}' >> "${TMP}/gc.unsorted" || true
    report_dropped
    nbins=$((nbins + 1))
done
sort -k1,1 -k2,2n "${TMP}/gc.unsorted" > "${TMP}/gc.all.bed"
# The "_slop50" bins are 100-bp windows widened by 50 bp on each side, so neighbouring bins overlap near their
# boundaries, while INFO/GIAB_GC_BIN is single-valued. Resolve this once, here: an overlap with the previous interval is
# cut at its midpoint (first half to the earlier interval, second half to the later one); an interval that lies
# completely inside the previous one is dropped. No base loses its coverage (checked below).
awk 'BEGIN{FS=OFS="\t"}
  function flush() { if (pc != "" && pe > ps) print pc, ps, pe, pl }
  { if ($1 != pc) { flush(); pc = $1; ps = $2; pe = $3; pl = $4; next }
    if ($2 < pe) {
      if ($3 <= pe) { nested++; next }
      mid = int(($2 + pe) / 2); pe = mid; flush(); ps = mid; pe = $3; pl = $4; cut++; next }
    flush(); ps = $2; pe = $3; pl = $4 }
  END { flush(); print "  overlaps cut at the midpoint: " cut+0 "; intervals inside another one dropped: " nested+0 > "/dev/stderr" }' "${TMP}/gc.all.bed" > "${TMP}/gc.bed"
noverlap=$(awk 'BEGIN{FS=OFS="\t"} { if ($1 != c) { c = $1; e = $3 } else { if ($2 < e) n++; if ($3 > e) e = $3 } } END{print n+0}' "${TMP}/gc.bed")
[[ "${noverlap}" -eq 0 ]] || { echo "GC bins still overlap after resolution (${noverlap})" >&2; exit 1; }
before=$(bedtools merge -i "${TMP}/gc.all.bed" | awk 'BEGIN{s=0}{s+=$3-$2}END{print s}')
bgzip -c "${TMP}/gc.bed" > "${OUTPUT_DIR}/GIAB_GC_bins.bed.gz"
tabix -f -p bed "${OUTPUT_DIR}/GIAB_GC_bins.bed.gz"
gcrecords=$(wc -l < "${TMP}/gc.bed" | tr -d ' ')
gcbases=$(bedtools merge -i "${TMP}/gc.bed" | awk 'BEGIN{s=0}{s+=$3-$2}END{print s}')
printf '%s\t%s\t%s\t%s\t%s\t%s\n' "GIAB_GC_bins" "GIAB_GC_bins.bed.gz" "${nbins} bins from ${GC_DIR}" "${gcrecords}" "${gcbases}" "$(md5_of "${OUTPUT_DIR}/GIAB_GC_bins.bed.gz")" >> "${MANIFEST}"
echo "  ${nbins} bins -> ${gcrecords} non-overlapping intervals, ${gcbases} bases covered"
[[ "${before}" -eq "${gcbases}" ]] || { echo "GC bins: covered bases changed by the overlap resolution (${before} -> ${gcbases})" >&2; exit 1; }

# Config snippet: the sets in the order of SETS, GATK_excluded first (the order of the labels in the header description)
{
    echo "        // ---- Stratification regions (VCF_STRATIFICATION_ANNOTATION) - made by prepare_stratification_resources.sh ----"
    echo "        stratification_sets = ["
    echo "            [ 'GATK_excluded', \"\${params.resource_dir}/stratifications/GATK_excluded.bed.gz\" ],"
    for entry in "${SETS[@]}"; do
        label="${entry%%|*}"
        echo "            [ '${label}', \"\${params.resource_dir}/stratifications/${label}.bed.gz\" ],"
    done
    echo "        ]"
    echo "        stratification_gc_bins = \"\${params.resource_dir}/stratifications/GIAB_GC_bins.bed.gz\""
} > "${SNIPPET}"

echo
echo "Done. Output in ${OUTPUT_DIR}:"
ls "${OUTPUT_DIR}" | sed 's/^/  /'
echo "Copy the directory to <resource_dir>/stratifications/ and paste ${SNIPPET} into configs/genomic_resources.config."
