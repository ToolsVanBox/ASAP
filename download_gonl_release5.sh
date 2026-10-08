#!/bin/bash
#
# download_gonl_release5.sh - download the Genome of the Netherlands (GoNL) release 5 SNP + indel VCFs (one file per
# chromosome, chr1-chr22) and compile them into complete files:
#     gonl.snps_indels.r5.all_chr.vcf.gz   all SNPs and indels, chromosomes in order 1..22, bgzipped + tabix-indexed
#     gonl.snps.r5.all_chr.vcf.gz          records with at least one SNP allele   (SPLIT_TYPES=yes)
#     gonl.indels.r5.all_chr.vcf.gz        records with at least one indel allele (SPLIT_TYPES=yes)
# A record that mixes SNP and indel alleles is in both split files.
#
# What it does, in order: download <chromosome>.vcf.gz and its .md5 -> verify the checksum (a file that fails is downloaded again
# once, then the script stops) -> concatenate -> index -> check that no record was lost -> print an ASSEMBLY CHECK (genome build
# from the contig lengths in the header, contig naming) -> write a manifest. A re-run skips the files that are already
# downloaded and verified. The per-chromosome downloads are kept in per_chromosome/ (delete them when you are done).
#
# THE FILES ARE NOT LIFTED OVER. The script only downloads and assembles. GoNL release 5 was, to my knowledge, called on GRCh37
# (hg19); the ASSEMBLY CHECK tells you what the files really are. If they are GRCh37, the coordinates must be lifted over to GRCh38
# before they can be compared with ASAP's VCFs - that is the next step, not done here.
#
# Copy this script and edit the CONFIG block (or set the variables in the environment) before running.
# Needs curl (or wget), bcftools, bgzip, tabix and md5sum (or md5 on macOS) on PATH. Disk: about 0.3 GB for the downloads plus the
# same again for the compiled files (the listing shows about 0.2 GB for chr1-22 in total).

set -eo pipefail

#### CONFIG - edit before running (or set in the environment) ####

# The release 5 folder of the GoNL download site (no trailing slash). A file:// URL also works (used by the test).
BASE_URL="${BASE_URL:-https://download.molgeniscloud.org/downloads/gonl_public/variants/release5}"

# Output directory (created). Default: the folder you run the script in.
OUTPUT_DIR="${OUTPUT_DIR:-$PWD}"

# yes = also write the SNP-only and the indel-only files
SPLIT_TYPES="${SPLIT_TYPES:-yes}"

# threads for bgzip / bcftools
THREADS="${THREADS:-4}"

# the file name pattern of the release: gonl.chr<N>.snps_indels.r5.vcf.gz
CHROMS="${CHROMS:-1 2 3 4 5 6 7 8 9 10 11 12 13 14 15 16 17 18 19 20 21 22}"

#### END CONFIG ####

expand_tilde() { case "$1" in "~") printf '%s' "${HOME}";; "~/"*) printf '%s' "${HOME}/${1#"~/"}";; *) printf '%s' "$1";; esac; }
OUTPUT_DIR=$(expand_tilde "${OUTPUT_DIR}")
BASE_URL="${BASE_URL%/}"

for tool in bcftools bgzip tabix; do
    command -v "${tool}" >/dev/null 2>&1 || { echo "${tool} not found on PATH" >&2; exit 1; }
done
if command -v curl >/dev/null 2>&1; then DL=curl; elif command -v wget >/dev/null 2>&1; then DL=wget; else echo "neither curl nor wget found on PATH" >&2; exit 1; fi
if command -v md5sum >/dev/null 2>&1; then md5_of() { md5sum "$1" | awk '{print $1}'; }
elif command -v md5 >/dev/null 2>&1; then md5_of() { md5 -q "$1"; }
else echo "neither md5sum nor md5 found on PATH" >&2; exit 1; fi
md5_pipe() { if command -v md5sum >/dev/null 2>&1; then md5sum | awk '{print $1}'; else md5 | awk '{print $1}'; fi; }

mkdir -p "${OUTPUT_DIR}/per_chromosome"
cd "${OUTPUT_DIR}"
PER="${OUTPUT_DIR}/per_chromosome"
ALL="gonl.snps_indels.r5.all_chr.vcf.gz"
echo "GoNL release 5: ${BASE_URL}"
echo "output folder:  ${OUTPUT_DIR}"

fetch() {   # fetch URL DEST: into DEST.part, then renamed; resumes an interrupted http(s) download
    local url="$1" dest="$2"
    if [[ "${DL}" == curl ]]; then
        case "${url}" in
            file://*) curl -sS -f -o "${dest}.part" "${url}" ;;
            *)        curl -sS -f -L --retry 5 --retry-delay 5 -C - -o "${dest}.part" "${url}" ;;
        esac
    else
        wget -q -c -O "${dest}.part" "${url}"
    fi
    mv "${dest}.part" "${dest}"
}
expected_md5() {   # the first 32-hex-digit word of an .md5 file (the format of the file - with or without a path - is not assumed)
    awk '{ for (i = 1; i <= NF; i++) if (length($i) == 32 && $i ~ /^[0-9a-fA-F]+$/) { print tolower($i); exit } }' "$1"
}
get_verified() {   # get_verified NAME: NAME and NAME.md5 into per_chromosome/, checksum verified; returns 0 or stops the script
    local name="$1" try exp got
    for try in 1 2; do
        if [[ -s "${PER}/${name}" && -s "${PER}/${name}.md5" ]]; then
            exp=$(expected_md5 "${PER}/${name}.md5"); got=$(md5_of "${PER}/${name}")
            if [[ -n "${exp}" && "${exp}" == "${got}" ]]; then return 0; fi
            [[ ${try} -eq 1 ]] && echo "  checksum mismatch for ${name} (expected ${exp:-none}, got ${got}): downloading again"
            rm -f "${PER}/${name}" "${PER}/${name}.md5"
        fi
        [[ ${try} -eq 2 ]] && break
        fetch "${BASE_URL}/${name}.md5" "${PER}/${name}.md5" || { echo "cannot download ${BASE_URL}/${name}.md5 - check BASE_URL" >&2; exit 1; }
        fetch "${BASE_URL}/${name}" "${PER}/${name}"        || { echo "cannot download ${BASE_URL}/${name}" >&2; exit 1; }
    done
    echo "checksum of ${name} still does not match after a second download: stopping" >&2
    exit 1
}

echo "== download + verify"
FILES=()
for c in ${CHROMS}; do
    name="gonl.chr${c}.snps_indels.r5.vcf.gz"
    get_verified "${name}"
    echo "  ok ${name}"
    FILES+=("${PER}/${name}")
done

echo "== per-chromosome record counts (counted from the records, not from an index)"
printf '%-6s %12s %12s %12s\n' chrom records snp_records indel_records
SUM=0
for c in ${CHROMS}; do
    f="${PER}/gonl.chr${c}.snps_indels.r5.vcf.gz"
    n=$(bcftools view -H "${f}" 2>/dev/null | wc -l | tr -d ' ')
    ns=$(bcftools view -H -v snps "${f}" 2>/dev/null | wc -l | tr -d ' ')
    ni=$(bcftools view -H -v indels "${f}" 2>/dev/null | wc -l | tr -d ' ')
    printf '%-6s %12s %12s %12s\n' "${c}" "${n}" "${ns}" "${ni}"
    [[ "${n}" -gt 0 ]] || { echo "chr${c}: no records in ${f}" >&2; exit 1; }
    SUM=$(( SUM + n ))
done

echo "== compile"
# Built by streaming (header of the first file + the records of every file in chromosome order), not with `bcftools concat`: concat
# stops when the per-chromosome headers carry no ##contig lines, which is allowed in a VCF and possible here. What must agree between
# the files is the set of ##INFO / ##FORMAT / ##FILTER / ##ALT definitions (checked; a difference stops the script and is printed);
# other header lines (file date, source, command line ...) may differ and the first file's are used. ##contig lines missing from
# the header are added (without a length).
defs() { bcftools view -h "$1" 2>/dev/null | grep -E '^##(INFO|FORMAT|FILTER|ALT)=' || true; }
defs "${FILES[0]}" > "${OUTPUT_DIR}/.defs_first.txt"
for f in "${FILES[@]}"; do
    defs "${f}" > "${OUTPUT_DIR}/.defs_this.txt"
    if ! cmp -s "${OUTPUT_DIR}/.defs_first.txt" "${OUTPUT_DIR}/.defs_this.txt"; then
        echo "the INFO/FORMAT/FILTER/ALT definitions of $(basename "${f}") differ from those of $(basename "${FILES[0]}"): not merging blindly. Differences (< first file, > this file):" >&2
        diff "${OUTPUT_DIR}/.defs_first.txt" "${OUTPUT_DIR}/.defs_this.txt" | cut -c1-220 | sed -n '1,20p' >&2 || true
        rm -f "${OUTPUT_DIR}/.defs_first.txt" "${OUTPUT_DIR}/.defs_this.txt"
        exit 1
    fi
done
rm -f "${OUTPUT_DIR}/.defs_first.txt" "${OUTPUT_DIR}/.defs_this.txt"
N_META_DIFF=0
for f in "${FILES[@]}"; do
    [[ "$(bcftools view -h "${f}" 2>/dev/null | grep -v '^##contig' | grep -v '^##bcftools' | md5_pipe)" == "$(bcftools view -h "${FILES[0]}" 2>/dev/null | grep -v '^##contig' | grep -v '^##bcftools' | md5_pipe)" ]] || N_META_DIFF=$(( N_META_DIFF + 1 ))
done
[[ ${N_META_DIFF} -eq 0 ]] || echo "  note: ${N_META_DIFF} file(s) differ from the first in other header lines (e.g. file date / source / command); the first file's header is used"
{
    bcftools view -h "${FILES[0]}" 2>/dev/null | sed -n '/^##/p'
    for c in ${CHROMS}; do
        bcftools view -h "${FILES[0]}" 2>/dev/null | grep -q "^##contig=<ID=${c}[,>]" || echo "##contig=<ID=${c}>"
    done
    bcftools view -h "${FILES[0]}" 2>/dev/null | sed -n '/^#CHROM/p'
    for f in "${FILES[@]}"; do bcftools view -H "${f}" 2>/dev/null; done
} | bgzip -@ "${THREADS}" -c > "${ALL}"
tabix -f -p vcf "${ALL}"
N_ALL=$(bcftools view -H "${ALL}" | wc -l | tr -d ' ')
if [[ "${N_ALL}" != "${SUM}" ]]; then echo "ERROR: the compiled file has ${N_ALL} records, the chromosome files hold ${SUM}" >&2; exit 1; fi
echo "  ${ALL}: ${N_ALL} records"

if [[ "${SPLIT_TYPES}" == yes ]]; then
    bcftools view --threads "${THREADS}" -v snps   -Oz -o gonl.snps.r5.all_chr.vcf.gz   "${ALL}"; tabix -f -p vcf gonl.snps.r5.all_chr.vcf.gz
    bcftools view --threads "${THREADS}" -v indels -Oz -o gonl.indels.r5.all_chr.vcf.gz "${ALL}"; tabix -f -p vcf gonl.indels.r5.all_chr.vcf.gz
    echo "  gonl.snps.r5.all_chr.vcf.gz:   $(bcftools view -H gonl.snps.r5.all_chr.vcf.gz   | wc -l | tr -d ' ') records"
    echo "  gonl.indels.r5.all_chr.vcf.gz: $(bcftools view -H gonl.indels.r5.all_chr.vcf.gz | wc -l | tr -d ' ') records"
fi

echo "== ASSEMBLY CHECK"
# contig lines of the compiled header: ##contig=<ID=1,length=249250621>
LEN1=$(bcftools view -h "${ALL}" | sed -n 's/^##contig=<ID=\(chr\)\{0,1\}1,length=\([0-9]*\).*/\2/p' | sed -n 1p)
NAMES=$(bcftools query -f '%CHROM\n' "${ALL}" | uniq | sed -n '1,3p' | tr '\n' ' ')
case "${LEN1}" in
    249250621) BUILD="GRCh37 / hg19 (chromosome 1 length 249250621): lift over to GRCh38 before comparing with ASAP VCFs" ;;
    248956422) BUILD="GRCh38 / hg38 (chromosome 1 length 248956422)" ;;
    "")        BUILD="UNKNOWN: the header has no contig line for chromosome 1; decide the build from the GoNL documentation, do not guess" ;;
    *)         BUILD="UNRECOGNISED chromosome 1 length ${LEN1}" ;;
esac
echo "  genome build: ${BUILD}"
echo "  first contig names in the records: ${NAMES} (ASAP's reference uses 1, 2, ..., X without 'chr')"
echo "  samples in the files: $(bcftools query -l "${ALL}" | wc -l | tr -d ' ') (0 = sites only)"
echo "  first records:"; bcftools view -H "${ALL}" | sed -n '1,3p' | cut -c1-160 | sed 's/^/    /'

MAN="GoNL_r5_manifest.txt"
{
    echo "GoNL release 5 - assembled $(date '+%Y-%m-%d %H:%M')"
    echo "source: ${BASE_URL}"
    echo "bcftools: $(bcftools --version | sed -n 1p)"
    echo "genome build (from the header): ${BUILD}"
    echo "records: ${N_ALL}"
    for f in "${ALL}" gonl.snps.r5.all_chr.vcf.gz gonl.indels.r5.all_chr.vcf.gz; do
        [[ -s "${f}" ]] && echo "$(md5_of "${f}")  ${f}"
    done
    echo "per-chromosome source files (md5 as published):"
    for c in ${CHROMS}; do echo "$(expected_md5 "${PER}/gonl.chr${c}.snps_indels.r5.vcf.gz.md5")  gonl.chr${c}.snps_indels.r5.vcf.gz"; done
} > "${MAN}"
echo "== done: ${OUTPUT_DIR}/${ALL} (+ .tbi); manifest ${MAN}"
