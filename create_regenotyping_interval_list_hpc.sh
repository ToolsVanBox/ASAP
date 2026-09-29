#!/bin/bash
#
# create_regenotyping_interval_list_hpc.sh - build a Re-genotyping target interval_list from
# PTATO's filtered SNV and indel VCFs (the high-confidence positions coming out of the Discovery ->
# Filtering step), for one patient. HPC variant of create_regenotyping_interval_list.sh: same
# script, a different PTATO output layout.
#
# Copy this script and edit the CONFIG block below before running - PATIENT_ID, PTATO_DIR,
# GENOME_INTERVAL_LIST and OUTPUT_DIR keep the run documented alongside the copy that produced it.
#
# Each of PTATO_DIR / GENOME_INTERVAL_LIST / OUTPUT_DIR is local-or-gs:// on its own, auto-detected
# by prefix, so the same script runs unmodified on the HPC (plain local directories, no gcloud
# needed) or on GCP, or any mix of the two (e.g. local PTATO output with a shared GCS resources
# bucket). A gs:// path requires `gcloud` on PATH and an authenticated session; `bedtools` is
# required either way.
#
# Output (written to OUTPUT_DIR):
#   <patient>_regenotyping_interval_list.bed  every SNV/indel position, one base each
#   <patient>_regenotyping_merged.interval_list  sorted, overlap-merged, as a GATK interval_list

set -eo pipefail
# (not `set -u`: bash 3.2 - the default /bin/bash on macOS - treats a declared-but-empty array as
# unset under nounset; every variable that matters here is otherwise explicitly initialised.)

#### CONFIG - edit before running ####

# Patient/individual ID
PATIENT_ID=""

# Base directory PTATO's output was written under - local path or gs:// path. Filtered VCFs are
# expected at (the PTATO output folder itself can be named anything containing "PTATO", e.g.
# 01_PTATO, PTATO, PTATO_01):
#   PTATO_DIR/<patient>/*PTATO*/snvs/*/*/*.snvs.ptato.filtered.vcf.gz
#   PTATO_DIR/<patient>/*PTATO*/indels/*/*/*.indels.ptato.filtered.vcf.gz
PTATO_DIR=""

# genome.interval_list to copy the header (@ lines) from - local path or gs:// path to the file.
# Comment/uncomment to switch between HPC and GCP.
GENOME_INTERVAL_LIST="/hpc/pmc_vanboxtel/resources/homo_sapiens.GRCh38.GATK.illumina/genome.interval_list"
# GENOME_INTERVAL_LIST="gs://pmc-box-pip-resources/resources/homo_sapiens.GRCh38.GATK.illumina/genome.interval_list"

# Directory the two output files are written to - local path or gs:// path
OUTPUT_DIR=""

#### END CONFIG ####

if [[ -z "${PATIENT_ID}" || -z "${PTATO_DIR}" || -z "${GENOME_INTERVAL_LIST}" || -z "${OUTPUT_DIR}" ]]; then
    echo "Set PATIENT_ID, PTATO_DIR, GENOME_INTERVAL_LIST and OUTPUT_DIR in the CONFIG block before running $0" >&2
    exit 1
fi

PTATO_DIR="${PTATO_DIR%/}"
OUTPUT_DIR="${OUTPUT_DIR%/}"

command -v bedtools >/dev/null 2>&1 || { echo "bedtools not found on PATH" >&2; exit 1; }
if [[ "${PTATO_DIR}" == gs://* || "${GENOME_INTERVAL_LIST}" == gs://* || "${OUTPUT_DIR}" == gs://* ]]; then
    command -v gcloud >/dev/null 2>&1 || { echo "gcloud not found on PATH (needed for a gs:// path)" >&2; exit 1; }
fi

# is_gcs PATH - true if PATH is a gs:// URI, false (local) otherwise.
is_gcs() { [[ "$1" == gs://* ]]; }

# list_glob PATTERN - list files matching PATTERN (containing shell-style '*' wildcards, which may
# span directory levels), local or GCS depending on PATTERN's own prefix.
list_glob() {
    local pattern="$1"
    if is_gcs "${pattern}"; then
        gcloud storage ls "${pattern}" 2>/dev/null || true
    else
        # find -path matches '*' across '/' the same way gcloud storage ls's glob does, so the
        # same pattern string works for both; anchor the search at the fixed (non-wildcard) prefix.
        local anchor="${pattern%%\**}"
        find "${anchor%/*}" -path "${pattern}" 2>/dev/null || true
    fi
}

# vcf_body PATH - the non-header lines of a (bgzipped) VCF, local or GCS.
vcf_body() {
    local path="$1"
    if is_gcs "${path}"; then
        gcloud storage cat "${path}" | zgrep -v "^#"
    else
        zgrep -v "^#" "${path}"
    fi
}

# interval_list_header PATH - the @ header lines of an interval_list, local or GCS.
interval_list_header() {
    local path="$1"
    if is_gcs "${path}"; then
        gcloud storage cat "${path}" | grep "^@"
    else
        grep "^@" "${path}"
    fi
}

# publish SRC_LOCAL DEST_DIR NAME - copy a local file to DEST_DIR/NAME, local or GCS.
publish() {
    local src="$1" dest_dir="$2" name="$3"
    if is_gcs "${dest_dir}"; then
        gcloud storage cp "${src}" "${dest_dir}/${name}"
    else
        mkdir -p "${dest_dir}"
        cp "${src}" "${dest_dir}/${name}"
    fi
}

WORK_DIR="$(mktemp -d "${TMPDIR:-/tmp}/regenotyping_interval_list.XXXXXX")"
trap 'rm -rf "${WORK_DIR}"' EXIT

BED_FILE="${WORK_DIR}/${PATIENT_ID}_regenotyping_interval_list.bed"
INTERVAL_LIST="${WORK_DIR}/${PATIENT_ID}_regenotyping_merged.interval_list"
: > "${BED_FILE}"

SNV_PATTERN="${PTATO_DIR}/${PATIENT_ID}/*PTATO*/snvs/*/*/*.snvs.ptato.filtered.vcf.gz"
INDEL_PATTERN="${PTATO_DIR}/${PATIENT_ID}/*PTATO*/indels/*/*/*.indels.ptato.filtered.vcf.gz"

#### 1) SNV VCFs ####
while IFS= read -r VCF; do
    [[ -z "${VCF}" ]] && continue
    echo "${VCF}"
    vcf_body "${VCF}" | awk '{print $1"\t"$2-1"\t"$2}' >> "${BED_FILE}"
done < <(list_glob "${SNV_PATTERN}")

#### 2) Indel VCFs ####
while IFS= read -r VCF; do
    [[ -z "${VCF}" ]] && continue
    echo "${VCF}"
    vcf_body "${VCF}" | awk '{print $1"\t"$2-1"\t"$2}' >> "${BED_FILE}"
done < <(list_glob "${INDEL_PATTERN}")

if [[ ! -s "${BED_FILE}" ]]; then
    echo "No filtered SNV/indel VCFs found for patient '${PATIENT_ID}' under ${PTATO_DIR}" >&2
    exit 1
fi

#### 3) interval_list header ####
interval_list_header "${GENOME_INTERVAL_LIST}" > "${INTERVAL_LIST}"

#### 4) sort + merge BED, convert to 1-based inclusive, append to interval_list ####
# bedtools merge output is BED (0-based, half-open): [start, end). A GATK interval_list body row
# is 1-based and inclusive, so the merged start needs +1; the end is unchanged (BED's exclusive
# end already equals the 1-based inclusive end). Default bedtools merge also fuses book-ended
# (touching, zero-gap) intervals, which is correct here once the +1 shift is applied: two distinct
# adjacent single-base positions collapse into one interval spanning exactly those two bases.
bedtools sort -i "${BED_FILE}" \
  | bedtools merge \
  | awk 'BEGIN{OFS="\t"} {print $1, $2+1, $3, "+", "."}' >> "${INTERVAL_LIST}"

#### 5) publish ####
publish "${BED_FILE}" "${OUTPUT_DIR}" "${PATIENT_ID}_regenotyping_interval_list.bed"
publish "${INTERVAL_LIST}" "${OUTPUT_DIR}" "${PATIENT_ID}_regenotyping_merged.interval_list"

echo "Done. Files written to:"
echo "  ${OUTPUT_DIR}/${PATIENT_ID}_regenotyping_interval_list.bed"
echo "  ${OUTPUT_DIR}/${PATIENT_ID}_regenotyping_merged.interval_list"
