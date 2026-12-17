#!/bin/bash
#
# create_samplesheet.sh - build an ASAP samplesheet.csv from a local directory or a GCS bucket.
#
# Replaces the three near-duplicate scripts this repo used to carry (create_samplesheet.sh,
# create_samplesheet_gcloud.sh, create_samplesheet_gcloud2.sh - see ASAP_v1.1.0_change_list.md
# item 15). The two things those differed on - local `find` vs `gcloud storage ls`, and
# whole-folder vs single-sample filtering - are now one script: the source is auto-detected from
# the folder path (a `gs://` prefix means GCS, anything else is treated as local), and the sample
# filter is an optional argument rather than a second copy of the script.
#
# Also fixes a real gap: the old gcloud-based scripts never emitted the cram/crai columns the
# local script did - this version handles fastq/bam/cram uniformly regardless of source.
#
# gVCF (*.g.vcf.gz + .tbi) is a 4th input type (pass 2 / joint genotyping): one row per gVCF, with the
# gvcf / gvcf_tbi columns filled in.
#
# Usage:
#   create_samplesheet.sh [-s|--sample PATTERN] [--samples FILE] FOLDER
#
#   FOLDER    A local directory, or a gs:// path (requires `gcloud`/`gsutil` on PATH and an
#             authenticated gcloud session).
#   -s, --sample PATTERN
#             Only include files whose path matches PATTERN (a plain grep pattern, e.g. a
#             sample ID prefix). Without it, every file found under FOLDER is included.
#   --samples FILE
#             Build the sheet for a batch: FILE lists one sample name per line (blank lines and lines starting
#             with # are ignored). Each sample's files are looked for ONLY in the sub-folder FOLDER/<name>/ (the
#             layout of a sequencing-provider delivery, e.g. 01.RawData/<name>/<name>_..._1.fq.gz), which also
#             avoids listing the whole bucket. The sample column is the name from FILE (not guessed from the file
#             names). A name with no folder or no files gives a warning on stderr and no rows. Can be combined
#             with -s (the pattern is then applied inside each sample folder).
#
# Example (cloud, one batch):
#   bash create_samplesheet.sh --samples configs/01_sample_list.txt gs://bucket/X204SC.../01.RawData/ > samplesheet_01.csv
#
# Output: a samplesheet.csv-shaped CSV on stdout - sample,fastq_1,fastq_2,bam,bai,cram,crai,gvcf,gvcf_tbi,sample_type
# (redirect to a file, review it, then point params.input at it).

set -eo pipefail
# (not `set -u`: bash 3.2 - the default /bin/bash on macOS - treats a declared-but-empty array
# as unset under nounset, which would abort the script the moment a search pattern matches
# nothing; every variable that matters here is otherwise explicitly initialised.)

SAMPLE_TYPE='tumor'
SAMPLE_FILTER=''
SAMPLES_FILE=''

while [[ $# -gt 0 ]]; do
    case "$1" in
        -s|--sample)
            SAMPLE_FILTER="$2"
            shift 2
            ;;
        --samples)
            SAMPLES_FILE="$2"
            shift 2
            ;;
        *)
            MYFOLDER="$1"
            shift
            ;;
    esac
done

if [[ -z "${MYFOLDER:-}" ]]; then
    echo "Usage: $0 [-s|--sample PATTERN] [--samples FILE] FOLDER" >&2
    exit 1
fi
MYFOLDER="${MYFOLDER%/}"
if [[ -n "${SAMPLES_FILE}" && ! -s "${SAMPLES_FILE}" ]]; then
    echo "Sample list not found or empty: ${SAMPLES_FILE}" >&2
    exit 1
fi
SEARCH_DIR="${MYFOLDER}"      # where list_files looks: FOLDER, or FOLDER/<name> in --samples mode
SAMPLE_NAME=''                # the sample name given in the list (--samples mode); empty = derive it from the file name

if [[ "${MYFOLDER}" == gs://* ]]; then
    GCS=1
else
    GCS=0
fi

# list_files GLOB EXT_REGEX  - list every file under MYFOLDER matching a case-insensitive shell
# GLOB (e.g. "*_1.f*q.gz", used locally with `find -iname`) or the equivalent EXT_REGEX (a POSIX
# extended regex, e.g. "_1\.f.*q\.gz$", used against `gcloud storage ls` with `grep -E`),
# further restricted to SAMPLE_FILTER if one was given. Two patterns rather than one because
# `find -iname` takes a glob and `grep -E` takes a regex - deliberately avoids GNU-only
# extensions (`find -regextype`, `grep -P`) that a BSD/macOS `find`/`grep` doesn't support.
list_files() {
    local glob="$1"
    local ext_regex="$2"
    if [[ "${GCS}" -eq 1 ]]; then
        local out
        out=$(gcloud storage ls "${SEARCH_DIR}/**" 2>/dev/null | grep -Ei "${ext_regex}" || true)
    else
        local out
        out=$(find "${SEARCH_DIR}" -iname "${glob}" 2>/dev/null || true)
    fi
    if [[ -n "${SAMPLE_FILTER}" ]]; then
        printf '%s\n' "${out}" | grep -i "${SAMPLE_FILTER}" || true
    else
        printf '%s\n' "${out}"
    fi
}

# file_exists PATH - true if PATH exists, locally or in GCS depending on source.
file_exists() {
    local path="$1"
    if [[ "${GCS}" -eq 1 ]]; then
        gsutil -q stat "${path}"
    else
        [[ -f "${path}" ]]
    fi
}

# sample_of FILE - the sample name for a file: the name from the --samples list if there is one, else the part of the
# file name before the first "_" or "."
sample_of() {
    if [[ -n "${SAMPLE_NAME}" ]]; then
        printf '%s' "${SAMPLE_NAME}"
    else
        basename "$1" | cut -f1 -d'_' | cut -f1 -d'.'
    fi
}

echo "sample,fastq_1,fastq_2,bam,bai,cram,crai,gvcf,gvcf_tbi,sample_type"

# emit_rows - print the CSV rows for every file found under SEARCH_DIR
emit_rows() {

    # --- FASTQ pairs ---
    R1_FASTQS=$( { list_files "*_1.f*q.gz" "_1\.f.*q\.gz$"; list_files "*_R1_*.f*q.gz" "_R1_.*\.f.*q\.gz$"; list_files "*_R1.f*q.gz" "_R1\.f.*q\.gz$"; } | sed '/^$/d')

    while IFS= read -r FASTQ_1; do
        [[ -z "${FASTQ_1}" ]] && continue
        BAM=""; BAI=""; CRAM=""; CRAI=""; GVCF=""; GVCF_TBI=""
        SAMPLE=$(sample_of "${FASTQ_1}")
        FASTQ_2=""
        if [[ "${FASTQ_1}" == *"_R1_"* ]]; then
            FASTQ_2=${FASTQ_1/_R1_/_R2_}
        elif [[ "${FASTQ_1}" == *"_1.f"* ]]; then
            FASTQ_2=${FASTQ_1/_1.f/_2.f}
        elif [[ "${FASTQ_1}" == *"_R1.f"* ]]; then
            FASTQ_2=${FASTQ_1/_R1.f/_R2.f}
        fi
        if [[ -n "${FASTQ_2}" ]] && file_exists "${FASTQ_2}"; then
            echo "${SAMPLE},${FASTQ_1},${FASTQ_2},${BAM},${BAI},${CRAM},${CRAI},${GVCF},${GVCF_TBI},${SAMPLE_TYPE}"
        else
            echo "NO PAIRED FASTQ FILES FOUND FOR ${SAMPLE}" >&2
        fi
    done <<< "${R1_FASTQS}"

    # --- BAMs ---
    while IFS= read -r BAM; do
        [[ -z "${BAM}" ]] && continue
        FASTQ_1=""; FASTQ_2=""; CRAM=""; CRAI=""; GVCF=""; GVCF_TBI=""
        SAMPLE=$(sample_of "${BAM}")
        BAI="${BAM}.bai"
        if ! file_exists "${BAI}"; then
            BAI=${BAM/.bam/.bai}
        fi
        if ! file_exists "${BAI}"; then
            echo "NO BAI FILE FOUND FOR ${SAMPLE}" >&2
        fi
        echo "${SAMPLE},${FASTQ_1},${FASTQ_2},${BAM},${BAI},${CRAM},${CRAI},${GVCF},${GVCF_TBI},${SAMPLE_TYPE}"
    done < <(list_files "*.bam" "\.bam$")

    # --- CRAMs ---
    while IFS= read -r CRAM; do
        [[ -z "${CRAM}" ]] && continue
        FASTQ_1=""; FASTQ_2=""; BAM=""; BAI=""; GVCF=""; GVCF_TBI=""
        SAMPLE=$(sample_of "${CRAM}")
        CRAI="${CRAM}.crai"
        if ! file_exists "${CRAI}"; then
            CRAI=${CRAM/.cram/.crai}
        fi
        if ! file_exists "${CRAI}"; then
            echo "NO CRAI FILE FOUND FOR ${SAMPLE}" >&2
        fi
        echo "${SAMPLE},${FASTQ_1},${FASTQ_2},${BAM},${BAI},${CRAM},${CRAI},${GVCF},${GVCF_TBI},${SAMPLE_TYPE}"
    done < <(list_files "*.cram" "\.cram$")

    # --- gVCFs ---
    while IFS= read -r GVCF; do
        [[ -z "${GVCF}" ]] && continue
        FASTQ_1=""; FASTQ_2=""; BAM=""; BAI=""; CRAM=""; CRAI=""
        SAMPLE=$(sample_of "${GVCF}")
        GVCF_TBI="${GVCF}.tbi"
        if ! file_exists "${GVCF_TBI}"; then
            echo "NO TBI FILE FOUND FOR ${SAMPLE}" >&2
        fi
        echo "${SAMPLE},${FASTQ_1},${FASTQ_2},${BAM},${BAI},${CRAM},${CRAI},${GVCF},${GVCF_TBI},${SAMPLE_TYPE}"
    done < <(list_files "*.g.vcf.gz" "\.g\.vcf\.gz$")
}

if [[ -z "${SAMPLES_FILE}" ]]; then
    emit_rows
else
    # one search per listed sample, in its own sub-folder; CRLF line ends, comments, blank lines and repeated names are tolerated
    NAMES=$(tr -d '\r' < "${SAMPLES_FILE}" | sed -e 's/^[[:space:]]*//' -e 's/[[:space:]]*$//' | grep -v -e '^#' -e '^$' | awk '!seen[$0]++' || true)
    N_SAMPLES=0; N_MISSING=0
    while IFS= read -r SAMPLE_NAME; do
        [[ -z "${SAMPLE_NAME}" ]] && continue
        N_SAMPLES=$((N_SAMPLES + 1))
        SEARCH_DIR="${MYFOLDER}/${SAMPLE_NAME}"
        ROWS=$(emit_rows)
        if [[ -z "${ROWS}" ]]; then
            echo "NO FILES FOUND FOR ${SAMPLE_NAME} in ${SEARCH_DIR}/" >&2
            N_MISSING=$((N_MISSING + 1))
        else
            printf '%s\n' "${ROWS}"
        fi
    done <<< "${NAMES}"
    echo "${N_SAMPLES} samples listed, $((N_SAMPLES - N_MISSING)) with files, ${N_MISSING} without" >&2
fi
