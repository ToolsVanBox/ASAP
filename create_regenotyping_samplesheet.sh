#!/bin/bash
#
# create_regenotyping_samplesheet.sh - build the samplesheet of a Re-genotyping run (one row per gVCF) from the gVCFs that
# several ASAP Discovery runs (batches) of one patient published.
#
# Copy this script and edit the CONFIG block below before running, so the copy documents what was used.
#
# BASE_DIR and OUTPUT_CSV are each local or gs://, detected by the prefix. A gs:// path requires `gcloud` on PATH and an
# authenticated session.
#
# A sample found in more than one batch (typically the germline control, which is part of every batch) is written ONCE, from
# the first batch in sorted order, with a warning: GenomicsDBImport refuses two inputs with the same sample name.
# The script stops, and writes nothing, if a gVCF has no .tbi next to it.
#
# Output: a samplesheet with the same columns as create_samplesheet.sh (sample, gvcf, gvcf_tbi and sample_type are filled in).
# Point params.input of the Re-genotyping run.config at it. To leave a sample out of the run, delete its row. sample_type is
# 'tumor' on every row, as in create_samplesheet.sh; a run with SMuRF on needs 'normal' for the germline control.

set -eo pipefail

#### CONFIG - edit before running ####

# Folder that holds the batch folders - local path or gs:// path. Expected: BASE_DIR/<batch>/gvcf/<sample>.g.vcf.gz (+ .tbi),
# with <batch> = 01, 02, ... Example: gs://bucket/processed/Novogene/<project>_<patient>
BASE_DIR=""

# The samplesheet to write - local path or gs:// path, ending in .csv
OUTPUT_CSV=""

#### END CONFIG ####

if [[ -z "${BASE_DIR}" || -z "${OUTPUT_CSV}" ]]; then
    echo "Set BASE_DIR and OUTPUT_CSV in the CONFIG block before running $0" >&2
    exit 1
fi
if [[ "${OUTPUT_CSV}" != *.csv ]]; then
    echo "OUTPUT_CSV must end in .csv: ${OUTPUT_CSV}" >&2
    exit 1
fi
BASE_DIR="${BASE_DIR%/}"

is_gcs() { [[ "$1" == gs://* ]]; }

if is_gcs "${BASE_DIR}" || is_gcs "${OUTPUT_CSV}"; then
    command -v gcloud >/dev/null 2>&1 || { echo "gcloud not found on PATH (needed for a gs:// path)" >&2; exit 1; }
fi

WORK_DIR="$(mktemp -d "${TMPDIR:-/tmp}/regenotyping_samplesheet.XXXXXX")"
trap 'rm -rf "${WORK_DIR}"' EXIT

#### 1) list the gVCFs and their indexes (one listing, so no separate check per file) ####
if is_gcs "${BASE_DIR}"; then
    # gcloud's own message is left visible: "no matches" and "no access" need different fixes
    gcloud storage ls "${BASE_DIR}/*/gvcf/*.g.vcf.gz*" > "${WORK_DIR}/listing" || { echo "Could not list ${BASE_DIR}/*/gvcf/*.g.vcf.gz" >&2; exit 1; }
else
    for f in "${BASE_DIR}"/*/gvcf/*.g.vcf.gz*; do
        if [[ -f "${f}" ]]; then echo "${f}"; fi
    done > "${WORK_DIR}/listing"
fi
LC_ALL=C sort -u "${WORK_DIR}/listing" > "${WORK_DIR}/files"

#### 2) one row per sample; messages go to stderr ####
awk -v csv="${WORK_DIR}/samplesheet.csv" -v base="${BASE_DIR}" '
    { file[$0] = 1 }
    /\.g\.vcf\.gz$/ { gvcf[++n] = $0 }
    END {
        if (n == 0) { print "No gVCFs found: " base "/*/gvcf/*.g.vcf.gz"; exit 1 }
        for (i = 1; i <= n; i++) {
            parts = split(gvcf[i], p, "/")
            batch = p[parts - 2]
            sample = p[parts]; sub(/\.g\.vcf\.gz$/, "", sample)
            if (!(batch in found)) order[++n_batches] = batch
            found[batch]++
            if (!((gvcf[i] ".tbi") in file)) { print "ERROR: no index (.tbi) for " gvcf[i]; bad++ }
            if (sample in first) {
                if (!(sample in also)) dup[++n_dup] = sample
                also[sample] = also[sample] " " batch
                continue
            }
            first[sample] = batch
            row[++n_rows] = sample ",,,,,,," gvcf[i] "," gvcf[i] ".tbi,tumor"
        }
        for (i = 1; i <= n_batches; i++) printf "batch %s: %d gVCF(s)\n", order[i], found[order[i]]
        for (i = 1; i <= n_dup; i++) printf "WARNING: %s is in several batches: used from %s, skipped in%s\n", dup[i], first[dup[i]], also[dup[i]]
        if (bad) { print bad " gVCF(s) without an index: nothing written"; exit 1 }
        print "sample,fastq_1,fastq_2,bam,bai,cram,crai,gvcf,gvcf_tbi,sample_type" > csv
        for (i = 1; i <= n_rows; i++) print row[i] > csv
        printf "Total: %d gVCF(s) in %d batch(es), %d unique sample(s) in the samplesheet\n", n, n_batches, n_rows
    }' "${WORK_DIR}/files" >&2

#### 3) publish ####
if is_gcs "${OUTPUT_CSV}"; then
    gcloud storage cp "${WORK_DIR}/samplesheet.csv" "${OUTPUT_CSV}"
else
    mkdir -p "$(dirname "${OUTPUT_CSV}")"
    cp "${WORK_DIR}/samplesheet.csv" "${OUTPUT_CSV}"
fi
echo "Written: ${OUTPUT_CSV}" >&2
