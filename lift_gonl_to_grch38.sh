#!/bin/bash
#
# lift_gonl_to_grch38.sh - lift the compiled GoNL release 5 VCF (GRCh37, made by download_gonl_release5.sh) over to GRCh38 with
# GATK LiftoverVcf and the Ensembl GRCh37_to_GRCh38 chain (bare contig names 1..22 on both sides, like ASAP's reference).
#
# Steps:  1 split multi-allelic records (one ALT per record, AC / AF split with them)
#         2 gatk LiftoverVcf (strand flips are reverse-complemented, swapped REF/ALT recovered, REF checked against the GRCh38
#           fasta, unmappable records written to a reject file; original contig / position / alleles written to INFO)
#         3 keep chromosomes 1-22, left-align + check REF against the fasta (bcftools norm), drop exact duplicates, sort
#         4 report: counts at every step, reject reasons, Ti/Tv before / after
#         5 check against gnomAD: the share of common GoNL SNVs (AF >= 0.05, >= 0.01) found at the SAME position and alleles in the
#           gnomAD common-allele marker resource - after the lift-over, and (as a control) before it. A correct lift-over gives a high
#           share after and a low share before.
#
# Run it on the HPC (bcftools 1.17 on PATH: `module load bcftools/1.17`, then):
#     srun -c 4 --mem=24G -t 04:00:00 bash lift_gonl_to_grch38.sh
# The GATK step runs in the same Singularity image as ASAP's GATK modules (GATK 4.6.2.0). Settings below can be overridden by
# environment variables. Output (in WORK_DIR): gonl.snps_indels.r5.GRCh38.vcf.gz + .tbi, the reject file and
# GoNL_r5_liftover_report.txt; the large intermediates are deleted at the end (CLEAN=no keeps them).
#
# Known limit: for the few records whose REF/ALT were swapped by the lift-over, LiftoverVcf reverses AF but not AC (INFO/AC then
# counts the other allele). Use AF, not AC, from this file; the report counts such records (INFO/SwappedAlleles).

set -eo pipefail

#### CONFIG - edit before running (or set in the environment) ####

WORK_DIR="${WORK_DIR:-/hpc/pmc_vanboxtel/personal/ablackwell/GoNL_v5}"
IN="${IN:-${WORK_DIR}/gonl.snps_indels.r5.all_chr.vcf.gz}"
CHAIN="${CHAIN:-${WORK_DIR}/GRCh37_to_GRCh38.chain.gz}"
REFERENCE="${REFERENCE:-/hpc/pmc_vanboxtel/resources/homo_sapiens.GRCh38.GATK.illumina/Homo_sapiens_assembly38.fasta}"   # its .fai and .dict must sit next to it
GATK_IMAGE="${GATK_IMAGE:-/hpc/local/Rocky8/pmc_vanboxtel/singularity_cache/community-cr-prod.seqera.io-docker-registry-v2-blobs-sha256-ce-ced519873646379e287bc28738bdf88e975edd39a92e7bc6a34bccd37153d9d0-data.img}"
GATK_CMD="${GATK_CMD:-singularity exec -B ${WORK_DIR} -B $(dirname "${REFERENCE}") ${GATK_IMAGE} gatk}"
JAVA_MEM="${JAVA_MEM:-16g}"
THREADS="${THREADS:-4}"
CHROMS="${CHROMS:-1 2 3 4 5 6 7 8 9 10 11 12 13 14 15 16 17 18 19 20 21 22}"
# the gnomAD common-allele marker (hg38, same contig style); the check in step 5 is skipped with a note if it is not found
GNOMAD_MARKER="${GNOMAD_MARKER:-/hpc/pmc_vanboxtel/resources/homo_sapiens.GRCh38.GATK.illumina/gnomAD_v4.1.1/gnomad_v4.1.1_common_marker.hg38.faf95grpmaxGe0.001.ncbi.vcf.gz}"
OUT_PREFIX="${OUT_PREFIX:-gonl.snps_indels.r5.GRCh38}"
CLEAN="${CLEAN:-yes}"

#### END CONFIG ####

for tool in bcftools tabix bgzip; do command -v "${tool}" >/dev/null 2>&1 || { echo "${tool} not found on PATH (module load bcftools/1.17)" >&2; exit 1; }; done
for f in "${IN}" "${CHAIN}" "${REFERENCE}" "${REFERENCE}.fai" "${REFERENCE%.fasta}.dict"; do [[ -s "${f}" ]] || { echo "not found or empty: ${f}" >&2; exit 1; }; done
[[ "${GATK_CMD}" == singularity* && ! -s "${GATK_IMAGE}" ]] && { echo "GATK image not found: ${GATK_IMAGE}" >&2; exit 1; }
cd "${WORK_DIR}"
TMP="${WORK_DIR}/liftover_tmp"; rm -rf "${TMP}"; mkdir -p "${TMP}"
REPORT="${WORK_DIR}/GoNL_r5_liftover_report.txt"
OUT="${WORK_DIR}/${OUT_PREFIX}.vcf.gz"
REJ="${WORK_DIR}/${OUT_PREFIX}.rejected.vcf.gz"
count() { bcftools view -H "$1" | wc -l | tr -d ' '; }
titv() {   # titv FILE: Ti/Tv of the biallelic SNVs
    bcftools query -f '%REF\t%ALT\n' -i 'TYPE="snp"' "$1" | awk -F'\t' '{ p = $1 $2; if (p=="AG"||p=="GA"||p=="CT"||p=="TC") ti++; else tv++ } END { if (tv > 0) printf "%.3f (Ti %d, Tv %d)", ti/tv, ti, tv; else print "n/a" }'
}
CHRLIST=$(echo ${CHROMS} | tr ' ' ',')

{
echo "GoNL r5 lift-over GRCh37 -> GRCh38, $(date '+%Y-%m-%d %H:%M')"
echo "input: ${IN}"; echo "chain: ${CHAIN}"; echo "reference: ${REFERENCE}"; echo "bcftools: $(bcftools --version | sed -n 1p)"

echo "== 1. split multi-allelic records"
bcftools norm -m -any --threads "${THREADS}" -Oz -o "${TMP}/step1.split.vcf.gz" "${IN}"; tabix -f -p vcf "${TMP}/step1.split.vcf.gz"
N_IN=$(count "${IN}"); N_SPLIT=$(count "${TMP}/step1.split.vcf.gz")
echo "  records in: ${N_IN}; after splitting: ${N_SPLIT}"
echo "  Ti/Tv of the SNVs before the lift-over: $(titv "${TMP}/step1.split.vcf.gz")"

echo "== 2. LiftoverVcf"
# shellcheck disable=SC2086
${GATK_CMD} --java-options "-Xmx${JAVA_MEM}" LiftoverVcf -I "${TMP}/step1.split.vcf.gz" -O "${TMP}/step2.lifted.vcf.gz" \
    --CHAIN "${CHAIN}" -R "${REFERENCE}" --REJECT "${REJ}" --RECOVER_SWAPPED_REF_ALT true \
    --WRITE_ORIGINAL_POSITION true --WRITE_ORIGINAL_ALLELES true --TMP_DIR "${TMP}" > "${TMP}/liftover.log" 2>&1 || { tail -20 "${TMP}/liftover.log" >&2; echo "LiftoverVcf failed" >&2; exit 1; }
bcftools index -t -f "${TMP}/step2.lifted.vcf.gz"
N_LIFT=$(count "${TMP}/step2.lifted.vcf.gz"); N_REJ=$(count "${REJ}")
echo "  lifted: ${N_LIFT}; rejected: ${N_REJ} (share of the split records: $(awk -v r=${N_REJ} -v n=${N_SPLIT} 'BEGIN{printf "%.4f%%", 100*r/n}'))"
if [[ "${N_LIFT}" -eq 0 ]]; then echo "no record was lifted: stopping" >&2; exit 1; fi
echo "  reject reasons (FILTER of the reject file):"; bcftools query -f '%FILTER\n' "${REJ}" | tr ';' '\n' | sort | uniq -c | sort -rn | sed 's/^/    /'
if bcftools view -h "${TMP}/step2.lifted.vcf.gz" | grep -q 'ID=SwappedAlleles'; then
    N_SWAP=$(bcftools view -H -i 'INFO/SwappedAlleles=1' "${TMP}/step2.lifted.vcf.gz" | wc -l | tr -d ' ')
else N_SWAP=0; fi
echo "  records whose REF/ALT were swapped by the lift-over (AF reversed, AC not): ${N_SWAP}"

echo "== 3. chromosomes ${CHROMS%% *}-${CHROMS##* } only, left-align + REF check, exact duplicates, sort"
# A: keep the chromosomes, left-align, drop records whose REF does not match the GRCh38 fasta, sort. B: drop exact duplicates.
# The numbers are counted by difference between the steps, so they do not depend on the bcftools version's messages.
bcftools view -r "${CHRLIST}" -Ou "${TMP}/step2.lifted.vcf.gz" | bcftools norm -f "${REFERENCE}" -c x -Ou 2> "${TMP}/norm.log" | bcftools sort -T "${TMP}" -Ob -o "${TMP}/step3a.bcf"
N_PRIMARY=$(bcftools view -H -r "${CHRLIST}" "${TMP}/step2.lifted.vcf.gz" | wc -l | tr -d ' ')
N_A=$(count "${TMP}/step3a.bcf")
bcftools norm -d exact -Oz -o "${OUT}" "${TMP}/step3a.bcf" 2>> "${TMP}/norm.log"
tabix -f -p vcf "${OUT}"
N_OUT=$(count "${OUT}")
echo "  on chromosomes ${CHROMS%% *}-${CHROMS##* }: ${N_PRIMARY} (lifted to other contigs, dropped: $(( N_LIFT - N_PRIMARY )))"
echo "  REF mismatches against the GRCh38 fasta (excluded): $(( N_PRIMARY - N_A ))"
echo "  exact duplicates removed after left-alignment: $(( N_A - N_OUT ))"
echo "  final records: ${N_OUT}  (${OUT})"
echo "  Ti/Tv of the SNVs after the lift-over: $(titv "${OUT}")"
echo "  final records by chromosome:"; bcftools query -f '%CHROM\n' "${OUT}" | uniq -c | awk '{printf "    chr%s %s\n", $2, $1}'

echo "== 5. check against the gnomAD common-allele marker (same position + alleles)"
if [[ -s "${GNOMAD_MARKER}" ]]; then
    for af in 0.05 0.01; do
        for stage in before after; do
            if [[ ${stage} == before ]]; then SRC="${TMP}/step1.split.vcf.gz"; else SRC="${OUT}"; fi
            bcftools view -i "TYPE=\"snp\" && INFO/AF>=${af}" -Oz -o "${TMP}/c_${stage}.vcf.gz" "${SRC}"; tabix -f -p vcf "${TMP}/c_${stage}.vcf.gz"
            n=$(count "${TMP}/c_${stage}.vcf.gz")
            m=$(bcftools isec -c none -n=2 -w1 "${TMP}/c_${stage}.vcf.gz" "${GNOMAD_MARKER}" | bcftools view -H | wc -l | tr -d ' ')
            printf '  GoNL SNVs with AF >= %s, %-6s the lift-over: %9s, of which in gnomAD common marker: %9s (%s%%)\n' "${af}" "${stage}" "${n}" "${m}" "$(awk -v m=${m} -v n=${n} 'BEGIN{ if (n>0) printf "%.1f", 100*m/n; else print "n/a" }')"
        done
    done
    echo "  (expected: a high share after, a low share before; if both are similar something is wrong with the chain or the alleles)"
else
    echo "  gnomAD marker not found (${GNOMAD_MARKER}): check skipped"
fi
echo "md5 of the final file: $(if command -v md5sum >/dev/null 2>&1; then md5sum "${OUT}" | awk '{print $1}'; else md5 -q "${OUT}"; fi)"
} 2>&1 | tee "${REPORT}"

if [[ "${CLEAN}" == yes ]]; then rm -rf "${TMP}"; fi
echo "== done. report: ${REPORT}; GRCh38 file: ${OUT}"
