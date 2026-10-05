#!/bin/bash
#
# prepare_gnomad_common_resource.sh - make the small marker-only gnomAD resource used by the VCF_GNOMAD_ANNOTATION module
# from the full "common alleles" gnomAD VCF (e.g. af-only-gnomad.v4.1.1.hg38.faf95grpmaxGe0.001.ncbi.vcf.gz: every record is an
# allele with faf95_grpmax >= 0.001). The marker copy has the same alleles but only INFO/GNOMAD_COMMON=1, one row per ALT allele
# (a multi-allelic input row is written as several biallelic rows), so it is much smaller and faster to read than the full
# resource, and no frequency leaves it.
#
# Copy this script and edit the CONFIG block (or set the variables in the environment) before running.
# Copy the output to <resource_dir>/gnomAD_v4.1.1/ on the HPC and the bucket (the default path in configs/genomic_resources.config).
#
# Needs bcftools, bgzip and tabix on PATH. The contig names of the output are those of the input; the module needs them to match
# the reference (NCBI style here) - check with the printed example.

set -eo pipefail

#### CONFIG - edit before running (or set in the environment) ####

# The full common-allele gnomAD VCF (bgzipped + indexed), contig names in the reference's style. Required.
GNOMAD_FULL="/Users/a.r.blackwell/Variant_calling_workflow/genomic_resources/Recurrent_positions/gnomAD_v4.1.1/af-only-gnomad.v4.1.1.hg38.faf95grpmaxGe0.001.ncbi.vcf.gz"

# Output directory (created). Required.
OUTPUT_DIR="/Users/a.r.blackwell/Variant_calling_workflow/genomic_resources/Recurrent_positions/gnomAD_v4.1.1/gnomAD_v4.1.1_ASAP"

# Output file name (must equal genomes.<genome>.gnomad_common in configs/genomic_resources.config, which defaults to this name)
OUTPUT_NAME="${OUTPUT_NAME:-gnomad_v4.1.1_common_marker.hg38.faf95grpmaxGe0.001.ncbi.vcf.gz}"

#### END CONFIG ####

# A leading "~" inside quotes is NOT expanded by the shell (FAI="~/x" stays a literal "~/x"), so expand it here.
expand_tilde() { case "$1" in "~") printf '%s' "${HOME}";; "~/"*) printf '%s' "${HOME}/${1#"~/"}";; *) printf '%s' "$1";; esac; }
GNOMAD_FULL=$(expand_tilde "${GNOMAD_FULL}"); OUTPUT_DIR=$(expand_tilde "${OUTPUT_DIR}")

if [[ -z "${GNOMAD_FULL}" || -z "${OUTPUT_DIR}" ]]; then
    echo "Set GNOMAD_FULL and OUTPUT_DIR (CONFIG block or environment) before running $0" >&2
    exit 1
fi
for tool in bcftools bgzip tabix; do
    command -v "${tool}" >/dev/null 2>&1 || { echo "${tool} not found on PATH" >&2; exit 1; }
done
[[ -s "${GNOMAD_FULL}" ]] || { echo "not found or empty: ${GNOMAD_FULL}" >&2; exit 1; }
mkdir -p "${OUTPUT_DIR%/}"
OUT="${OUTPUT_DIR%/}/${OUTPUT_NAME}"
TMP=$(mktemp -d "${TMPDIR:-/tmp}/gnomad_marker.XXXXXX")
trap 'rm -rf "${TMP}"' EXIT

# header: file format + the contig lines of the input, one INFO line, a sites-only column line
{
    echo '##fileformat=VCFv4.2'
    bcftools view -h "${GNOMAD_FULL}" | sed -n '/^##contig=/p'
    echo '##INFO=<ID=GNOMAD_COMMON,Number=A,Type=Integer,Description="1 = this exact allele (CHROM, POS, REF, ALT) is in the gnomAD v4.1.1 genomes resource of alleles with faf95_grpmax >= 0.001. Absent, or 0, means not in that resource (not common), NOT absent from gnomAD.">'
    printf '#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n'
} > "${TMP}/header.txt"

# records: same CHROM/POS/REF/ALT, ID and all other fields dropped, one biallelic row per ALT allele
{
    cat "${TMP}/header.txt"
    bcftools view -H "${GNOMAD_FULL}" | awk 'BEGIN{FS=OFS="\t"}{ n = split($5, alt, ","); for (i = 1; i <= n; i++) print $1, $2, ".", $4, alt[i], ".", ".", "GNOMAD_COMMON=1" }'
} | bgzip -c > "${OUT}"
tabix -f -p vcf "${OUT}"

n_in=$(bcftools view -H "${GNOMAD_FULL}" | awk 'BEGIN{FS="\t"}{ n += split($5, a, ",") } END{print n + 0}')   # alleles in
n_out=$(bcftools index -n "${OUT}")
[[ "${n_in}" == "${n_out}" ]] || { echo "allele count differs: ${n_in} alleles in, ${n_out} rows out" >&2; exit 1; }
echo "wrote ${OUT}: ${n_out} rows (input alleles ${n_in}); $(wc -c < "${GNOMAD_FULL}" | tr -d ' ') bytes in, $(wc -c < "${OUT}" | tr -d ' ') bytes out"
echo "example:"; bcftools view -H "${OUT}" | head -3
echo "contigs: $(bcftools view -h "${OUT}" | sed -n '/^##contig=/p' | head -3 | tr '\n' ' ')"
