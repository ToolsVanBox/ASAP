# apply_labels.awk - (1) add SnpCluster to the FILTER of the records listed in a flag file; (2) write FORMAT/FT per genotype.
# stdin: VCF text.   -v flags=<file CHROM POS REF ALT, may be empty or ""> -v dp=5 -v gq=20 -v geno=1|0 -v ft_mode=gatk|humanreadable
# geno=0: no genotype labels at all.
# ft_mode=gatk reproduces GATK VariantFiltration exactly (checked on a whole-genome Discovery VCF, 0 differences): the genotype filters skip
#   no-call genotypes; FORMAT/FT is written only in records where at least one genotype fails; there every genotype gets PASS or the failing
#   names (GT_LowDP;GT_LowGQ), no-calls get PASS.
# ft_mode=humanreadable: FT on every record; a no-call gets GT_NoCall, a real call that passes gets PASS, a failing one its names.
# A missing DP or GQ (.) never fails. Plain awk only (the bcftools container's awk is busybox: no parenthesised 'in' tests).
BEGIN {
    FS = OFS = "\t"
    if (dp == "") dp = 5
    if (gq == "") gq = 20
    if (geno == "") geno = 1
    if (ft_mode == "") ft_mode = "gatk"
    if (flags != "") {
        while ((getline line < flags) > 0) { split(line, f, "\t"); K[f[1] "\t" f[2] "\t" f[3] "\t" f[4]] = 1 }
    }
}
/^##FILTER=<ID=SnpCluster/ { hasSC = 1 }
/^##FORMAT=<ID=FT,/ { hasFT = 1 }
/^##/ { print; next }
/^#CHROM/ {
    if (!hasSC) print "##FILTER=<ID=SnpCluster,Description=\"Clustered SNPs\">"
    if (geno == 1 && !hasFT) print "##FORMAT=<ID=FT,Number=1,Type=String,Description=\"Genotype-level filter\">"
    print
    next
}
{
    key = $1 "\t" $2 "\t" $4 "\t" $5
    if (key in K) {
        if ($7 == "PASS" || $7 == ".") $7 = "SnpCluster"
        else $7 = $7 ";SnpCluster"
    }
    if (geno == 1 && NF >= 10) {
        nf = split($9, fm, ":")
        iGT = 0; iDP = 0; iGQ = 0
        for (k = 1; k <= nf; k++) {
            if (fm[k] == "GT") iGT = k
            else if (fm[k] == "DP") iDP = k
            else if (fm[k] == "GQ") iGQ = k
        }
        anyfail = 0
        for (s = 10; s <= NF; s++) {
            split($s, g, ":")
            lab = ""
            if (g[iGT] !~ /[0-9]/) {
                if (ft_mode == "humanreadable") lab = "GT_NoCall"
                else lab = "PASS"
            } else {
                if (iDP > 0 && g[iDP] != "." && g[iDP] != "" && g[iDP] + 0 < dp) lab = "GT_LowDP"
                if (iGQ > 0 && g[iGQ] != "." && g[iGQ] != "" && g[iGQ] + 0 < gq) {
                    if (lab == "") lab = "GT_LowGQ"
                    else lab = lab ";GT_LowGQ"
                }
                if (lab == "") lab = "PASS"
                else anyfail = 1
            }
            L[s] = lab
        }
        if (ft_mode == "humanreadable" || anyfail) {
            $9 = $9 ":FT"
            for (s = 10; s <= NF; s++) $s = $s ":" L[s]
        }
    }
    print
}
