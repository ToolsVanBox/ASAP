# Reference fasta -> BED of its runs of N (0-based, half open). Used once per run for the REF_N state of the callable-loci tables.
BEGIN { OFS = "\t"; s = -1 }
/^>/ { if (s >= 0) print c, s, pos; s = -1; c = substr($1, 2); pos = 0; next }
{
    len = length($0)
    if ($0 !~ /[Nn]/) { if (s >= 0) { print c, s, pos; s = -1 }; pos += len; next }
    if ($0 ~ /^[Nn]+$/) { if (s < 0) s = pos; pos += len; next }
    for (i = 1; i <= len; i++) {
        if (substr($0, i, 1) ~ /[Nn]/) { if (s < 0) s = pos }
        else if (s >= 0) { print c, s, pos; s = -1 }
        pos++
    }
}
END { if (s >= 0) print c, s, pos }
