# Giraffe's GAF in (stdin), mapped records out (stdout), counted on the way.
#
#   vg giraffe ... --output-format gaf | awk -v stats=mapping_stats.tsv -f gaf_mapping_stats.awk
#
# Dropped: header lines (@...), which tabix -p gaf reads as broken records, and unmapped records (path, column
# 6, is "*"), which have no node to sort or index by and which vg call does not use.
#
# stats: a summary as "#" lines, then one row per mapping quality (column 12; "unmapped" for the unmapped
# records): records, read bases (column 2) and aligned read bases (column 4 - column 3).

BEGIN { FS = OFS = "\t" }

/^@/ { headers++; next }

{
    if ($6 == "*") {
        q = "unmapped"
        aligned = 0
    } else {
        q = $12
        aligned = $4 - $3
        print
    }
    n[q]++
    bases[q] += $2
    aligned_bases[q] += aligned
}

function pct(a, b) { return b > 0 ? 100 * a / b : 0 }

END {
    total = total_bases = 0
    for (q in n) { total += n[q]; total_bases += bases[q] }
    unmapped = n["unmapped"] + 0
    mapped = total - unmapped
    mapq0 = n["0"] + 0
    mapq60 = n["60"] + 0
    mapq20 = 0
    for (q in n) if (q != "unmapped" && q + 0 >= 20) mapq20 += n[q]

    printf "# records\t%.0f\n", total > stats
    printf "# mapped\t%.0f\t%.2f%%\n", mapped, pct(mapped, total) > stats
    printf "# unmapped (dropped)\t%.0f\t%.2f%%\n", unmapped, pct(unmapped, total) > stats
    printf "# mapped read bases\t%.0f\t%.2f%%\n", total_bases - bases["unmapped"], pct(total_bases - bases["unmapped"], total_bases) > stats
    printf "# MAPQ 0 (of mapped)\t%.0f\t%.2f%%\n", mapq0, pct(mapq0, mapped) > stats
    printf "# MAPQ >= 20 (of mapped)\t%.0f\t%.2f%%\n", mapq20, pct(mapq20, mapped) > stats
    printf "# MAPQ 60 (of mapped)\t%.0f\t%.2f%%\n", mapq60, pct(mapq60, mapped) > stats
    printf "# header lines (dropped)\t%.0f\n", headers > stats

    print "mapq", "records", "read_bases", "aligned_bases" > stats
    printf "unmapped\t%.0f\t%.0f\t0\n", unmapped, bases["unmapped"] > stats
    for (q = 0; q <= 255; q++)
        if (q in n)
            printf "%d\t%.0f\t%.0f\t%.0f\n", q, n[q], bases[q], aligned_bases[q] > stats
    close(stats)
}
