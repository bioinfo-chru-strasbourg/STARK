#!/usr/bin/awk -f
# per_base_coverage_classify.awk
#
# Single streaming pass over a Picard CollectHsMetrics PER_BASE_COVERAGE file
# (chrom, pos(1-based), target, coverage). Replaces 8 x (awk | bedtools merge).
#
# Classes (thresholds assumed SEQUENCING_DEPTH <= MINIMUM_DEPTH <= EXPECTED_DEPTH):
#   MISS : cov <  SEQUENCING_DEPTH
#   FAIL : cov <  MINIMUM_DEPTH
#   WARN : cov <  EXPECTED_DEPTH
#   PASS : cov >= EXPECTED_DEPTH
# Contiguous (bookended/overlapping) bases of the same class are merged, like
# `bedtools merge` (input is assumed position-sorted, as Picard emits it).
#
# Outputs:
#   <OUT_PREFIX>.<CLASS>.tsv : #chrom start stop target mean min max count
#   <BED_OUT>                : BED10 (name, mean, +, thickStart, thickEnd, rgb, class), unsorted
#
# Usage:
#   awk -f per_base_coverage_classify.awk -v OUT_PREFIX=... -v BED_OUT=... \
#       -v SEQUENCING_DEPTH=.. -v MINIMUM_DEPTH=.. -v EXPECTED_DEPTH=.. \
#       -v MISS_COLOR_RGB=.. -v FAIL_COLOR_RGB=.. -v WARN_COLOR_RGB=.. -v PASS_COLOR_RGB=.. \
#       per_base_coverage.tmp

BEGIN {
    FS = OFS = "\t"
    SEQ = SEQUENCING_DEPTH + 0; MIN = MINIMUM_DEPTH + 0; EXP = EXPECTED_DEPTH + 0
    split("MISS FAIL WARN PASS", CLASSES, " ")
    RGB["MISS"] = MISS_COLOR_RGB; RGB["FAIL"] = FAIL_COLOR_RGB
    RGB["WARN"] = WARN_COLOR_RGB; RGB["PASS"] = PASS_COLOR_RGB
    for (i = 1; i <= 4; i++) {
        tsv[CLASSES[i]] = OUT_PREFIX "." CLASSES[i] ".tsv"
        print "#chrom\tstart\tstop\ttarget\tmean\tmin\tmax\tcount" > tsv[CLASSES[i]]
    }
    printf "" > BED_OUT
    n = 0
}

# Skip the header line (if any)
FNR == 1 && $2 !~ /^[0-9]+$/ { next }

{
    d = $4 + 0
    if      (d < SEQ) cls = "MISS"
    else if (d < MIN) cls = "FAIL"
    else if (d < EXP) cls = "WARN"
    else              cls = "PASS"
    s = $2 - 1; e = $2 + 0

    if (n > 0 && $1 == chr && s <= end && cls == ccls) {
        if (e > end) end = e
        n++; sum += d
        if (d < mn) mn = d
        if (d > mx) mx = d
        if (!($3 in seen)) { seen[$3]; targets = targets "," $3 }
    } else {
        flush()
        chr = $1; start = s; end = e; ccls = cls
        n = 1; sum = d; mn = mx = d
        delete seen; seen[$3]; targets = $3
    }
}

END { flush() }

function flush(   m) {
    if (n == 0) return
    m = sum / n
    #m = sprintf("%.9f", sum / n)
    print chr, start, end, targets, m, mn, mx, n > tsv[ccls]
    print chr, start, end, targets, m, "+", start, end, RGB[ccls], ccls > BED_OUT
    n = 0
}