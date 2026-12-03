#!/usr/bin/env bash
#
# picard_metrics.sh - Picard HsMetrics + per-base coverage flags for one BAM.
# Replaces the %.bam.metrics/metrics.picard Makefile recipe.
#
# Files (options):
#   --bam FILE --sample NAME --outdir DIR --log FILE --genes-list FILE
#   --design-bed FILE --empty-hsmetrics FILE --dict FILE --genome FILE
# Parameters (environment variables, same names as in the Makefile):
#   JAVA JAVA_FLAGS PICARD PICARD_CollectHsMetrics_PARAM
#   RIKER RIKER_PARAM
#   PYTHON3 GZ
#   STARK_FOLDER_BIN EXPECTED_DEPTH MINIMUM_DEPTH SEQUENCING_DEPTH
#   MISS_COLOR_RGB FAIL_COLOR_RGB WARN_COLOR_RGB PASS_COLOR_RGB
#   MAX_VALIDATION_BAM_SIZE (KB) MAX_CONCURRENT_HSMETRICS MAX_CONCURRENT_HSMETRICS_RAM
#   PARALLEL_BEDS (optional, default 1: number of BEDs processed at the same time)
#   THREADS TOOL
#
# Exit code: 0 if every BED produced a non-empty HsMetrics, 1 otherwise
# (the log is then written to <log>.failed so make does not see a valid target).

set -o pipefail

# Parse command-line arguments and set up environment
BAM= SAMPLE= OUTDIR= LOG= GENES_LIST= DESIGN_BED= EMPTY_HSMETRICS= DICT= GENOME=
while [ $# -gt 0 ]; do
    case "$1" in
        --bam) BAM=$2 ;;
        --sample) SAMPLE=$2 ;;
        --outdir) OUTDIR=$2 ;;
        --log) LOG=$2 ;;
        --genes-list) GENES_LIST=$2 ;;
        --design-bed) DESIGN_BED=$2 ;;
        --empty-hsmetrics) EMPTY_HSMETRICS=$2 ;;
        --dict) DICT=$2 ;;
        --genome) GENOME=$2 ;;
        -h|--help) sed -n '2,19p' "$0"; exit 0 ;;
        *) echo "[ERROR] unknown option: $1" >&2; exit 2 ;;
    esac
    shift 2
done

# Check required parameters and files
for v in BAM SAMPLE OUTDIR LOG GENES_LIST DESIGN_BED EMPTY_HSMETRICS DICT GENOME \
         PICARD RIKER RIKER_PARAM STARK_FOLDER_BIN EXPECTED_DEPTH MINIMUM_DEPTH SEQUENCING_DEPTH \
         MISS_COLOR_RGB FAIL_COLOR_RGB WARN_COLOR_RGB PASS_COLOR_RGB MAX_VALIDATION_BAM_SIZE THREADS TOOL; do
    [ -n "${!v:-}" ] || { echo "[ERROR] missing parameter: $v" >&2; exit 2; }
done

# Check required scripts in STARK_FOLDER_BIN
for f in per_base_coverage_classify.awk per_target_coverage_flag.awk; do
    [ -r "$STARK_FOLDER_BIN/$f" ] || { echo "[ERROR] not found: $STARK_FOLDER_BIN/$f" >&2; exit 2; }
done

# Set default values for environment variables if not already set
JAVA=${JAVA:-java}
JAVA_FLAGS=${JAVA_FLAGS:--Xmx8g}
PICARD_CollectHsMetrics_PARAM=${PICARD_CollectHsMetrics_PARAM:-}
PYTHON3=${PYTHON3:-python3}
GZ=${GZ:-pigz}
MAX_CONCURRENT_HSMETRICS=${MAX_CONCURRENT_HSMETRICS:-1}
MAX_CONCURRENT_HSMETRICS_RAM=${MAX_CONCURRENT_HSMETRICS_RAM:-}
PARALLEL_BEDS=${PARALLEL_BEDS:-1}

# Create output and working directories
mkdir -p "$OUTDIR"
WORK=$(mktemp -d "$OUTDIR/.picard_metrics.XXXXXX") || exit 1
trap 'rm -rf "$WORK"' EXIT

# Read Java command and flags into arrays for later use
read -ra JAVA_CMD <<< "$JAVA"
read -ra JFLAGS <<< "$JAVA_FLAGS"
read -ra HS_PARAMS <<< "$PICARD_CollectHsMetrics_PARAM"
read -ra HS_PARAMS <<< "$PICARD_CollectHsMetrics_PARAM"
read -ra RIKER_PARAMS <<< "$RIKER_PARAM"

# JVM flags for big BAMs: replace -Xmx by MAX_CONCURRENT_HSMETRICS_RAM
if [ -n "$MAX_CONCURRENT_HSMETRICS_RAM" ]; then
    JFLAGS_BIG=()
    for f in "${JFLAGS[@]}"; do
        case "$f" in -Xmx*) ;; *) JFLAGS_BIG+=("$f") ;; esac
    done
    JFLAGS_BIG+=("-Xmx$MAX_CONCURRENT_HSMETRICS_RAM")
else
    JFLAGS_BIG=("${JFLAGS[@]}")
fi

# -L: follow symlinks (du on a symlink would report the link size)
BAM_KB=$(du -Lk "$BAM" | cut -f1)
LOCKFILE_PREFIX="$(dirname "$(dirname "$BAM")")/lockfile.HsMetrics."

# Contigs of the dictionary, computed once
CONTIGS="$WORK/contigs.txt"
awk '$1=="@SQ"{for(i=2;i<=NF;i++) if($i ~ /^SN:/){print substr($i,4); break}}' "$DICT" > "$CONTIGS"

# Function to run HsMetrics with appropriate Java flags based on BAM size
run_hsmetrics_picard() {  # $1 = interval_list, $2 = output prefix
    local interval=$1 pfx=$2
    local args=(-INPUT "$BAM" -OUTPUT "$pfx.HsMetrics" -R "$GENOME"
                -BAIT_INTERVALS "$interval" -TARGET_INTERVALS "$interval"
                -PER_TARGET_COVERAGE "$pfx.HsMetrics.per_target_coverage.tmp"
                -PER_BASE_COVERAGE "$pfx.HsMetrics.per_base_coverage.tmp"
                "${HS_PARAMS[@]}" -VALIDATION_STRINGENCY SILENT)

    # Decide which Java flags to use based on BAM size
    if [ "$BAM_KB" -lt "$MAX_VALIDATION_BAM_SIZE" ]; then
        "${JAVA_CMD[@]}" "${JFLAGS[@]}" -jar "$PICARD" CollectHsMetrics "${args[@]}" 2> "$pfx.HsMetrics.err"
    else
        # Use the big JVM flags for large BAMs
        local cmd
        cmd="$(printf '%q ' "${JAVA_CMD[@]}" "${JFLAGS_BIG[@]}" -jar "$PICARD" CollectHsMetrics "${args[@]}")"
        cmd+="2> $(printf '%q' "$pfx.HsMetrics.err")"
        # Launch the command with concurrency control for large BAMs
        "$PYTHON3" "$STARK_FOLDER_BIN/concurrency.py" launch \
            --cmd "$cmd" \
            --lockfile_prefix "$LOCKFILE_PREFIX" \
            --target "$pfx.HsMetrics" \
            --max_jobs "$MAX_CONCURRENT_HSMETRICS"

        # Compress the temporary coverage files if needed
        $GZ -f -c "$pfx.HsMetrics.per_base_coverage.tmp" > "$pfx.HsMetrics.per_base_coverage.gz"
    fi
}

# Function to run HsMetrics with appropriate Java flags based on BAM size
run_hsmetrics_riker() {  # $1 = bed, $2 = output prefix
    local bed=$1 pfx=$2
    local args=(-i "$BAM" -o "$pfx.HsMetrics" -r "$GENOME"
                --baits "$bed" --targets "$bed"
                --per-target-coverage
                --per-base-coverage compressed
                "${RIKER_PARAMS[@]}" --threads "$THREADS")

    # Decide which Java flags to use based on BAM size
    if [ "$BAM_KB" -lt "$MAX_VALIDATION_BAM_SIZE" ]; then
        "$RIKER" hybcap "${args[@]}" 2> "$pfx.HsMetrics.err"
    else
        # Use the big JVM flags for large BAMs
        local cmd
        cmd="$(printf '%q ' "$RIKER" hybcap "${args[@]}")"
        cmd+="2> $(printf '%q' "$pfx.HsMetrics.err")"
        # Launch the command with concurrency control for large BAMs
        "$PYTHON3" "$STARK_FOLDER_BIN/concurrency.py" launch \
            --cmd "$cmd" \
            --lockfile_prefix "$LOCKFILE_PREFIX" \
            --target "$pfx.HsMetrics" \
            --max_jobs "$MAX_CONCURRENT_HSMETRICS"
        
        # Transform Riker output to expected HsMetrics temporary files

        # Move HsMetrics output to temporary files for further processing
        mv "$pfx.HsMetrics.hybcap-metrics.txt" "$pfx.HsMetrics"

        # Transform per-target coverage to match Picard HsMetrics format
        awk 'BEGIN{FS=OFS="\t"}
            NR==1 && $1=="sample" {
            print "chrom","start","end","length","name","%gc","mean_coverage","normalized_coverage","min_normalized_coverage","max_normalized_coverage","min_coverage","max_coverage","pct_0x","read_count"
            next
            }
            /^#/ || NF<13 {next}
            {
            # min/max normalisés = normalized_coverage * (min|max_coverage / mean_coverage)
            if ($8 > 0) { minn = $9 * $10 / $8; maxn = $9 * $11 / $8 } else { minn = 0; maxn = 0 }
            print $2, $3, $4, $5, $6, $7, $8, $9, minn, maxn, $10, $11, $12, $13
            }' "$pfx.HsMetrics.hybcap-per-target.txt" > "$pfx.HsMetrics.per_target_coverage.tmp"

        # Transform for per-base coverage (remove first column)
        $GZ -dc "$pfx.HsMetrics.hybcap-per-base.txt.gz" | cut -f2- | $GZ -c > "$pfx.HsMetrics.per_base_coverage.gz"

    fi
}

# Function to process a single BED file and generate HsMetrics
process_bed() {  # $1 = bed, $2 = index (log order)
    local one_bed=$1 idx=$2
    local base; base=$(basename "$one_bed")
    local pfx="$OUTDIR/$SAMPLE.$base"
    local log="$WORK/$idx.log"
    local subname="Design"
    [ "$one_bed" != "$DESIGN_BED" ] && subname="Panel.$base"
    : > "$log"

    if [ -s "$one_bed" ]; then

        # Picard
        if [ "$TOOL" = "PICARD" ]; then

            # 4 fields + keep only contigs present in the dictionary (single pass, no grep -f)
            awk -F'\t' 'NR==FNR{ok[$1];next} ($1 in ok){print $1"\t"$2"\t"$3"\t"$4}' \
                "$CONTIGS" "$one_bed" > "$pfx.4fields"

            # Convert the filtered BED file to an interval list for Picard
            "${JAVA_CMD[@]}" "${JFLAGS[@]}" -jar "$PICARD" BedToIntervalList \
                -I "$pfx.4fields" -O "$pfx.interval" -SD "$DICT"

            # Run HsMetrics on the generated interval list
            run_hsmetrics_picard "$pfx.interval" "$pfx"

        # Riker
        elif [ "$TOOL" = "RIKER" ]; then
            
            # Run HsMetrics on the generated interval list
            #run_hsmetrics_picard "$pfx.interval" "$pfx"
            run_hsmetrics_riker "$one_bed" "$pfx"
            
        else

            # Invalid tool specified, print error and exit
            echo "[ERROR] TOOL '$TOOL' not valid"
            return 1

        fi

        # Picard may not create these files (e.g. failure): keep downstream steps working
        [ -e "$pfx.HsMetrics.per_target_coverage.tmp" ] || : > "$pfx.HsMetrics.per_target_coverage.tmp"
        [ -e "$pfx.HsMetrics.per_base_coverage.tmp.gz" ] || : > "$pfx.HsMetrics.per_base_coverage.tmp.gz"

        # print per_base_coverage
        # cat "$pfx.HsMetrics.per_target_coverage.tmp" | head
        # cat "$pfx.HsMetrics.per_base_coverage.tmp" | head

        # Per-target flags
        awk -f "$STARK_FOLDER_BIN/per_target_coverage_flag.awk" -F"\t" \
            -v EXPECTED_DEPTH="$EXPECTED_DEPTH" -v MINIMUM_DEPTH="$MINIMUM_DEPTH" \
            "$pfx.HsMetrics.per_target_coverage.tmp" > "$pfx.HsMetrics.per_target_coverage.flags"

        # Per-base: compression in background + ONE classification pass
        local pb="$pfx.HsMetrics.per_base_coverage.gz"
        #$GZ -p "$THREADS" -c "$pb" > "$pfx.HsMetrics.per_base_coverage.gz" &
        local gzpid=$!
        LC_ALL=C $GZ -dc "$pb" | awk -f "$STARK_FOLDER_BIN/per_base_coverage_classify.awk" \
            -v OUT_PREFIX="$pfx.HsMetrics.per_base_coverage" \
            -v BED_OUT="$pfx.HsMetrics.per_base_coverage.bed.tmp" \
            -v SEQUENCING_DEPTH="$SEQUENCING_DEPTH" -v MINIMUM_DEPTH="$MINIMUM_DEPTH" \
            -v EXPECTED_DEPTH="$EXPECTED_DEPTH" \
            -v MISS_COLOR_RGB="$MISS_COLOR_RGB" -v FAIL_COLOR_RGB="$FAIL_COLOR_RGB" \
            -v WARN_COLOR_RGB="$WARN_COLOR_RGB" -v PASS_COLOR_RGB="$PASS_COLOR_RGB"
        local awk_rc=$?
        wait "$gzpid" || echo "#[WARNING] compression of per_base_coverage failed for $base" >> "$log"

        # Same ordering as `bedtools sort` (merged regions only: cheap)
        if [ "$awk_rc" -ne 0 ] || ! LC_ALL=C sort -k1,1 -k2,2n -k3,3n "$pfx.HsMetrics.per_base_coverage.bed.tmp" \
                > "$pfx.HsMetrics.per_base_coverage.bed"; then
            rm -f "$pfx.HsMetrics.per_base_coverage.bed"
            echo "#[ERROR] per-base coverage classification failed (awk rc=$awk_rc) for $base" >> "$log"
            return 1
        fi
        [ -s "$pb" ] || echo "#[WARNING] Picard per_base_coverage is empty for $base. See '$pfx.HsMetrics.err'" >> "$log"
        cp -p "$pfx.HsMetrics.per_base_coverage.bed" "$OUTDIR/$SAMPLE.validation.flags.$subname.bed"

        # Clean up temporary files related to per-target and per-base coverage
        rm -f "$pfx".4fields* "$pfx.interval" \
              "$pfx.HsMetrics.per_target_coverage.tmp" "$pfx.HsMetrics.per_base_coverage.tmp" \
              "$pfx.HsMetrics.per_base_coverage.bed.tmp"
    else
        # Handle the case where HsMetrics could not be generated
        echo "#" > "$pfx.HsMetrics.per_target_coverage.flags"
        cp "$EMPTY_HSMETRICS" "$pfx.HsMetrics"
        echo "#[WARNING] BAM PICARD Metrics warning. Empty HsMetrics file generated. See '$pfx.HsMetrics.err'" >> "$log"
    fi

    # Check if the HsMetrics file exists and is non-empty
    if [ ! -s "$pfx.HsMetrics" ]; then
        echo "#[ERROR] BAM PICARD Metrics failed. See '$pfx.HsMetrics.err'" >> "$log"
        return 1
    fi

    # Log completion of BAM PICARD Metrics for this BED file
    echo "#[INFO] BAM PICARD Metrics done. HsMetrics file generated. See '$pfx.HsMetrics'" >> "$log"
}

# BED list: genes list first, design last (same order as the old recipe)
BEDS=()
while IFS= read -r b || [ -n "$b" ]; do
    [ -n "$b" ] && BEDS+=("$b")
done < "$GENES_LIST"
BEDS+=("$DESIGN_BED")

# Process each BED file in parallel, up to $PARALLEL_BEDS at a time
rc=0
idx=0
for bed in "${BEDS[@]}"; do
    idx=$((idx + 1))
    while [ "$(jobs -rp | wc -l)" -ge "$PARALLEL_BEDS" ]; do
        wait -n || rc=1
    done
    echo "Processing BED file $bed with index $idx"
    process_bed "$bed" "$idx" &
done
while [ "$(jobs -rp | wc -l)" -gt 0 ]; do
    wait -n || rc=1
done

# Assemble the log in BED order
: > "$WORK/all.log"
for i in $(seq 1 "$idx"); do cat "$WORK/$i.log" >> "$WORK/all.log"; done

# Check the final return code and copy the assembled log accordingly
if [ "$rc" -eq 0 ]; then
    echo "#[INFO] BAM PICARD Metrics done" >> "$WORK/all.log"
    cp "$WORK/all.log" "$LOG"
else
    cp "$WORK/all.log" "$LOG.failed"
    rm -f "$LOG"
fi

# Exit with the final return code indicating success or failure
exit "$rc"
