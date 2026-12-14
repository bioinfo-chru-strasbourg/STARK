#!/usr/bin/env bash

set -Eeuo pipefail

# -----------------------------
# Default parameters
# -----------------------------
INPUT=""
OUTPUT=""
THREADS=1
EXCLUDE_GENOTYPES=""
EXCLUDE=""
INCLUDE=""
FILTER=""
NORM=""
COMPRESS=""
SORT=false
BCFTOOLS=$(command -v bcftools || true)

# GATK VariantFiltration (tagging only, no variant removed)
JAVA=$(command -v java || true)
JAVA_OPTIONS="-Xmx4g"
GATK=$(command -v gatk || true)
GATK_STAGE="post"
GATK_PRESETS=""
GATK_EXTRA=""
GATK_FILTERS=()       # entries "NAME=EXPRESSION" -> FILTER column
GATK_GT_FILTERS=()    # entries "NAME=EXPRESSION" -> FORMAT/FT
GATK_FILTER_RENAME=""
GATK_GENOTYPE_FILTER_RENAME=""
TMP_DIR=""

# -----------------------------
# Help
# -----------------------------
usage() {
    cat <<EOF
Usage:
  $0 --input input.vcf --output output.vcf [options]

Required:
  -i, --input FILE              Input VCF file (.vcf, .vcf.gz, .bcf, .bcf.gz)
  -o, --output FILE             Output VCF file (.vcf, .vcf.gz, .bcf, .bcf.gz)

bcftools options:
  -t, --threads INT             Number of threads 
                                [default: 1]
  -g, --exclude-genotypes LIST  Genotypes to exclude, comma-separated
                                [default: '']
  -e, --exclude EXPR            bcftools exclusion expression
                                [default: '']
  -I, --include EXPR            bcftools inclusion expression
                                [default: '']
  -f, --filter LIST             bcftools FILTER selection (-f)
                                [default: '']
  -n, --norm EXPR               bcftools normalization expression
                                [default: '']
  -c, --compress INT            Compression level for output VCF
                                [default: '']
  -s, --sort                    Sort output with bcftools sort
                                [default: false]
  -b, --bcftools PATH           Path to bcftools executable
                                [default: $(command -v bcftools || true)]

GATK VariantFiltration options (add tags, never remove variants):
  --gatk PATH                   GATK jar (run with java -jar) or gatk wrapper
                                [default: $(command -v gatk || true)]
  --java PATH                   Java executable (used with a GATK jar)
                                [default: $(command -v java || true)]
  --java-options STR            Java options, e.g. "-Xmx8g -XX:ParallelGCThreads=2"
                                [default: "-Xmx4g"]
  --gatk-filter "NAME=EXPR"     Tag in FILTER column if EXPR is true
                                (--filter-name / --filter-expression). Repeatable.
  --gatk-genotype-filter "NAME=EXPR"
                                Tag in FORMAT/FT if EXPR is true for a genotype
                                (--genotype-filter-name / --genotype-filter-expression).
                                Repeatable.
  --gatk-preset LIST            Predefined filters, comma-separated:
                                  snp_hard    GATK hard-filter thresholds for SNPs  (FILTER)
                                  indel_hard  GATK hard-filter thresholds for InDels (FILTER)
                                  gq          GQ==0 and 0<GQ<50 tags              (FORMAT/FT)
  --gatk-stage pre|post         Run GATK before ("pre") or after ("post") the
                                bcftools steps. "pre" lets bcftools -e/-i/-f use
                                the new tags. [default: post]
  --gatk-extra STR              Extra arguments passed as is to VariantFiltration,
                                e.g. "--invalidate-previous-filters --mask-name X --mask file.bed"
  --gatk-filter-rename          Copy FILTER annotations in INFO to the output VCF
                                e.g. "FILTER_VARSCAN"
                                [default: '']
  --gatk-genotype_filter-rename Copy FORMAT/FT annotations in FORMAT to the output VCF
                                e.g. "FT_VARSCAN"
                                [default: '']

  -h, --help                    Show this help

-------------------------------------------------------------------------------
BCFTools: notes
-------------------------------------------------------------------------------

General
  - BCFTools filters are applied using the -e/-i/-f options.
  - FILTER expressions use bcftools syntax, e.g. "INFO/DP < 10" or "FMT/GQ == 0".
  - FORMAT fields are accessed with FMT/ prefix, INFO fields with INFO/ prefix.
  - Multiple expressions can be combined with logical operators && and ||.
  - Existing FILTER values are updated according to the expressions provided.

Examples
  - Filter variants with low depth in the INFO field: -e "INFO/DP < 10"
  - Filter genotypes with low genotype quality: -i "FMT/GQ == 0"
  - Combine multiple expressions: -e "INFO/DP < 10 && FMT/GQ == 0"

Reaching FORMAT fields from a site-level filter
  - To access FORMAT fields in a site-level filter, use the bcftools syntax with FMT/ or FORMAT/ prefix.
  - Example: -e "FMT/DP < 10"

-------------------------------------------------------------------------------
GATK VariantFiltration: notes
-------------------------------------------------------------------------------

General
  - The GATK step only adds tags, it never removes variants. Existing FILTER
    values are kept (unless --gatk-extra "--invalidate-previous-filters").
  - Each filter is given as NAME=EXPR. It is split at the first "=": NAME must
    contain only letters, digits and _ . + - (no space, no ';'), EXPR is a GATK
    JEXL expression. Names and expressions are paired by the script, so there
    is no risk of a --filter-name without --filter-expression.
  - JEXL operators: && || ! == != < > <= >= and parentheses,
    e.g. "QD < 2.0", "GQ > 0 && GQ < 50.0", "MQRankSum < -12.5".
  - GATK tool names are case sensitive: VariantFiltration.

Two kinds of filters, two different contexts
  1. --gatk-filter (site level, result goes in the FILTER column)
     Visible variables: QUAL, the INFO fields by name (QD, FS, MQ, DP if DP is
     in INFO...) and the object vc (htsjdk VariantContext).
     FORMAT fields are NOT visible by name here.
     Do not use bcftools syntax (INFO/DP, FORMAT/DP, FMT/DP): in JEXL,
     "FORMAT/DP < 10" is parsed as a division FORMAT / DP, GATK prints
         WARN JexlEngine - undefined variable FORMAT
     and the filter is silently never applied.
       DP in INFO   : --gatk-filter "LowDP=DP < 10"
       DP in FORMAT : see "Reaching FORMAT fields from a site-level filter"

  2. --gatk-genotype-filter (genotype level, result goes in FORMAT/FT)
     The expression is evaluated for each sample genotype, and FORMAT fields are
     visible by name (GQ, DP, ...):
       --gatk-genotype-filter "GT_LowDP=DP < 10"
       --gatk-genotype-filter "GT_LowGQ=GQ > 0 && GQ < 50.0"
     Genotypes matching the expression get the NAME in FORMAT/FT, the others get
     PASS. Genotypes are not changed (GT stays as is) unless
     --gatk-extra "--set-filtered-genotype-to-no-call" is given.

Reaching FORMAT fields from a site-level filter (FILTER column)
  The object vc gives access to the genotypes. For a single-sample VCF:
       --gatk-filter "LowDP=vc.getGenotype(0).getDP() < 10"
       --gatk-filter "LowGQ=vc.getGenotype(0).getGQ() < 30"
  vc.getGenotype(0) is the first sample, vc.getGenotype("SAMPLE_NAME") a given
  sample. Usual accessors: getDP(), getGQ(), getAD() (array), getPL() (array),
  getAnyAttribute("KEY") for other FORMAT keys.
  Other useful vc methods: vc.isSNP(), vc.isIndel(), vc.getNAlleles().
  Notes:
    - These vc expressions are not validated by this script: test them on a
      small VCF first.
    - With several samples, vc.getGenotype(0) only looks at the first one.
      The semantics (which sample? all? any?) must then be chosen explicitly.
    - If the field is missing (e.g. no DP in FORMAT), the expression may fail
      to evaluate: see "Missing values".
  If you only need a FILTER tag from a FORMAT field, bcftools can also do it
  (outside of this script):  bcftools filter -s LowDP -e 'FMT/DP<10' -m +

Missing values
  When a variable used in an expression is missing or undefined, GATK does not
  fail: the expression is considered false and the variant is not tagged.
  To tag variants with missing values instead, use
     --gatk-extra "--missing-values-evaluate-as-failing"
  An unexpected undefined variable warning in the GATK log (like FORMAT above)
  means that the filter is not doing what is expected.

Presets (--gatk-preset), thresholds from GATK hard-filtering recommendations
  snp_hard    SNP_QD (QD<2.0)  SNP_QUAL (QUAL<30.0)  SNP_SOR (SOR>3.0)
              SNP_FS (FS>60.0)  SNP_MQ (MQ<40.0)
              SNP_MQRankSum (MQRankSum<-12.5)  SNP_ReadPosRankSum (<-8.0)
  indel_hard  INDEL_QD (QD<2.0)  INDEL_QUAL (QUAL<30.0)  INDEL_FS (FS>200.0)
              INDEL_ReadPosRankSum (<-20.0)
  gq          genotype_GQ_filter_VeryVeryLow (GQ == 0)
              genotype_GQ_filter_VeryLow (GQ > 0 && GQ < 50.0)
  The snp_hard and indel_hard filters are prefixed by vc.isSNP() / vc.isIndel(),
  so each one only applies to its variant type. Presets can be combined with
  --gatk-filter and --gatk-genotype-filter. To change a threshold, edit the
  function add_gatk_preset in this script.

Execution
  - GATK does not read pipes: it works on temporary files (created next to the
    output, removed at the end of the script).
  - --gatk-stage post (default): bcftools steps first, then GATK. Tags are added
    on the already filtered variants (faster).
    --gatk-stage pre: GATK first, then bcftools. The new tags can then be used by
    the bcftools options, e.g. --filter PASS or --exclude 'FILTER~"SNP_QD"'.
  - If no bcftools operation is requested, GATK runs directly from input to output.
  - If the input has no variant, the GATK step is skipped with a warning.
  - Output .vcf / .vcf.gz is written by GATK, with its index (.idx / .tbi) next
    to it. Output .bcf is converted from a temporary .vcf.gz by bcftools.
  - --threads and --compress only apply to bcftools. VariantFiltration is
    single-threaded: use --java-options to tune memory, e.g.
    "-Xmx8g -XX:ParallelGCThreads=2".
  - --gatk accepts a jar (needs --java, or java in the PATH) or the gatk wrapper
    script (which handles java itself; --java-options is then given to it as
    --java-options).
  - The exact GATK command line is printed in the log.

-------------------------------------------------------------------------------
Examples
-------------------------------------------------------------------------------

  # Basic usage: input and output VCF files, optionally compressed
  $0 -i input.vcf -o output.vcf.gz

  # Exclude genotypes with 0/0 or missing calls, use multiple threads, and sort the output
  $0 -i input.vcf -o output.vcf \\
     --exclude-genotypes "0/0,./." \\
     --threads 8 --sort

  # Filter variants based on INFO and FORMAT fields, and apply custom filters
  $0 -i input.vcf.gz -o output.vcf.gz \\
     --exclude 'QUAL<30' \\
     --include 'INFO/DP>10' \\
     --filter 'PASS,.' \\
     --sort

  # Apply GATK hard-filtering presets and custom filters
  $0 -i input.vcf.gz -o output.vcf.gz \\
     --gatk /opt/gatk/gatk.jar --java /usr/bin/java --java-options "-Xmx8g" \\
     --gatk-preset snp_hard,indel_hard,gq \\
     --gatk-filter "LowDP=DP < 10" \\
     --gatk-genotype-filter "GT_LowDP=DP < 5"

  # DP in INFO -> FILTER column; DP/GQ in FORMAT -> FORMAT/FT
  $0 -i input.vcf.gz -o output.vcf.gz --gatk /opt/gatk/gatk.jar \\
     --gatk-filter "LowDP=DP < 10" \\
     --gatk-genotype-filter "GT_LowDP=DP < 10" \\
     --gatk-genotype-filter "GT_LowGQ=GQ > 0 && GQ < 50.0"

  # DP in FORMAT, single-sample VCF, tag in the FILTER column
  $0 -i input.vcf.gz -o output.vcf.gz --gatk /opt/gatk/gatk.jar \\
     --gatk-filter "LowDP=vc.getGenotype(0).getDP() < 10"

  # Tag first (GATK), then keep only PASS variants (bcftools)
  $0 -i input.vcf.gz -o output.vcf.gz --gatk /opt/gatk/gatk.jar \\
     --gatk-preset snp_hard,indel_hard --gatk-stage pre --filter PASS

  # Replace existing FILTER values and tag missing values as failing
  $0 -i input.vcf.gz -o output.vcf.gz --gatk /opt/gatk/gatk.jar \\
     --gatk-filter "LowQD=QD < 2.0" \\
     --gatk-extra "--invalidate-previous-filters --missing-values-evaluate-as-failing"

EOF
}

# -----------------------------
# GATK presets (hard-filtering recommendations from GATK best practices)
# vc.isSNP() / vc.isIndel() restrict each filter to the matching variant type.
# -----------------------------
add_gatk_preset() {
    case "$1" in
        snp_hard)
            GATK_FILTERS+=(
                "SNP_QD=vc.isSNP() && QD < 2.0"
                "SNP_QUAL=vc.isSNP() && QUAL < 30.0"
                "SNP_SOR=vc.isSNP() && SOR > 3.0"
                "SNP_FS=vc.isSNP() && FS > 60.0"
                "SNP_MQ=vc.isSNP() && MQ < 40.0"
                "SNP_MQRankSum=vc.isSNP() && MQRankSum < -12.5"
                "SNP_ReadPosRankSum=vc.isSNP() && ReadPosRankSum < -8.0"
            ) ;;
        indel_hard)
            GATK_FILTERS+=(
                "INDEL_QD=vc.isIndel() && QD < 2.0"
                "INDEL_QUAL=vc.isIndel() && QUAL < 30.0"
                "INDEL_FS=vc.isIndel() && FS > 200.0"
                "INDEL_ReadPosRankSum=vc.isIndel() && ReadPosRankSum < -20.0"
            ) ;;
        gq)
            GATK_GT_FILTERS+=(
                "genotype_GQ_filter_VeryVeryLow=GQ == 0"
                "genotype_GQ_filter_VeryLow=GQ > 0 && GQ < 50.0"
            ) ;;
        *)
            echo "Error: unknown GATK preset: $1 (available: snp_hard, indel_hard, gq)" >&2
            exit 1 ;;
    esac
}

check_filter_spec() {
    local spec="$1" label="$2" name expr
    if [[ "$spec" != *=* ]]; then
        echo "Error: $label must be formatted NAME=EXPRESSION: '$spec'" >&2
        exit 1
    fi
    name="${spec%%=*}"
    expr="${spec#*=}"
    if [[ -z "$name" || -z "$expr" ]]; then
        echo "Error: $label has an empty name or expression: '$spec'" >&2
        exit 1
    fi
    if ! [[ "$name" =~ ^[A-Za-z0-9_.+-]+$ ]]; then
        echo "Error: invalid filter name '$name' (allowed: letters, digits, _ . + -)" >&2
        exit 1
    fi
}

# -----------------------------
# Argument parsing
# -----------------------------
while [[ $# -gt 0 ]]; do
    case "$1" in
        -i|--input)
            INPUT="$2"; shift 2 ;;
        -o|--output)
            OUTPUT="$2"; shift 2 ;;
        -t|--threads)
            THREADS="$2"; shift 2 ;;
        -g|--exclude-genotypes)
            EXCLUDE_GENOTYPES="$2"; shift 2 ;;
        -e|--exclude)
            EXCLUDE="$2"; shift 2 ;;
        -I|--include)
            INCLUDE="$2"; shift 2 ;;
        -f|--filter)
            FILTER="$2"; shift 2 ;;
        -n|--norm)
            NORM="$2"; shift 2 ;;
        -c|--compress)
            COMPRESS="$2"; shift 2 ;;
        -s|--sort)
            SORT=true; shift ;;
        -h|--help)
            usage; exit 0 ;;
        -b|--bcftools)
            BCFTOOLS="$2"; shift 2 ;;
        --gatk)
            GATK="$2"; shift 2 ;;
        --java)
            JAVA="$2"; shift 2 ;;
        --java-options)
            JAVA_OPTIONS="$2"; shift 2 ;;
        --gatk-filter)
            GATK_FILTERS+=("$2"); shift 2 ;;
        --gatk-genotype-filter)
            GATK_GT_FILTERS+=("$2"); shift 2 ;;
        --gatk-filter-rename)
            GATK_FILTER_RENAME="$2"; shift 2 ;;
        --gatk-genotype-filter-rename)
            GATK_GENOTYPE_FILTER_RENAME="$2"; shift 2 ;;
        --gatk-preset)
            GATK_PRESETS="$2"; shift 2 ;;
        --gatk-stage)
            GATK_STAGE="$2"; shift 2 ;;
        --gatk-extra)
            GATK_EXTRA="$2"; shift 2 ;;
        *)
            echo "Unknown argument: $1" >&2
            usage
            exit 1 ;;
    esac
done

# -----------------------------
# Validation
# -----------------------------
if [[ -z "$INPUT" || -z "$OUTPUT" ]]; then
    echo "Error: --input and --output are required." >&2
    usage
    exit 1
fi

if [[ ! -f "$INPUT" ]]; then
    echo "Error: input file does not exist: $INPUT" >&2
    exit 1
fi

if ! [[ "$THREADS" =~ ^[1-9][0-9]*$ ]]; then
    echo "Error: threads must be a positive integer." >&2
    exit 1
fi

if ! [[ "$COMPRESS" =~ ^[1-9][0-9]*$ ]] && ! [[ -z "$COMPRESS" ]]; then
    echo "Error: compress must be a positive integer." >&2
    exit 1
fi

if [[ -z "$BCFTOOLS" ]] || ! command -v "$BCFTOOLS" >/dev/null 2>&1; then
    echo "Error: bcftools not found." >&2
    exit 1
fi

# GATK presets and filters
if [[ -n "$GATK_PRESETS" ]]; then
    IFS=',' read -ra _PRESETS <<< "$GATK_PRESETS"
    for p in "${_PRESETS[@]}"; do
        [[ -z "$p" ]] && continue
        add_gatk_preset "$p"
    done
fi

for spec in ${GATK_FILTERS[@]+"${GATK_FILTERS[@]}"}; do
    check_filter_spec "$spec" "--gatk-filter"
done
for spec in ${GATK_GT_FILTERS[@]+"${GATK_GT_FILTERS[@]}"}; do
    check_filter_spec "$spec" "--gatk-genotype-filter"
done

GATK_ENABLED=false
if (( ${#GATK_FILTERS[@]} + ${#GATK_GT_FILTERS[@]} > 0 )); then
    GATK_ENABLED=true
fi

if [[ "$GATK_STAGE" != "pre" && "$GATK_STAGE" != "post" ]]; then
    echo "Error: --gatk-stage must be 'pre' or 'post'." >&2
    exit 1
fi

if [[ "$GATK_ENABLED" == true ]]; then
    if [[ -z "$GATK" || ! -f "$GATK" ]]; then
        echo "Error: GATK not found, use --gatk (jar or wrapper): '$GATK'" >&2
        exit 1
    fi
    if [[ "$GATK" == *.jar ]] && { [[ -z "$JAVA" ]] || ! command -v "$JAVA" >/dev/null 2>&1; }; then
        echo "Error: java not found, use --java." >&2
        exit 1
    fi
fi

echo "compress: $COMPRESS"

# -----------------------------
# Build genotype exclusion expression
# -----------------------------
GENOTYPE_EXPR=""

if [[ -n "$EXCLUDE_GENOTYPES" ]]; then
    IFS=',' read -ra GENOTYPES <<< "$(echo "$EXCLUDE_GENOTYPES" | tr -d '"' | tr -d "'" )"

    for gt in "${GENOTYPES[@]}"; do
        [[ -z "$gt" ]] && continue

        if [[ -n "$GENOTYPE_EXPR" ]]; then
            GENOTYPE_EXPR+=" || "
        fi

        GENOTYPE_EXPR+="GT=\"$gt\""
    done
fi

# -----------------------------
# Input / output formats based on extension
# -----------------------------
if [[ "$INPUT" == *.vcf.gz ]]; then
    INPUT_TYPE="z"
elif [[ "$INPUT" == *.bcf ]]; then
    INPUT_TYPE="b"
elif [[ "$INPUT" == *.bcf.gz ]]; then
    INPUT_TYPE="b"
elif [[ "$INPUT" == *.vcf ]]; then
    INPUT_TYPE="v"
else
    echo "Error: unsupported input file extension: $INPUT" >&2
    exit 1
fi

if [[ "$OUTPUT" == *.vcf.gz ]]; then
    OUTPUT_TYPE="z"
elif [[ "$OUTPUT" == *.bcf ]]; then
    OUTPUT_TYPE="b"
elif [[ "$OUTPUT" == *.bcf.gz ]]; then
    OUTPUT_TYPE="b"
elif [[ "$OUTPUT" == *.vcf ]]; then
    OUTPUT_TYPE="v"
else
    echo "Error: unsupported output file extension: $OUTPUT" >&2
    exit 1
fi

# -----------------------------
# GATK helpers
# -----------------------------
cleanup() {
    if [[ -n "$TMP_DIR" && -d "$TMP_DIR" ]]; then
        rm -rf "$TMP_DIR"
    fi
}
trap cleanup EXIT

# run_gatk IN OUT : GATK VariantFiltration (OUT must be .vcf or .vcf.gz)
run_gatk() {
    local in="$1" out="$2" spec
    local -a cmd java_opts extra

    read -ra java_opts <<< "$JAVA_OPTIONS"
    if [[ "$GATK" == *.jar ]]; then
        cmd=("$JAVA" ${java_opts[@]+"${java_opts[@]}"} -jar "$GATK")
    else
        cmd=("$GATK")
        if [[ -n "$JAVA_OPTIONS" ]]; then
            cmd+=(--java-options "$JAVA_OPTIONS")
        fi
    fi

    cmd+=(VariantFiltration -V "$in" -O "$out")

    for spec in ${GATK_FILTERS[@]+"${GATK_FILTERS[@]}"}; do
        cmd+=(--filter-name "${spec%%=*}" --filter-expression "${spec#*=}")
    done
    for spec in ${GATK_GT_FILTERS[@]+"${GATK_GT_FILTERS[@]}"}; do
        cmd+=(--genotype-filter-name "${spec%%=*}" --genotype-filter-expression "${spec#*=}")
    done

    if [[ -n "$GATK_EXTRA" ]]; then
        read -ra extra <<< "$GATK_EXTRA"
        cmd+=("${extra[@]}")
    fi

    echo "Executing GATK: $(printf '%q ' "${cmd[@]}")"
    "${cmd[@]}"

    # Rename FILTER and FT annotations in the output VCF
    if [[ -n "$GATK_FILTER_RENAME" ]] || [[ -n "$GATK_GENOTYPE_FILTER_RENAME" ]]; then
        echo "Renaming/copy VCF filters (FORMAT->INFO/$GATK_FILTER_RENAME, FORMAT/FT->FORMAT/$GATK_GENOTYPE_FILTER_RENAME)"
        copy_vcf_filters "$out" "$out.renamed.vcf" "$GATK_FILTER_RENAME" "$GATK_GENOTYPE_FILTER_RENAME"
        mv "$out.renamed.vcf" "$out"
    fi

}


copy_vcf_filters() {
    local INPUT="$1"
    local OUTPUT="$2"
    local FILTER_TAG="${3:--}"
    local FT_TAG="${4:--}"

    local SRC HEADER ANNOTATED
    local -a ANNOTATION_COLUMNS=()

    local BCFTOOLS="${BCFTOOLS:-bcftools}"
    local TABIX="${TABIX:-tabix}"

    if [[ $# -lt 2 || $# -gt 4 ]]; then
        echo "Usage: copy_vcf_filters INPUT OUTPUT [FILTER_TAG|-] [FT_TAG|-]" >&2
        return 1
    fi

    if [[ ! -f "$INPUT" ]]; then
        echo "ERROR: Input VCF not found: $INPUT" >&2
        return 1
    fi

    # Validate tag names
    for TAG in "$FILTER_TAG" "$FT_TAG"; do
        if [[ "$TAG" != "-" && ! "$TAG" =~ ^[A-Za-z_][A-Za-z0-9_.]*$ ]]; then
            echo "ERROR: Invalid VCF tag name: $TAG" >&2
            return 1
        fi
    done

    SRC="$INPUT.tmp.$RANDOM.source.vcf.gz"
    HEADER="$INPUT.tmp.$RANDOM.header.txt"
    ANNOTATED="$INPUT.tmp.$RANDOM.annotated.vcf.gz"

    # Normalize and index input
    "$BCFTOOLS" view -Oz -o "$SRC" "$INPUT" || return 1
    "$TABIX" -f -p vcf "$SRC" || return 1

    : > "$HEADER"


    # FILTER -> INFO
    if [[ "$FILTER_TAG" != "-" ]]; then
        ANNOTATION_COLUMNS+=("INFO/${FILTER_TAG}:=FILTER")

        printf '##INFO=<ID=%s,Number=.,Type=String,Description="Original VCF FILTER annotation">\n' \
            "$FILTER_TAG" >> "$HEADER"
    fi

    # FORMAT/FT -> FORMAT/<FT_TAG>, if FT tag exists in the VCF header
    if [[ "$FT_TAG" != "-" ]] && (($("$BCFTOOLS" view -h "$SRC" | grep '^##FORMAT=<ID=FT,' -c))); then
        ANNOTATION_COLUMNS+=("FORMAT/${FT_TAG}:=FORMAT/FT")

        printf '##FORMAT=<ID=%s,Number=1,Type=String,Description="Original FORMAT FT annotation">\n' \
            "$FT_TAG" >> "$HEADER"
    fi

    # Copy annotations
    if [[ ${#ANNOTATION_COLUMNS[@]} -gt 0 ]]; then
        local COLUMN_LIST
        COLUMN_LIST=$(IFS=,; echo "${ANNOTATION_COLUMNS[*]}")

        "$BCFTOOLS" annotate \
            -a "$SRC" \
            -h "$HEADER" \
            -c "$COLUMN_LIST" \
            -Oz -o "$ANNOTATED" "$SRC" || return 1
    else
        cp "$SRC" "$ANNOTATED" || return 1
    fi

    # Output
    if [[ "$OUTPUT" == *.vcf.gz || "$OUTPUT" == *.vcf.bgz ]]; then
        mv "$ANNOTATED" "$OUTPUT" || return 1
        "$TABIX" -f -p vcf "$OUTPUT" || return 1
    else
        "$BCFTOOLS" view -Ov -o "$OUTPUT" "$ANNOTATED" || return 1
    fi

    # Clean
    rm -f "$SRC" "$HEADER" "$ANNOTATED"

}


# index VCF if needed with gatk
index_vcf() {
    local in="$1"
    local -a cmd java_opts extra

    if [[ "$in" == *.vcf || "$in" == *.vcf.gz ]]; then
        if [[ ! -f "$in.tbi" ]]; then

            read -ra java_opts <<< "$JAVA_OPTIONS"
            if [[ "$GATK" == *.jar ]]; then
                cmd=("$JAVA" ${java_opts[@]+"${java_opts[@]}"} -jar "$GATK")
            else
                cmd=("$GATK")
                if [[ -n "$JAVA_OPTIONS" ]]; then
                    cmd+=(--java-options "$JAVA_OPTIONS")
                fi
            fi

            cmd+=(IndexFeatureFile -I "$in")
            echo "Executing GATK: $(printf '%q ' "${cmd[@]}")"
            "${cmd[@]}"

            #gatk IndexFeatureFile -I "$in"

        fi
    fi
}

# gatk_to_output IN : run GATK from IN to the final OUTPUT (converts to BCF if needed)
gatk_to_output() {
    local in="$1"
    # If vcf $in not indexed, index it
    index_vcf "$in"
    # Run GATK and convert to the desired output format if needed
    if [[ "$OUTPUT_TYPE" == "b" ]] || [[ "$OUTPUT_TYPE" == "z" ]]; then
        run_gatk "$in" "$TMP_DIR/gatk_out.vcf.gz"
        local -a conv=("$BCFTOOLS" view --threads "$THREADS" -O "$OUTPUT_TYPE")
        if [[ -n "$COMPRESS" ]]; then
            conv+=(-l "$COMPRESS")
        fi
        "${conv[@]}" -o "$OUTPUT" "$TMP_DIR/gatk_out.vcf.gz"
    else
        run_gatk "$in" "$OUTPUT"
    fi
}

# -----------------------------
# Check if empty VCF - without variants
# -----------------------------
IS_EMPTY=false
NB_VARIANTS=$($BCFTOOLS view -H "$INPUT" | grep -vc '^#' || true)
if [[ "$NB_VARIANTS" -eq 0 ]]; then
    IS_EMPTY=true
fi

BCFTOOLS_OPS=false
if [[ -n "$GENOTYPE_EXPR" || -n "$EXCLUDE" || -n "$INCLUDE" || -n "$FILTER" || -n "$NORM" || "$SORT" == true ]]; then
    BCFTOOLS_OPS=true
fi

# -----------------------------
# GATK plan
# -----------------------------
GATK_RUN=false
if [[ "$GATK_ENABLED" == true ]]; then
    if [[ "$IS_EMPTY" == true ]]; then
        echo "Warning: input VCF contains no variants, GATK VariantFiltration skipped." >&2
    else
        GATK_RUN=true
        TMP_DIR=$(mktemp -d "${OUTPUT}.tmp.XXXXXX")
    fi
fi

SKIP_BCFTOOLS=false
PIPE_OUT="$OUTPUT"
PIPE_TYPE="$OUTPUT_TYPE"
ORIGINAL_INPUT="$INPUT"

if [[ "$GATK_RUN" == true ]]; then
    if [[ "$BCFTOOLS_OPS" == false ]]; then
        # Only GATK: no need to go through bcftools
        SKIP_BCFTOOLS=true
    elif [[ "$GATK_STAGE" == "pre" ]]; then
        run_gatk "$INPUT" "$TMP_DIR/gatk_pre.vcf.gz"
        INPUT="$TMP_DIR/gatk_pre.vcf.gz"
        INPUT_TYPE="z"
    else
        PIPE_OUT="$TMP_DIR/bcftools_out.vcf.gz"
        PIPE_TYPE="z"
    fi
fi

# -----------------------------
# Build bcftools pipeline
# -----------------------------
CMD=""

if [[ "$SKIP_BCFTOOLS" == false ]]; then

    # Initial command
    CMD="$BCFTOOLS view --threads $THREADS -Ou"

    if [[ "$IS_EMPTY" == true ]]; then

        # Input VCF contains no variants, just output as is (with compression if applicable)
        echo "Warning: input VCF contains no variants: $INPUT" >&2
        CMD+=" \"$INPUT\" -O $PIPE_TYPE -o \"$PIPE_OUT\""

    else

        # Apply genotype exclusion if specified
        if [[ -n "$GENOTYPE_EXPR" ]]; then
            CMD+=" -e '$GENOTYPE_EXPR'"
        fi

        # Add input file to command
        CMD+=" \"$INPUT\" "

        # Apply custom exclusion if specified
        if [[ -n "$EXCLUDE" ]]; then
            CMD+=" | $BCFTOOLS view --threads $THREADS -e '$EXCLUDE' -Ou"
        fi

        # Apply inclusion if specified
        if [[ -n "$INCLUDE" ]]; then
            CMD+=" | $BCFTOOLS view --threads $THREADS -i '$INCLUDE' -Ou"
        fi

        # Apply FILTER selection if specified
        if [[ -n "$FILTER" ]]; then
            CMD+=" | $BCFTOOLS view --threads $THREADS -f '$FILTER' -Ou"
        fi

        # Apply normalization if specified
        if [[ -n "$NORM" ]]; then
            CMD+=" | $BCFTOOLS norm --threads $THREADS $NORM -Ou"
        fi

        # Apply sorting if specified
        if [[ "$SORT" == true ]]; then
            CMD+=" | $BCFTOOLS sort -T \"$PIPE_OUT.$RANDOM.sort\""
        fi

        # Determine final output command based on applied filters and sorting
        if [[ "$BCFTOOLS_OPS" == false ]]; then
            if [[ "$INPUT_TYPE" == "$PIPE_TYPE" ]]; then
                CMD="cp \"$INPUT\" \"$PIPE_OUT\""
            else
                CMD+=" -O $PIPE_TYPE -o \"$PIPE_OUT\""
                if [[ -n "$COMPRESS" ]]; then
                    CMD+=" -l $COMPRESS"
                fi
            fi
        else
            CMD+=" | $BCFTOOLS view --threads $THREADS -O $PIPE_TYPE -o \"$PIPE_OUT\""
            if [[ -n "$COMPRESS" ]]; then
                CMD+=" -l $COMPRESS"
            fi
        fi

    fi
fi

# -----------------------------
# Execute
# -----------------------------
echo "Input:  $ORIGINAL_INPUT"
echo "Output: $OUTPUT"
echo "Threads: $THREADS"
echo "Genotype exclusion: ${GENOTYPE_EXPR:-none}"
echo "Custom exclusion: ${EXCLUDE:-none}"
echo "Inclusion: ${INCLUDE:-none}"
echo "Filter: ${FILTER:-none}"
echo "Normalization: ${NORM:-none}"
echo "Compress: ${COMPRESS:-none}"
echo "Sort: $SORT"
echo "GATK VariantFiltration: $GATK_RUN (stage: $GATK_STAGE)"
echo "GATK FILTER tags: ${#GATK_FILTERS[@]}"
echo "GATK FORMAT/FT tags: ${#GATK_GT_FILTERS[@]}"

if [[ "$SKIP_BCFTOOLS" == false ]]; then
    echo "Executing command: $CMD"
    if [[ -z "$CMD" ]]; then
        echo "Error: No command to execute" >&2
        exit 1
    fi

    if ! eval "$CMD"; then
        echo "Error: Command failed" >&2
        exit 1
    fi
fi

# GATK step after bcftools (or alone if no bcftools operation requested)
if [[ "$GATK_RUN" == true ]]; then
    if [[ "$SKIP_BCFTOOLS" == true ]]; then
        gatk_to_output "$INPUT"
    elif [[ "$GATK_STAGE" == "post" ]]; then
        gatk_to_output "$PIPE_OUT"
    else
        # "pre": bcftools already wrote the final output
        :
    fi
fi

echo "Done: $OUTPUT"
exit 0