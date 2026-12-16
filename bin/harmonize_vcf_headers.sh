#!/bin/bash
# Usage: harmonize_vcf_headers.sh <list_vcf> <out_prefix> [bcftools] [threads]
# Generates <out_prefix>.list: same list (same order) with harmonized headers
set -euo pipefail
LIST=$1; PREFIX=$2; BCFTOOLS=${3:-bcftools}; THREADS=${4:-1}

# 1. Dump headers
i=0
while read -r vcf; do
  i=$((i+1))
  $BCFTOOLS view -h "$vcf" > "$PREFIX.h$i.txt"
done < "$LIST"
N=$i

# 2. Table of resolved definitions (kind, ID, Number, Type)
cat "$PREFIX".h*.txt | awk '
  /^##(INFO|FORMAT)=<ID=/ {
    kind = ($0 ~ /^##INFO=/) ? "INFO" : "FORMAT"
    match($0,/ID=[^,>]*/);      id  = substr($0,RSTART+3,RLENGTH-3)
    match($0,/,Number=[^,>]*/); num = substr($0,RSTART+8,RLENGTH-8)
    match($0,/,Type=[^,>]*/);   typ = substr($0,RSTART+6,RLENGTH-6)
    k = kind SUBSEP id
    if (!(k in N)) { N[k]=num; T[k]=typ; next }
    if (N[k] != num) N[k] = "."
    if (T[k] != typ) {
      if ((T[k]=="Integer" && typ=="Float") || (T[k]=="Float" && typ=="Integer")) T[k]="Float"
      else T[k]="String"
    }
  }
  END { for (k in N) { split(k,a,SUBSEP); print a[1] "\t" a[2] "\t" N[k] "\t" T[k] } }
' > "$PREFIX.resolved.tsv"

# 3. Rewrite headers + reheader only if necessary
: > "$PREFIX.list"
i=0
while read -r vcf; do
  i=$((i+1))
  awk -F'\t' 'NR==FNR { N[$1 SUBSEP $2]=$3; T[$1 SUBSEP $2]=$4; next }
    /^##(INFO|FORMAT)=<ID=/ {
      kind = ($0 ~ /^##INFO=/) ? "INFO" : "FORMAT"
      match($0,/ID=[^,>]*/); id = substr($0,RSTART+3,RLENGTH-3)
      k = kind SUBSEP id
      sub(/,Number=[^,>]*/, ",Number=" N[k])
      sub(/,Type=[^,>]*/,   ",Type="   T[k])
    }
    { print }' "$PREFIX.resolved.tsv" "$PREFIX.h$i.txt" > "$PREFIX.h$i.new.txt"

  if cmp -s "$PREFIX.h$i.txt" "$PREFIX.h$i.new.txt"; then
    echo "$vcf" >> "$PREFIX.list"
  else
    out="$PREFIX.$i.vcf.gz"
    $BCFTOOLS reheader --threads "$THREADS" -h "$PREFIX.h$i.new.txt" -o "$out" "$vcf"
    $BCFTOOLS index -t "$out"
    echo "$out" >> "$PREFIX.list"
  fi
done < "$LIST"