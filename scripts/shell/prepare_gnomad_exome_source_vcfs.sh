#!/usr/bin/env bash

# ============================================================
# Script Name: prepare_gnomad_exome_source_vcfs.sh
# Author: Maha Jahangir (CRLB-GMEL)
# Date: 2026-12-21
# Purpose: Prepare normalized gnomAD v4.1 exome source VCFs
# IMPORTANT: Original source files are not modified.
# ============================================================

set -euo pipefail

if [[ $# -lt 3 ]]; then
    echo "Usage: $0 RAW_VCF_DIR HG38_FASTA OUTDIR [CHROMOSOMES]"
    exit 1
fi

RAW_DIR="$1"
FASTA="$2"
OUTDIR="$3"

shift 3

BCFTOOLS="${RVEX_BCFTOOLS:-bcftools}"

[[ -d "$RAW_DIR" ]]
[[ -s "$FASTA" ]]
[[ -s "${FASTA}.fai" ]]

command -v "$BCFTOOLS" >/dev/null

mkdir -p "$OUTDIR"

if [[ $# -eq 0 ]]; then
    set -- {1..22}
fi

for CHR in "$@"; do

    [[ "$CHR" =~ ^([1-9]|1[0-9]|2[0-2])$ ]]

    (
        echo
        echo "===== CHROMOSOME $CHR ====="

        RAW="$RAW_DIR/gnomad.exomes.v4.1.sites.chr${CHR}.vcf.bgz"

        NAME="gnomad.renamed.autosomes.PASS.indelaligned.multiallelicbreak.exomes.v4.1.sites.chr${CHR}.vcf.bgz"

        FINAL="$OUTDIR/$NAME"

        [[ -s "$RAW" ]]
        [[ ! -e "$FINAL" ]]
        [[ ! -e "${FINAL}.tbi" ]]

        TEMP=$(mktemp -d "$OUTDIR/.chr${CHR}.XXXXXX")

        trap 'rm -rf -- "$TEMP"' EXIT

        PASS="$TEMP/pass.vcf.bgz"
        NORM="$TEMP/normalized.vcf.bgz"
        RENAMED="$TEMP/$NAME"

        echo "Step 1: PASS filtering"

        "$BCFTOOLS" view \
            -e 'ALT="*" || FILTER!="PASS"' \
            -Oz \
            -o "$PASS" \
            "$RAW"

        "$BCFTOOLS" index -t "$PASS"

        echo "Step 2: Normalize and split multiallelics"

        "$BCFTOOLS" norm \
            --fasta-ref "$FASTA" \
            --multiallelics - \
            -Oz \
            -o "$NORM" \
            "$PASS"

        "$BCFTOOLS" index -t "$NORM"

        echo "Step 3: Standardize chromosome names"

        printf "chr%s\t%s\n" "$CHR" "$CHR" \
            > "$TEMP/rename.tsv"

        "$BCFTOOLS" annotate \
            --rename-chrs "$TEMP/rename.tsv" \
            -Oz \
            -o "$RENAMED" \
            "$NORM"

        "$BCFTOOLS" index -t "$RENAMED"

        "$BCFTOOLS" view -h "$RENAMED" \
            > "$TEMP/header.txt"

        for FIELD in \
            AF_nfe AF_afr AF_sas AF_eas AF_amr \
            AF_asj AF_fin AF_mid AF_remaining
        do

            grep -q "^##INFO=<ID=${FIELD}," \
                "$TEMP/header.txt" || {
                    echo "Missing INFO field: $FIELD"
                    exit 1
                }

        done

        [[ -s "$RENAMED" ]]
        [[ -s "${RENAMED}.tbi" ]]

        mv "$RENAMED" "$FINAL"
        mv "${RENAMED}.tbi" "${FINAL}.tbi"

        echo "[PASS] Chromosome $CHR prepared"

    )

done

echo
echo "===== SOURCE VCF PREPARATION COMPLETE ====="

