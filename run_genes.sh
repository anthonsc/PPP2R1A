#!/usr/bin/env bash
set -euo pipefail

TOKEN_FILE="/path/to/gdc-user-token.txt"

# Leave blank unless you need a sample-to-case mapping TSV.
SAMPLE_CASE_MAP=""

EXTRA_ARGS=()
if [[ -n "$SAMPLE_CASE_MAP" ]]; then
    EXTRA_ARGS+=(--sample-case-map "$SAMPLE_CASE_MAP")
fi

for GENE in PPP2R1A BRCA1; do
    python extract_ppp2r1a.py \
        --gene "$GENE" \
        --token-file "$TOKEN_FILE" \
        --out "results/${GENE}" \
        "${EXTRA_ARGS[@]}"
done

python compare_gene_results.py
