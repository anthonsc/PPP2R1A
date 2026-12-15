#!/usr/bin/env bash
set -euo pipefail

# Configure these paths.
VEP_CACHE="/path/to/vep/cache"
GRCH37_FASTA="/path/to/GRCh37.fa"

# Optional: configure all three to enable SpliceAI annotations.
VEP_PLUGINS="/path/to/VEP_plugins"
SPLICEAI_SNV="/path/to/spliceai_scores.raw.snv.hg19.vcf.gz"
SPLICEAI_INDEL="/path/to/spliceai_scores.raw.indel.hg19.vcf.gz"

PLUGIN_ARGS=()

if [[ -f "$SPLICEAI_SNV" && -f "$SPLICEAI_INDEL" ]]; then
    PLUGIN_ARGS=(
        --dir_plugins "$VEP_PLUGINS"
        --plugin "SpliceAI,snv=${SPLICEAI_SNV},indel=${SPLICEAI_INDEL},split_output=1"
    )
else
    echo "SpliceAI files not found; annotating consequences without SpliceAI." >&2
fi

for GENE in PPP2R1A BRCA1; do
    INPUT="results/${GENE}/${GENE}.GRCh37.split.vcf.gz"
    OUTPUT="results/${GENE}/${GENE}.GRCh37.vep.vcf.gz"

    vep \
        --input_file "$INPUT" \
        --output_file "$OUTPUT" \
        --format vcf \
        --vcf \
        --compress_output bgzip \
        --offline \
        --cache \
        --dir_cache "$VEP_CACHE" \
        --assembly GRCh37 \
        --fasta "$GRCH37_FASTA" \
        --symbol \
        --canonical \
        --biotype \
        --allele_number \
        --no_stats \
        --force_overwrite \
        "${PLUGIN_ARGS[@]}"

    bcftools index -f -t "$OUTPUT"
done
