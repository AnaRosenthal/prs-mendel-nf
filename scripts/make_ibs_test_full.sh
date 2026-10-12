#!/usr/bin/env bash
# Build the input of the 22-chromosome test (profile test_full): 10 IBS samples,
# one array-like VCF per chromosome, joined in numeric order, plus a samplesheet.
# Run it from the repository root (it takes about 1 hour).
# Usage: bash scripts/make_ibs_test_full.sh [output_dir]
set -euo pipefail

OUT=${1:-test_runs/ibs_chr1-22}
mkdir -p "$OUT"

for c in $(seq 1 22); do
    OUT_VCF="$OUT/ibs_chr${c}_array.vcf" bash scripts/make_ibs_test_vcf.sh "$c"
done

# Join in numeric order (the files do not overlap, so no index is needed)
bcftools concat -Ov -o "$OUT/ibs_chr1-22_array.vcf" \
    $(for c in $(seq 1 22); do echo "$OUT/ibs_chr${c}_array.vcf"; done)
rm "$OUT"/ibs_chr{1..22}_array.vcf

# Sampleset names only allow [A-Za-z0-9-]
printf 'sampleset,vcf\nibs-chr1-22,ibs_chr1-22_array.vcf\n' > "$OUT/samplesheet_ibs_chr1-22.csv"
echo "Created $OUT/ibs_chr1-22_array.vcf and $OUT/samplesheet_ibs_chr1-22.csv"
