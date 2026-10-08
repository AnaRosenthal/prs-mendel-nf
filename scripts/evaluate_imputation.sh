#!/usr/bin/env bash
# Evaluate the imputation accuracy using the known genotypes of the test samples.
#
# For the SNPs that were NOT in the array, the imputed dosage (DS) is compared with the true
# genotype taken from the original reference panel. Accuracy is the squared correlation (r2)
# between true and imputed dosages, per minor allele frequency (MAF) bin. Dosages are centred
# on the expected value (2 x alternative allele frequency), so that predicting the obvious is not rewarded.
#
# Usage: evaluate_imputation.sh <imputed.vcf.gz> <original_panel.vcf.gz> <test_samples.txt> <typed.vcf.gz> <output.tsv> [min_r2]
#   imputed.vcf.gz         output of the imputation (with the DS field)
#   original_panel.vcf.gz  the ORIGINAL panel, which contains the true genotypes of the test samples
#   test_samples.txt       one sample name per line
#   typed.vcf.gz           the array variants used as input (they are excluded from the evaluation)

set -euo pipefail
export LC_ALL=C

IMPUTED=$1
TRUTH=$2
SAMPLES=$3
TYPED=$4
OUTPUT=$5
MIN_R2=${6:-0}    # only imputed variants with INFO/R2 >= min_r2 are evaluated

TMP=$(mktemp -d)
trap 'rm -r "$TMP"' EXIT

# The samples must be in the same order in both files
bcftools query -l "$IMPUTED" > "$TMP/order_imputed.txt"
bcftools view -h -S "$SAMPLES" "$TRUTH" | bcftools query -l > "$TMP/order_truth.txt"
if ! diff -q "$TMP/order_imputed.txt" "$TMP/order_truth.txt" > /dev/null; then
    echo "ERROR: the sample order differs between the imputed VCF and the true genotypes" >&2
    exit 1
fi

# Array variants (excluded from the evaluation)
bcftools query -f '%CHROM:%POS:%REF:%ALT\n' "$TYPED" > "$TMP/typed_sites.txt"

# True genotypes and alternative allele frequency (SNPs only)
bcftools query -S "$SAMPLES" -i 'TYPE="snp"' \
    -f '%CHROM:%POS:%REF:%ALT\t%INFO/AF[\t%GT]\n' "$TRUTH" > "$TMP/truth.tsv"

# Imputed dosages
bcftools query -i "INFO/R2>=${MIN_R2}" -f '%CHROM:%POS:%REF:%ALT[\t%DS]\n' "$IMPUTED" > "$TMP/imputed.tsv"

awk -F'\t' -v OFS='\t' -v typed_file="$TMP/typed_sites.txt" -v truth_file="$TMP/truth.tsv" '
BEGIN {
    n_bins = split("0.001 0.005 0.01 0.05 0.5", upper, " ")
    label[1] = "(0,0.001]"; label[2] = "(0.001,0.005]"; label[3] = "(0.005,0.01]"
    label[4] = "(0.01,0.05]"; label[5] = "(0.05,0.5]"
}
FILENAME == typed_file { typed[$1] = 1; next }
FILENAME == truth_file {
    alt_freq[$1] = $2
    dosages = ""
    for (i = 3; i <= NF; i++) {
        split($i, g, /[|\/]/)
        dosages = dosages (i > 3 ? "," : "") (g[1] + g[2])
    }
    truth[$1] = dosages
    next
}
{
    key = $1
    if (key in typed)    { n_typed++;    next }
    if (!(key in truth)) { n_no_truth++; next }   # indels and other non-SNP records
    p = alt_freq[key]
    maf = (p > 0.5) ? 1 - p : p
    b = 1
    while (b < n_bins && maf > upper[b]) b++
    split(truth[key], t, ",")
    for (i = 2; i <= NF; i++) {
        x = t[i - 1] - 2 * p
        y = $i - 2 * p
        n[b]++; sx[b] += x; sy[b] += y; sxx[b] += x * x; syy[b] += y * y; sxy[b] += x * y
    }
    n_variants[b]++
    n_evaluated++
}
END {
    print "maf_bin", "n_variants", "n_genotypes", "r2"
    for (b = 1; b <= n_bins; b++) {
        vx = n[b] * sxx[b] - sx[b] * sx[b]
        vy = n[b] * syy[b] - sy[b] * sy[b]
        r2 = (vx > 0 && vy > 0) ? (n[b] * sxy[b] - sx[b] * sy[b])^2 / (vx * vy) : "NA"
        print label[b], n_variants[b] + 0, n[b] + 0, r2
    }
    printf "SNPs evaluated: %d | array variants skipped: %d | non-SNP records skipped: %d\n", \
        n_evaluated, n_typed, n_no_truth > "/dev/stderr"
}' "$TMP/typed_sites.txt" "$TMP/truth.tsv" "$TMP/imputed.tsv" > "$OUTPUT"

cat "$OUTPUT"
