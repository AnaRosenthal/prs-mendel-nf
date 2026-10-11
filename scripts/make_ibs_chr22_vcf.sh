#!/usr/bin/env bash
# Build a realistic test VCF (GRCh38, one chromosome, chr22 by default) from the 1000 Genomes high-coverage panel.
#
# - 10 unrelated IBS (Iberian) samples
# - about 1 common SNP every 4 kb (array-like density), unphased genotypes
# - defects injected on purpose: strand flips, allele switches and duplicated records
#
# Usage (from the repository root, after running scripts/download_references.sh):
#   bash scripts/make_ibs_chr22_vcf.sh [chromosome number, default 22]

set -euo pipefail
CHR=${1:-22}   # chromosome number
export LC_ALL=C

PANEL=references/panel/1kGP_high_coverage_Illumina.chr${CHR}.filtered.SNV_INDEL_SV_phased_panel.vcf.gz
META=references/metadata/20130606_g1k_3202_samples_ped_population.txt
OUT_VCF=${OUT_VCF:-test_data/ibs_chr${CHR}_array.vcf}
OUT_SAMPLES=test_data/ibs_test_samples.txt
TMP=$(mktemp -d)

# 1. Select 10 IBS founders (no parents in the pedigree file).
#    Founders are not related to each other through the pedigree.
awk 'FNR>1 && $6=="IBS" && $3==0 && $4==0 {print $2}' "$META" | head -10 > "$OUT_SAMPLES"

if [ "$(wc -l < "$OUT_SAMPLES")" -ne 10 ]; then
    echo "ERROR: expected 10 samples but found $(wc -l < "$OUT_SAMPLES")" >&2
    exit 1
fi

# 2. Select common SNPs at least 4 kb apart (array-like density)
bcftools query -i 'TYPE="snp" && AF>=0.05 && AF<=0.95' -f '%ID\t%POS\n' "$PANEL" \
    | awk -F'\t' -v min=4000 'BEGIN {last=-1000000000} $2-last>=min {print $1; last=$2}' \
    > "$TMP/array_site_ids.txt"

# 3. Extract those sites for the 10 samples, remove INFO, set array-style IDs and unphase genotypes
bcftools view -S "$OUT_SAMPLES" -i 'ID=@'"$TMP"'/array_site_ids.txt' "$PANEL" \
    | bcftools annotate -x INFO --set-id 'array_%CHROM\_%POS' \
    | sed '/^#/! {s#|#/#g; s#1/0#0/1#g}' \
    > "$TMP/clean.vcf"

# 4. Inject defects (the counts are printed at the end)
awk -F'\t' -v OFS='\t' '
BEGIN { comp["A"]="T"; comp["T"]="A"; comp["C"]="G"; comp["G"]="C" }
/^#/ { print; next }
{
    n++
    ref = $4; alt = $5
    ambiguous = (ref=="A" && alt=="T") || (ref=="T" && alt=="A") || (ref=="C" && alt=="G") || (ref=="G" && alt=="C")
    if (!ambiguous) {
        k++
        if (k % 100 == 7) {
            # strand flip: both alleles are complemented
            $4 = comp[ref]; $5 = comp[alt]; flips++
        } else if (k % 100 == 57) {
            # allele switch: REF and ALT are swapped and the genotypes are recoded
            $4 = alt; $5 = ref
            for (i = 10; i <= NF; i++) {
                gsub(/0/, "X", $i); gsub(/1/, "0", $i); gsub(/X/, "1", $i); gsub(/1\/0/, "0/1", $i)
            }
            switches++
        }
    }
    print
    if (n % 3000 == 1) { print; dups++ }    # exact duplicated record
}
END {
    printf "strand flips: %d\nallele switches: %d\nduplicated records: %d\ntotal records: %d\n", flips, switches, dups, n + dups > "/dev/stderr"
}' "$TMP/clean.vcf" > "$OUT_VCF"

rm -r "$TMP"
echo "Created $OUT_VCF and $OUT_SAMPLES"
