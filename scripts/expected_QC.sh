#!/usr/bin/env bash
# Independent check of the QC step.
# Run from the repository root after running the pipeline with -profile test,docker.
# Expected values are computed with bcftools only (not PLINK2).

export LC_ALL=C    # same sort order for sort, comm and diff

DEDUP=$(find work -name "synthetic-grch38.deduplicated.vcf.gz" | head -1)
QC=results/qc/synthetic-grch38.qc.vcf.gz

echo "--- Missing rate per sample in the input (only SAMPLE_10 should exceed 0.05)"
bcftools query -f '[%SAMPLE\t%GT\n]' "$DEDUP" \
    | awk '{n[$1]++; if ($2=="./.") m[$1]++} END {for (s in n) printf "%s\t%.3f\n", s, m[s]/n[s]}' | sort

echo "--- Expected number of variants after QC (computed with bcftools)"
bcftools view -s ^SAMPLE_10 "$DEDUP" | bcftools view -i 'F_MISSING<=0.05 && MAC>0' -H | wc -l

echo "--- Observed in the QC VCF"
echo "samples: $(bcftools query -l "$QC" | wc -l)   (expected 9)"
echo "SAMPLE_10 present: $(bcftools query -l "$QC" | grep -c SAMPLE_10)   (expected 0)"
echo "variants: $(bcftools view -H "$QC" | wc -l)   (must equal the expected number above)"

echo "--- Fidelity checks"
echo "first contigs: $(bcftools view -H "$QC" | cut -f1 | uniq | head -3 | tr '\n' ' ')  (expected chr1 chr2 chr3)"
echo "first samples: $(bcftools query -l "$QC" | head -3 | tr '\n' ' ')  (expected SAMPLE_01 SAMPLE_02 SAMPLE_03)"
echo "first IDs: $(bcftools query -f '%ID\n' "$QC" | head -2 | tr '\n' ' ')  (expected snp_chr..._POS)"
echo "contig header lines: $(bcftools view -h "$QC" | grep -c '^##contig')   (expected 22)"
echo "GT header line: $(bcftools view -h "$QC" | grep -c '^##FORMAT=<ID=GT')   (expected 1)"

echo "variants with different CHROM/POS/REF/ALT than the input (expected 0):"
comm -13 <(bcftools query -f '%CHROM\t%POS\t%REF\t%ALT\n' "$DEDUP" | sort) \
         <(bcftools query -f '%CHROM\t%POS\t%REF\t%ALT\n' "$QC" | sort) | wc -l

if diff <(bcftools view -s ^SAMPLE_10 "$DEDUP" | bcftools view -T <(bcftools query -f '%CHROM\t%POS\n' "$QC") -H | cut -f1,2,4,5,10-) \
        <(bcftools view -H "$QC" | cut -f1,2,4,5,10-) > /dev/null; then
    echo "genotypes identical to the input (excluding SAMPLE_10): OK"
else
    echo "WARNING: genotypes differ from the input"
fi

echo "--- PLINK2 report"
grep -hiE "removed|remaining|loaded" results/qc/logs/*.log
