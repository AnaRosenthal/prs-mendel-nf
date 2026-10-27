#!/usr/bin/env bash
# Independent check of the PRS computed by pgsc_calc (use it with test data).
#
# For every sample: PRS = sum over the variants matched by pgsc_calc of
#   effect_weight * dosage of the effect allele.
# It is computed with bcftools and awk, joining variants by CHROM:POS:REF:ALT
# (never by the ID column), and compared with the SUM column of pgsc_calc.
#
# Usage:
#   bash scripts/verify_prs.sh IMPUTED_FILTERED_VCF SCOREFILE AGGREGATED_SCORES
#   SHOW_SAMPLES=1 bash scripts/verify_prs.sh ...   (one line per sample)
#
# Tolerance, fixed in advance: 1e-5 (absolute difference).
# Do not use SHOW_SAMPLES=1 with real cohorts: it prints the PRS of each sample.

set -euo pipefail

vcf="$1"
scorefile="$2"
aggregated="$3"
tolerance="1e-5"
show_samples="${SHOW_SAMPLES:-0}"

work=$(mktemp -d)
trap 'rm -rf "$work"' EXIT

# 1) PRS of each sample, in the order of the VCF samples
awk -F'\t' '
    NR == FNR {
        if (FNR > 1) { effect[$1] = $2; weight[$1] = $3 }
        next
    }
    {
        chrom = $1
        sub(/^chr/, "", chrom)
        key = chrom ":" $2 ":" $3 ":" $4
        if (!(key in weight)) next
        used++
        n = NF - 4
        for (i = 5; i <= NF; i++) {
            if (effect[key] == $4)      dose = $i
            else if (effect[key] == $3) dose = 2 - $i
            else { bad++; continue }
            sum[i - 4] += weight[key] * dose
        }
    }
    END {
        for (i = 1; i <= n; i++) printf "%.10f\n", sum[i]
        printf "%d\n", used > "/dev/stderr"
        printf "%d\n", bad > "/dev/stderr"
    }
' <(zcat "$scorefile") \
  <(bcftools query -f '%CHROM\t%POS\t%REF\t%ALT[\t%DS]\n' "$vcf") \
  > "$work/sums.txt" 2> "$work/counts.txt"

paste <(bcftools query -l "$vcf") "$work/sums.txt" > "$work/independent.txt"

used=$(sed -n '1p' "$work/counts.txt")
bad=$(sed -n '2p' "$work/counts.txt")
expected=$(zcat "$scorefile" | tail -n +2 | wc -l)
echo "variants used: $used of $expected in the score file (alleles not matching: $bad)"

# 2) Compare with the SUM column of pgsc_calc (column 3 = IID, column 5 = SUM)
awk -F'\t' -v tol="$tolerance" -v show="$show_samples" '
    NR == FNR { independent[$1] = $2; next }
    FNR == 1 { next }
    {
        diff = independent[$3] - $5
        if (diff < 0) diff = -diff
        if (show == 1) printf "%-10s %12.7f %12.7f %9.2e\n", $3, independent[$3], $5, diff
        if (diff > max) max = diff
        n++
    }
    END {
        printf "samples: %d  max abs difference: %.2e  tolerance: %s  -> %s\n", n, max, tol, (max <= tol ? "PASS" : "FAIL")
        exit (max <= tol ? 0 : 1)
    }
' "$work/independent.txt" <(zcat "$aggregated")
