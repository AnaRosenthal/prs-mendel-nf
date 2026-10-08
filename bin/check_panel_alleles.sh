#!/usr/bin/env bash
# Compare the alleles of a target VCF (one chromosome) with a reference panel.
#
# Usage: check_panel_alleles.sh <target.vcf.gz> <panel.bcf.gz> <output_prefix> <min_overlap>
#
# Every target variant is classified as:
#   match        same CHROM, POS, REF and ALT as in the panel (kept)
#   switch       REF and ALT are swapped compared with the panel (removed)
#   flip         both alleles are the complement of the panel alleles, i.e. opposite strand (removed)
#   flip_switch  opposite strand and swapped alleles (removed)
#   mismatch     the position is in the panel but the alleles are different (removed)
#   absent       the position is not in the panel (removed)
#
# Outputs: <prefix>.panel_check.tsv (report) and <prefix>.panel_checked.vcf.gz (+ .tbi).
# The script stops with an error if the fraction of matching variants is below min_overlap.

set -euo pipefail
export LC_ALL=C

TARGET=$1
PANEL=$2
PREFIX=$3
MIN_OVERLAP=$4

# Positions of the target variants
bcftools query -f '%CHROM\t%POS\n' "$TARGET" | sort -u > target_positions.tsv

# Panel records at those positions only (the whole panel is never loaded in memory)
bcftools query -R target_positions.tsv -f '%CHROM\t%POS\t%REF\t%ALT\n' "$PANEL" > panel_sites.tsv

# Classify every target variant and write the report.
# awk reads first the panel sites and then the target variants (standard input).
: > keep_sites.tsv
bcftools query -f '%CHROM\t%POS\t%REF\t%ALT\n' "$TARGET" \
    | awk -F'\t' -v OFS='\t' -v report="${PREFIX}.panel_check.tsv" '
        BEGIN {
            comp["A"] = "T"; comp["T"] = "A"; comp["C"] = "G"; comp["G"] = "C"
            n_classes = split("match switch flip flip_switch mismatch absent", classes, " ")
        }
        FILENAME == "panel_sites.tsv" {
            alleles[$1 ":" $2 ":" $3 ":" $4] = 1
            position[$1 ":" $2] = 1
            next
        }
        {
            chr = $1; pos = $2; ref = $3; alt = $4
            key = chr ":" pos ":"
            snp = (ref in comp) && (alt in comp)

            if      ((key ref ":" alt) in alleles)                         class = "match"
            else if ((key alt ":" ref) in alleles)                         class = "switch"
            else if (snp && ((key comp[ref] ":" comp[alt]) in alleles))    class = "flip"
            else if (snp && ((key comp[alt] ":" comp[ref]) in alleles))    class = "flip_switch"
            else if ((chr ":" pos) in position)                            class = "mismatch"
            else                                                           class = "absent"

            count[class]++
            total++
            if (class == "match") print chr, pos > "keep_sites.tsv"
        }
        END {
            print "class", "n" > report
            for (i = 1; i <= n_classes; i++) print classes[i], count[classes[i]] + 0 > report
            print "total", total + 0 > report
            print "overlap", (total > 0 ? count["match"] / total : 0) > report
        }
    ' panel_sites.tsv -

OVERLAP=$(awk -F'\t' '$1 == "overlap" {print $2}' "${PREFIX}.panel_check.tsv")
echo "Overlap with the panel: ${OVERLAP} (minimum: ${MIN_OVERLAP})"

if awk -v o="$OVERLAP" -v m="$MIN_OVERLAP" 'BEGIN { exit !(o < m) }'; then
    echo "ERROR: only ${OVERLAP} of the variants match the reference panel (minimum ${MIN_OVERLAP})." >&2
    echo "Check the genome build and the strand of the input data. See ${PREFIX}.panel_check.tsv" >&2
    exit 1
fi

# Keep only the matching variants
bcftools view -T keep_sites.tsv --output-type z --write-index=tbi \
    --output "${PREFIX}.panel_checked.vcf.gz" "$TARGET"