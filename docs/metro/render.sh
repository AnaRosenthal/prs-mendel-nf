#!/bin/bash
# Render the prs-mendel-nf metro map as SVG (for the README) and PDF (for the thesis)
set -e

# 1. SVG with the final layout settings
nf-metro render prs-mendel-metro.mmd -o prs-mendel-metro.svg \
    --legend-logo-gap 40 --compact-offsets \
    --section-x-gap 30 --section-y-gap 30

# 2. Temporary copy for Inkscape: it cannot read rgba() fills, so the legend
#    background is rewritten as a plain white fill with opacity
sed -E -e '/^\.nf-metro-legend-bg \{/d' \
    -e 's/fill="rgba\(255, 255, 255, 0\.8\)"/fill="#ffffff" fill-opacity="0.8"/' \
    prs-mendel-metro.svg > prs-mendel-metro-tmp.svg

# 3. PDF (vector), cropped to the drawing, text converted to paths
inkscape prs-mendel-metro-tmp.svg --export-type=pdf \
    --export-filename=prs-mendel-metro.pdf \
    --export-area-drawing --export-text-to-path > /dev/null 2>&1

rm prs-mendel-metro-tmp.svg
