#!/usr/bin/env bash
# Download the reference resources used by prs-mendel-nf (GRCh38, 1000 Genomes).
# Files are saved in ./references (not tracked by Git).
#
# Usage (from the repository root):
#   bash scripts/download_references.sh          # chromosome 22 only (development)
#   bash scripts/download_references.sh "$(seq 1 22)"   # all autosomes

set -euo pipefail

CHROMS="${1:-22}"
OUT=references
BASE=https://ftp.1000genomes.ebi.ac.uk/vol1/ftp
PANEL_URL=${BASE}/data_collections/1000G_2504_high_coverage/working/20220422_3202_phased_SNV_INDEL_SV

mkdir -p ${OUT}/panel ${OUT}/fasta ${OUT}/maps ${OUT}/metadata

# Sample metadata (population labels)
wget -c -P ${OUT}/metadata \
    ${BASE}/data_collections/1000G_2504_high_coverage/20130606_g1k_3202_samples_ped_population.txt

# GRCh38 reference genome (used by the 1000 Genomes high-coverage project)
for f in GRCh38_full_analysis_set_plus_decoy_hla.fa GRCh38_full_analysis_set_plus_decoy_hla.fa.fai; do
    wget -c -P ${OUT}/fasta ${BASE}/technical/reference/GRCh38_reference_genome/${f}
done

# Phased reference panel, one file per chromosome
for chr in ${CHROMS}; do
    f=1kGP_high_coverage_Illumina.chr${chr}.filtered.SNV_INDEL_SV_phased_panel.vcf.gz
    wget -c -P ${OUT}/panel ${PANEL_URL}/${f}
    wget -c -P ${OUT}/panel ${PANEL_URL}/${f}.tbi
done

# Genetic map for GRCh38 (distributed inside the Eagle package)
wget -c -P ${OUT}/maps https://alkesgroup.broadinstitute.org/Eagle/downloads/Eagle_v2.4.1.tar.gz
tar -xzf ${OUT}/maps/Eagle_v2.4.1.tar.gz -C ${OUT}/maps --wildcards '*genetic_map_hg38*'

echo "Done. Downloaded files:"
find ${OUT} -type f | sort