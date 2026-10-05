#!/usr/bin/env python3

"""
Generate a small synthetic multi-sample VCF (GRCh38, autosomes) to test the pipeline.

Usage (from the repository root):
    python3 test_data/make_synthetic_vcf.py > test_data/synthetic_grch38.vcf
"""

import random

random.seed(42)  # fixed seed: the same file is generated every time

# GRCh38 autosome lengths
CHROM_LENGTHS = {
    "chr1": 248956422, "chr2": 242193529, "chr3": 198295559, "chr4": 190214555,
    "chr5": 181538259, "chr6": 170805979, "chr7": 159345973, "chr8": 145138636,
    "chr9": 138394717, "chr10": 133797422, "chr11": 135086622, "chr12": 133275309,
    "chr13": 114364328, "chr14": 107043718, "chr15": 101991189, "chr16": 90338345,
    "chr17": 83257441, "chr18": 80373285, "chr19": 58617616, "chr20": 64444167,
    "chr21": 46709983, "chr22": 50818468,
}

SAMPLES = [f"SAMPLE_{i:02d}" for i in range(1, 11)]
VARIANTS_PER_CHROM = 20

# Defects injected on purpose (documented in test_data/README.md).
# A variant is identified by (chromosome, index within the chromosome).
DUPLICATED_VARIANTS = [("chr1", 0), ("chr5", 0), ("chr10", 0)]
MONOMORPHIC_VARIANTS = [("chr3", 1), ("chr7", 1)]
HIGH_MISSING_VARIANT = ("chr2", 2)    # missing in 8 of the 10 samples
BAD_SAMPLE = "SAMPLE_10"              # about 20% of its genotypes are missing
BAD_SAMPLE_MISSING_RATE = 0.20

# Header
print("##fileformat=VCFv4.2")
for chrom, length in CHROM_LENGTHS.items():
    print(f"##contig=<ID={chrom},length={length}>")
print('##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">')
print("\t".join(["#CHROM", "POS", "ID", "REF", "ALT", "QUAL", "FILTER", "INFO", "FORMAT"] + SAMPLES))

# Variants
for chrom, length in CHROM_LENGTHS.items():
    positions = sorted(random.sample(range(100_000, length - 100_000), VARIANTS_PER_CHROM))

    for index, pos in enumerate(positions):
        ref, alt = random.sample("ACGT", 2)
        alt_freq = random.uniform(0.05, 0.5)
        variant = (chrom, index)

        genotypes = []
        for sample_number, sample in enumerate(SAMPLES):
            if variant in MONOMORPHIC_VARIANTS:
                gt = "0/0"
            elif variant == HIGH_MISSING_VARIANT and sample_number < 8:
                gt = "./."
            elif sample == BAD_SAMPLE and random.random() < BAD_SAMPLE_MISSING_RATE:
                gt = "./."
            else:
                n_alt = sum(random.random() < alt_freq for _ in range(2))
                gt = ["0/0", "0/1", "1/1"][n_alt]
            genotypes.append(gt)

        record = "\t".join([chrom, str(pos), f"snp_{chrom}_{pos}", ref, alt, ".", "PASS", ".", "GT"] + genotypes)
        print(record)

        if variant in DUPLICATED_VARIANTS:
            print(record)  # exact duplicate of the previous line