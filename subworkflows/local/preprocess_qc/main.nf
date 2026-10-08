/*
    PREPROCESS_QC
    Standardizes the input VCF, removes duplicated variants and applies sample and variant QC.
    Statistics are computed before and after the QC.
*/

include { BCFTOOLS_VIEW                       } from '../../../modules/nf-core/bcftools/view/main'
include { BCFTOOLS_VIEW  as BCFTOOLS_INDEX_QC } from '../../../modules/nf-core/bcftools/view/main'
include { BCFTOOLS_STATS                      } from '../../../modules/nf-core/bcftools/stats/main'
include { BCFTOOLS_STATS as BCFTOOLS_STATS_QC } from '../../../modules/nf-core/bcftools/stats/main'
include { BCFTOOLS_DEDUP                      } from '../../../modules/local/bcftools/dedup/main'
include { PLINK2_QC                           } from '../../../modules/local/plink2/qc/main'


workflow PREPROCESS_QC {

    take:
    ch_vcf    // [ meta, vcf ]

    main:

    // Convert the input VCF to bgzip-compressed VCF + tabix index.
    // The module expects [ meta, vcf, index ]. There is no index yet, so we pass an empty list.
    // The three empty lists are the optional inputs: regions, targets and samples.
    ch_vcf_to_standardize = ch_vcf.map { meta, vcf -> [ meta, vcf, [] ] }
    BCFTOOLS_VIEW(ch_vcf_to_standardize, [], [], [])
    ch_vcf_indexed = BCFTOOLS_VIEW.out.vcf.join(BCFTOOLS_VIEW.out.index)

    // Characterize the standardized VCF.
    // The five [[], []] are the optional inputs: regions, targets, samples, exons and fasta.
    BCFTOOLS_STATS(
        ch_vcf_indexed,
        [[], []], [[], []], [[], []], [[], []], [[], []]
    )

    // Split multiallelic variants and remove exact duplicates
    BCFTOOLS_DEDUP(ch_vcf_indexed)

    // Sample and variant QC
    PLINK2_QC(BCFTOOLS_DEDUP.out.vcf)

    // PLINK2 does not create the index, so we index the QC-filtered VCF
    ch_qc_to_index = PLINK2_QC.out.vcf.map { meta, vcf -> [ meta, vcf, [] ] }
    BCFTOOLS_INDEX_QC(ch_qc_to_index, [], [], [])
    ch_vcf_qc = BCFTOOLS_INDEX_QC.out.vcf.join(BCFTOOLS_INDEX_QC.out.index)

    // Characterize the VCF again after QC, to compare with the statistics before QC
    BCFTOOLS_STATS_QC(
        ch_vcf_qc,
        [[], []], [[], []], [[], []], [[], []], [[], []]
    )

    emit:
    standardized_vcf = ch_vcf_indexed                 // [ meta, vcf, tbi ]
    stats_before     = BCFTOOLS_STATS.out.stats       // [ meta, stats.txt ]
    qc_vcf           = ch_vcf_qc                      // [ meta, vcf, tbi ]
    qc_logs          = PLINK2_QC.out.log              // [ meta, logs ]
    stats_after      = BCFTOOLS_STATS_QC.out.stats    // [ meta, stats.txt ]
}