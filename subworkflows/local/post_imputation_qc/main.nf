/*
    POST_IMPUTATION_QC
    Keeps the genotyped variants and the imputed variants with enough quality (INFO/R2).
    Statistics are computed before and after the filter.
*/

include { BCFTOOLS_VIEW  as BCFTOOLS_VIEW_IMPUTED_FILTER    } from '../../../modules/nf-core/bcftools/view/main'
include { BCFTOOLS_STATS as BCFTOOLS_STATS_IMPUTED_ALL      } from '../../../modules/nf-core/bcftools/stats/main'
include { BCFTOOLS_STATS as BCFTOOLS_STATS_IMPUTED_FILTERED } from '../../../modules/nf-core/bcftools/stats/main'


workflow POST_IMPUTATION_QC {

    take:
    ch_imputed    // [ meta, vcf ]

    main:

    // Filter by imputation quality: [ meta, vcf, [] ] (no index is needed)
    ch_imputed_to_filter = ch_imputed.map { meta, vcf -> [ meta, vcf, [] ] }
    BCFTOOLS_VIEW_IMPUTED_FILTER(ch_imputed_to_filter, [], [], [])
    ch_imputed_filtered = BCFTOOLS_VIEW_IMPUTED_FILTER.out.vcf.join(BCFTOOLS_VIEW_IMPUTED_FILTER.out.index)

    // Statistics before and after the filter
    BCFTOOLS_STATS_IMPUTED_ALL(
        ch_imputed_to_filter,
        [[], []], [[], []], [[], []], [[], []], [[], []]
    )
    BCFTOOLS_STATS_IMPUTED_FILTERED(
        ch_imputed_filtered,
        [[], []], [[], []], [[], []], [[], []], [[], []]
    )

    emit:
    vcf            = ch_imputed_filtered                          // [ meta, vcf, tbi ]
    stats_all      = BCFTOOLS_STATS_IMPUTED_ALL.out.stats         // [ meta, stats.txt ]
    stats_filtered = BCFTOOLS_STATS_IMPUTED_FILTERED.out.stats    // [ meta, stats.txt ]
}
