/*
    PREPARE_PRS
    Joins the filtered imputed VCFs of all chromosomes into one VCF per sampleset.
    This is the input that pgsc_calc needs.
*/

include { BCFTOOLS_CONCAT } from '../../../modules/nf-core/bcftools/concat/main'


workflow PREPARE_PRS {

    take:
    ch_imputed_filtered    // [ meta, vcf, tbi ], one element per chromosome

    main:

    // Group the chromosomes of each sampleset: [ [id: sampleset], [vcf, ...], [tbi, ...] ]
    // The key only has the sampleset id; with 'chr' in it the chromosomes would never be grouped
    ch_to_concat = ch_imputed_filtered
        .map { meta, vcf, tbi -> [ [id: meta.id], vcf, tbi ] }
        .groupTuple()

    BCFTOOLS_CONCAT(ch_to_concat)

    ch_prs_vcf = BCFTOOLS_CONCAT.out.vcf.join(BCFTOOLS_CONCAT.out.index)

    emit:
    vcf = ch_prs_vcf    // [ meta, vcf, tbi ]
}
