
include { INPUT_CHECK } from '../subworkflows/local/input_check'
include {BCFTOOLS_VIEW} from '../modules/nf-core/bcftools/view/main.nf'
include  { BCFTOOLS_STATS} from '../modules/nf-core/bcftools/stats/main.nf'
include { BCFTOOLS_DEDUP } from '../modules/local/bcftools/dedup/main'


workflow PRS_MENDEL {

    take:
    samplesheet

    main:

    // Read and validate the samplesheet
    INPUT_CHECK(samplesheet)
    ch_vcf = INPUT_CHECK.out.vcf

    // Convert the input VCF to bgzip-compressed VCF + tabix index.
    // The module expects [ meta, vcf, index ]. There is no index yet, so we pass an empty list.
    // The three empty lists are the optional inputs: regions, targets and samples.
    ch_vcf_to_standardize = ch_vcf.map { meta, vcf -> [ meta, vcf, [] ] }
    BCFTOOLS_VIEW(ch_vcf_to_standardize, [], [], [])

    // Join VCF and index into [ meta, vcf, tbi ] for the next steps
    ch_vcf_indexed = BCFTOOLS_VIEW.out.vcf.join(BCFTOOLS_VIEW.out.index)

    // Characterize the standardized VCF.
    // The five [[], []] are the optional inputs: regions, targets, samples, exons and fasta.
    BCFTOOLS_STATS(
        ch_vcf_indexed,
        [[], []],
        [[], []],
        [[], []],
        [[], []],
        [[], []]
    )

    // Split multiallelic variants and remove exact duplicates.
    // Provisional: reference-based normalization (left-alignment, REF check) will be added with the reference genome.
    BCFTOOLS_DEDUP(ch_vcf_indexed)
    ch_vcf_deduplicated = BCFTOOLS_DEDUP.out.vcf    // [ meta, vcf, tbi ]

    emit:
    standardized_vcf = ch_vcf_indexed    // [ meta, vcf, tbi ]
    vcf_stats = BCFTOOLS_STATS.out.stats    // [ meta, stats.txt ]
}
