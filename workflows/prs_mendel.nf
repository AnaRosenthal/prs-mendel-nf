
// Include subworkflows and modules
include { INPUT_CHECK }                         from '../subworkflows/local/input_check'
include { BCFTOOLS_VIEW }                       from '../modules/nf-core/bcftools/view/main.nf'
include { BCFTOOLS_STATS }                      from '../modules/nf-core/bcftools/stats/main.nf'
include { BCFTOOLS_DEDUP }                      from '../modules/local/bcftools/dedup/main'
include { BCFTOOLS_VIEW as BCFTOOLS_INDEX_QC }  from '../modules/nf-core/bcftools/view/main'
include { PLINK2_QC }                           from '../modules/local/plink2/qc/main'
include { BCFTOOLS_STATS as BCFTOOLS_STATS_QC } from '../modules/nf-core/bcftools/stats/main'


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


    // Sample and variant QC
    PLINK2_QC(ch_vcf_deduplicated)


    // PLINK2 does not create the index, so we index the QC-filtered VCF
    ch_qc_to_index = PLINK2_QC.out.vcf.map { meta, vcf -> [ meta, vcf, [] ] }
    BCFTOOLS_INDEX_QC(ch_qc_to_index, [], [], [])
    ch_vcf_qc = BCFTOOLS_INDEX_QC.out.vcf.join(BCFTOOLS_INDEX_QC.out.index)


    // Characterize the VCF again after QC, to compare with the statistics before QC
    BCFTOOLS_STATS_QC(
        ch_vcf_qc,
        [[], []],
        [[], []],
        [[], []],
        [[], []],
        [[], []]
    )


    emit:
    standardized_vcf = ch_vcf_indexed
    vcf_stats        = BCFTOOLS_STATS.out.stats
    qc_vcf           = ch_vcf_qc               // [ meta, vcf, tbi ]
    qc_logs          = PLINK2_QC.out.log       // [ meta, logs ]
    vcf_stats_qc     = BCFTOOLS_STATS_QC.out.stats    // [ meta, stats.txt ]
}
