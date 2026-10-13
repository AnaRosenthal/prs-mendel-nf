/*
    PREPARE_IMPUTATION
    Splits the QC-filtered VCF by chromosome and removes the variants that are not compatible
    with the reference panel (alleles, strand). Stops if the overlap with the panel is too low.
*/

include { BCFTOOLS_VIEW as BCFTOOLS_VIEW_SPLIT } from '../../../modules/nf-core/bcftools/view/main'
include { PANEL_CHECK                          } from '../../../modules/local/panel/check/main'


workflow PREPARE_IMPUTATION {

    take:
    ch_vcf_qc    // [ meta, vcf, tbi ]
    ch_panel     // [ chr, panel_bcf, panel_csi ]

    main:

    // One element per sampleset and per chromosome that has a panel: [ meta, vcf, tbi ]
    ch_split_input = ch_vcf_qc
        .combine( ch_panel.map { chr, _bcf, _csi -> chr } )
        .map { meta, vcf, tbi, chr -> [ meta + [chr: chr], vcf, tbi ] }

    BCFTOOLS_VIEW_SPLIT(ch_split_input, [], [], [])
    ch_vcf_chr = BCFTOOLS_VIEW_SPLIT.out.vcf.join(BCFTOOLS_VIEW_SPLIT.out.index)

    // Pair each per-chromosome VCF with the panel of the same chromosome:
    // [ meta, vcf, tbi, panel_bcf, panel_csi ]
    ch_to_check = ch_vcf_chr
        .map { meta, vcf, tbi -> [ meta.chr, meta, vcf, tbi ] }
        .combine( ch_panel, by: 0 )
        .map { _chr, meta, vcf, tbi, bcf, csi -> [ meta, vcf, tbi, bcf, csi ] }

    // Remove variants that are not compatible with the panel; stop if the overlap is too low
    PANEL_CHECK(ch_to_check)

    emit:
    vcf    = PANEL_CHECK.out.vcf       // [ meta, vcf, tbi ]
    report = PANEL_CHECK.out.report    // [ meta, report.tsv ]
}