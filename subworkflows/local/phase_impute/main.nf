/*
    PHASE_IMPUTE
    Phases the target genotypes with Eagle (using the reference panel) and imputes them
    with Minimac4. One run per chromosome.
*/

include { EAGLE2                                 } from '../../../modules/nf-core/eagle2/main'
include { BCFTOOLS_VIEW as BCFTOOLS_INDEX_PHASED } from '../../../modules/nf-core/bcftools/view/main'
include { MINIMAC4_IMPUTE                        } from '../../../modules/nf-core/minimac4/impute/main'


workflow PHASE_IMPUTE {

    take:
    ch_vcf_checked    // [ meta, vcf, tbi ]
    ch_panel          // [ chr, panel_bcf, panel_csi ]
    ch_msav           // [ chr, panel_msav ]
    eagle_map         // path to the genetic map (empty string if no panel is given)

    main:

    // Genetic map for phasing: one file shared by all chromosomes
    def map_file = eagle_map ? file(eagle_map, checkIfExists: true) : null

    // [ meta, vcf, tbi, panel_bcf, panel_csi, map ]
    ch_to_phase = ch_vcf_checked
        .map { meta, vcf, tbi -> [ meta.chr, meta, vcf, tbi ] }
        .combine( ch_panel, by: 0 )
        .map { _chr, meta, vcf, tbi, bcf, csi -> [ meta, vcf, tbi, bcf, csi, map_file ] }

    // Phase the target genotypes using the reference panel
    EAGLE2(ch_to_phase)

    // Index the phased VCF: [ meta, vcf, tbi ]
    ch_phased_to_index = EAGLE2.out.phased_variants.map { meta, vcf -> [ meta, vcf, [] ] }
    BCFTOOLS_INDEX_PHASED(ch_phased_to_index, [], [], [])
    ch_vcf_phased = BCFTOOLS_INDEX_PHASED.out.vcf.join(BCFTOOLS_INDEX_PHASED.out.index)

    // [ meta, vcf, tbi, msav, map, region ]. Minimac4 does not use the Eagle map and we impute whole chromosomes.
    ch_to_impute = ch_vcf_phased
        .map { meta, vcf, tbi -> [ meta.chr, meta, vcf, tbi ] }
        .combine( ch_msav, by: 0 )
        .map { _chr, meta, vcf, tbi, msav -> [ meta, vcf, tbi, msav, [], '' ] }

    MINIMAC4_IMPUTE(ch_to_impute, false)

    emit:
    vcf = MINIMAC4_IMPUTE.out.vcf    // [ meta, vcf ]
}
