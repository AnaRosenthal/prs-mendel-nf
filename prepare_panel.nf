#!/usr/bin/env nextflow

/*
----------------------------------------------------------------------------------------
    prepare_panel.nf
----------------------------------------------------------------------------------------
    Prepares a phased reference panel (one VCF per chromosome) for phasing (Eagle)
    and imputation (Minimac4). Run once per panel, before running the main pipeline.

    Usage:
      nextflow run prepare_panel.nf -profile docker \
          --panel_vcf 'references/panel/*.vcf.gz' --outdir references/prepared_panel
----------------------------------------------------------------------------------------
*/

include { BCFTOOLS_VIEW as BCFTOOLS_VIEW_PANEL } from './modules/nf-core/bcftools/view/main'
include { MINIMAC4_COMPRESSREF                 } from './modules/nf-core/minimac4/compressref/main'

workflow {

    main:

    if (!params.panel_vcf) {
        error "ERROR: A reference panel is required. Please use --panel_vcf '<path/to/panel_chr*.vcf.gz>'"
    }

    // One element per chromosome: [ meta, vcf, tbi ]
    ch_panel = channel
        .fromPath(params.panel_vcf, checkIfExists: true)
        .map { vcf ->
            def chr = vcf.name.tokenize('.').find { token -> token.startsWith('chr') }
            [ [id: "panel_${chr}", chr: chr], vcf, file("${vcf}.tbi", checkIfExists: true) ]
        }

    // Remove structural variants (and, in the test, the excluded samples); write an indexed BCF
    BCFTOOLS_VIEW_PANEL(ch_panel, [], [], [])
    ch_bcf = BCFTOOLS_VIEW_PANEL.out.vcf.join(BCFTOOLS_VIEW_PANEL.out.index)

    // Convert to the msav format used by Minimac4
    MINIMAC4_COMPRESSREF(ch_bcf)

    publish:
    panel_bcf  = ch_bcf
    panel_msav = MINIMAC4_COMPRESSREF.out.msav
}

output {
    panel_bcf {
        path 'bcf'
    }
    panel_msav {
        path 'msav'
    }
}