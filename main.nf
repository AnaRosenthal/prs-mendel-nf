#!/usr/bin/env nextflow

/*
----------------------------------------------------------------------------------------
    prs-mendel-nf
----------------------------------------------------------------------------------------
    Github : https://github.com/AnaRosenthal/prs-mendel-nf
----------------------------------------------------------------------------------------
*/

include { PRS_MENDEL } from './workflows/prs_mendel'


workflow {

    main:

    // Check that the samplesheet was provided
    if (!params.panel_bcf) {
        log.warn "No reference panel given (--panel_bcf): the pipeline will stop after QC"
    } 
    else if (!params.eagle_map || !params.panel_msav) {
        error "ERROR: Phasing and imputation also need --eagle_map and --panel_msav (see prepare_panel.nf)"
    }

    if (params.run_pgsc_calc && !params.panel_bcf) {
        error "ERROR: --run_pgsc_calc needs the imputation (--panel_bcf, --eagle_map and --panel_msav)"
    }

    PRS_MENDEL(params.input, params.panel_bcf ?: '', params.eagle_map ?: '', params.panel_msav ?: '')


    publish:
    standardized_vcf        = PRS_MENDEL.out.standardized_vcf
    vcf_stats               = PRS_MENDEL.out.vcf_stats
    qc_vcf                  = PRS_MENDEL.out.qc_vcf
    qc_logs                 = PRS_MENDEL.out.qc_logs
    vcf_stats_qc            = PRS_MENDEL.out.vcf_stats_qc
    panel_check_report      = PRS_MENDEL.out.panel_check_report
    imputed_vcf             = PRS_MENDEL.out.imputed_vcf
    imputed_filtered_vcf    = PRS_MENDEL.out.imputed_filtered_vcf
    imputed_stats_all       = PRS_MENDEL.out.imputed_stats_all
    imputed_stats_filtered  = PRS_MENDEL.out.imputed_stats_filtered
    prs_vcf                 = PRS_MENDEL.out.prs_vcf
    prs_samplesheet         = PRS_MENDEL.out.prs_samplesheet
    pgsc_calc_results       = PRS_MENDEL.out.pgsc_calc_results
}


// Published output location
output {
    standardized_vcf {
        path 'standardized'
    }
    vcf_stats {
        path 'characterization'
    }
    qc_vcf {
        path 'qc'
    }
    qc_logs {
        path 'qc/logs'
    }
    vcf_stats_qc {
        path 'characterization'
    }
    panel_check_report {
        path 'panel_check'
    }
    imputed_vcf {
        path 'imputed'
    }
    imputed_filtered_vcf {
        path 'imputed_filtered'
    }
    imputed_stats_all {
        path 'imputation_stats'
    }
    imputed_stats_filtered {
        path 'imputation_stats'
    }
    prs_vcf {
        path 'prs_input'
    }
    prs_samplesheet {
        path 'prs_input'
    }
    pgsc_calc_results {
        path 'pgsc_calc'
    }
}