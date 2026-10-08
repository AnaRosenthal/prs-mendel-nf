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
    else if (!params.eagle_map) {
        error "ERROR: A genetic map is required for phasing. Please use --eagle_map <genetic_map.txt.gz>"
    }

    PRS_MENDEL(params.input, params.panel_bcf ?: '', params.eagle_map ?: '')


    publish:
    standardized_vcf = PRS_MENDEL.out.standardized_vcf
    vcf_stats        = PRS_MENDEL.out.vcf_stats
    qc_vcf              = PRS_MENDEL.out.qc_vcf
    qc_logs             = PRS_MENDEL.out.qc_logs
    vcf_stats_qc        = PRS_MENDEL.out.vcf_stats_qc
    panel_check_report  = PRS_MENDEL.out.panel_check_report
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
}