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
    if (!params.input) {
        error "ERROR: An input samplesheet is required. Please use --input <samplesheet.csv>"
    }

    PRS_MENDEL(params.input)

    publish:
    standardized_vcf = PRS_MENDEL.out.standardized_vcf
}

// Published output location
output {
    standardized_vcf {
        path 'standardized'
    }
}