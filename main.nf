#!/usr/bin/env nextflow

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    prs-mendel-nf
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    Github : https://github.com/AnaRosenthal/prs-mendel-nf
----------------------------------------------------------------------------------------
*/

nextflow.enable.dsl = 2


// ENTRY WORKFLOW
workflow {
    
    // INPUT VALIDATION
    if (!params.input) {
        error "ERROR: An input file is required. Please use --input <file.vcf>"
    }

    // CREATE INPUT CHANNEL
    ch_input = channel.fromPath(params.input, checkIfExists: true)

}