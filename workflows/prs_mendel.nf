
include { INPUT_CHECK } from '../subworkflows/local/input_check'


workflow PRS_MENDEL {

    main:

    // Check that the samplesheet was provided
    if (!params.input) {
        error "ERROR: An input samplesheet is required. Please use --input <samplesheet.csv>"
    }

    // Read and validate the samplesheet
    INPUT_CHECK(params.input)
    ch_vcf = INPUT_CHECK.out.vcf

    // Temporary: only to check the channel
    ch_vcf.view { meta, vcf -> "Sampleset '${meta.id}': ${vcf}" }
}
