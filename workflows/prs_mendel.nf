
include { INPUT_CHECK } from '../subworkflows/local/input_check'

workflow PRS_MENDEL {

    main:

    if (!params.input) {
        error "ERROR: An input samplesheet is required. Please use --input <samplesheet.csv>"
    }

    INPUT_CHECK(params.input)
    INPUT_CHECK.out.vcf.view { meta, vcf -> "Sampleset '${meta.id}': ${vcf}" }
}