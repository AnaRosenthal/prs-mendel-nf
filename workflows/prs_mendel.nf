
include { INPUT_CHECK } from '../subworkflows/local/input_check'
include {BCFTOOLS_VIEW} from '../modules/nf-core/bcftools/view/main.nf'


workflow PRS_MENDEL {

    main:

    // Check that the samplesheet was provided
    if (!params.input) {
        error "ERROR: An input samplesheet is required. Please use --input <samplesheet.csv>"
    }

    // Read and validate the samplesheet
    INPUT_CHECK(params.input)
    ch_vcf = INPUT_CHECK.out.vcf

    // Convert the input VCF to bgzip-compressed VCF + tabix index.
    // The module expects [ meta, vcf, index ]. There is no index yet, so we pass an empty list.
    // The three empty lists are the optional inputs: regions, targets and samples.
    ch_vcf_to_standardize = ch_vcf.map { meta, vcf -> [ meta, vcf, [] ] }
    BCFTOOLS_VIEW(ch_vcf_to_standardize, [], [], [])

    // Join VCF and index into [ meta, vcf, tbi ] for the next steps
    ch_vcf_indexed = BCFTOOLS_VIEW.out.vcf.join(BCFTOOLS_VIEW.out.index)


    // Temporary: only to check the channel
    ch_vcf_indexed.view { meta, vcf, tbi -> "Standardized '${meta.id}': ${vcf.name} + ${tbi.name}" }
}
