/*
    PREPARE_PRS
    Joins the filtered imputed VCFs of all chromosomes into one VCF per sampleset.
    This is the input that pgsc_calc needs.
*/

include { BCFTOOLS_CONCAT } from '../../../modules/nf-core/bcftools/concat/main'


workflow PREPARE_PRS {

    take:
    ch_imputed_filtered    // [ meta, vcf, tbi ], one element per chromosome

    main:

    // Group the chromosomes of each sampleset: [ [id: sampleset], [vcf, ...], [tbi, ...] ]
    // The key only has the sampleset id; with 'chr' in it the chromosomes would never be grouped
    ch_to_concat = ch_imputed_filtered
        .map { meta, vcf, tbi -> [ [id: meta.id], vcf, tbi ] }
        .groupTuple()

    BCFTOOLS_CONCAT(ch_to_concat)

    ch_prs_vcf = BCFTOOLS_CONCAT.out.vcf.join(BCFTOOLS_CONCAT.out.index)


    // pgsc_calc samplesheet, one per sampleset (pgsc_calc accepts one sampleset per samplesheet).
    // path_prefix is the absolute path of the published VCF without the extension.
    def prs_dir = file(params.outdir).toAbsolutePath().toString() + '/prs_input'

    ch_samplesheet = ch_prs_vcf
        .map { meta, vcf, _tbi ->
            def prefix = "${prs_dir}/${vcf.name.replace('.vcf.gz', '')}"
            def header = 'sampleset,path_prefix,chrom,format,vcf_genotype_field'
            [ "${meta.id}.pgsc_calc_samplesheet.csv", "${header}\n${meta.id},${prefix},,vcf,DS" ]
        }
        .collectFile(newLine: true)
        .map { csv -> [ [id: csv.name.replace('.pgsc_calc_samplesheet.csv', '')], csv ] }


    // Samplesheet for the child pipeline: path_prefix points to the VCF in the work directory,
    // because the published copy may not exist yet when pgsc_calc starts.
    ch_samplesheet_work = ch_prs_vcf
        .map { meta, vcf, _tbi ->
            def prefix = vcf.toRealPath().toString().replace('.vcf.gz', '')
            def header = 'sampleset,path_prefix,chrom,format,vcf_genotype_field'
            [ "${meta.id}.pgsc_calc_internal.csv", "${header}\n${meta.id},${prefix},,vcf,DS" ]
        }
        .collectFile(newLine: true)
        .map { csv -> [ [id: csv.name.replace('.pgsc_calc_internal.csv', '')], csv ] }


    emit:
    vcf                 = ch_prs_vcf            // [ meta, vcf, tbi ]
    samplesheet         = ch_samplesheet        // [ meta, pgsc_calc_samplesheet.csv ]
    samplesheet_work    = ch_samplesheet_work   // [ meta, samplesheet pointing to work/ ]
}
