/*
    INPUT_CHECK
    Reads and validates the samplesheet.
    Required columns: sampleset, vcf
    Emits a channel with the structure [ meta, vcf ]
*/

workflow INPUT_CHECK {

    take:
    samplesheet_path    // path to the samplesheet CSV

    main:

    def samplesheet = file(samplesheet_path, checkIfExists: true)

    ch_vcf = channel
        .fromPath(samplesheet)
        .splitCsv(header: true)
        .map { row ->

            // Both columns are required
            if (!row.sampleset || !row.vcf) {
                error "ERROR: The samplesheet needs the columns 'sampleset' and 'vcf', with no empty values. Problem in row: ${row}"
            }

            // pgsc_calc reserves '.' and '_' in sampleset names (the report fails otherwise)
            def sampleset = row.sampleset.trim()
            if (!(sampleset ==~ /[A-Za-z0-9-]+/)) {
                error "ERROR: Invalid sampleset name '${sampleset}'. Use only letters, numbers and hyphens ('-'); '.' and '_' are not allowed because pgsc_calc reserves them."
            }

            // VCF paths are relative to the folder containing the samplesheet
            def vcf = samplesheet.parent.resolve(row.vcf.trim())

            if (!vcf.exists()) {
                error "ERROR: VCF file not found: ${vcf}"
            }
            if (!(vcf.name.endsWith('.vcf') || vcf.name.endsWith('.vcf.gz'))) {
                error "ERROR: ${vcf.name} must end in .vcf or .vcf.gz"
            }

            [ [id: sampleset], vcf ]
        }

    emit:
    vcf = ch_vcf    // [ [id: sampleset], vcf ]
}