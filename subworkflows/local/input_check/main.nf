/*
    INPUT_CHECK: validates the samplesheet and emits [ meta, vcf ] for each row.
    Required columns: sampleset, vcf
    Relative paths are resolved relative to the samplesheet folder.
*/

workflow INPUT_CHECK {

    take:
    samplesheet

    main:
    def csv_file = file(samplesheet, checkIfExists: true)
    ch_vcf = channel.fromList( parseSamplesheet(csv_file) )

    emit:
    vcf = ch_vcf   // [ [id: sampleset], vcf ]
}

def parseSamplesheet(csv_file) {

    def rows = csv_file.splitCsv(header: true)

    if (!rows) {
        error "ERROR: Samplesheet '${csv_file}' has no data rows"
    }

    def missing = ['sampleset', 'vcf'] - rows[0].keySet()
    if (missing) {
        error "ERROR: Samplesheet '${csv_file}' is missing required column(s): ${missing.join(', ')}"
    }

    def ids = rows.collect { row -> row.sampleset?.trim() }
    if (ids.size() != ids.unique().size()) {
        error "ERROR: Duplicated 'sampleset' values in samplesheet: ${ids}"
    }

    return rows.collect { row ->
        def sampleset = row.sampleset?.trim()
        def vcf_name  = row.vcf?.trim()

        if (!sampleset || !vcf_name) {
            error "ERROR: Empty 'sampleset' or 'vcf' field in row: ${row}"
        }
        if (!sampleset.matches('[A-Za-z0-9_.-]+')) {
            error "ERROR: Invalid sampleset '${sampleset}'. Use only letters, digits, '_', '.' or '-'"
        }
        if (!(vcf_name.endsWith('.vcf') || vcf_name.endsWith('.vcf.gz'))) {
            error "ERROR: '${vcf_name}' must end in .vcf or .vcf.gz"
        }

        def vcf = csv_file.parent.resolve(vcf_name)
        if (!vcf.exists()) {
            error "ERROR: VCF file not found for sampleset '${sampleset}': ${vcf}"
        }

        [ [id: sampleset], vcf ]
    }
}