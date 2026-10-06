process PLINK2_QC {
    tag "$meta.id"
    label 'process_low'

    conda "${moduleDir}/environment.yml"
    container 'quay.io/biocontainers/plink2:2.00a2.3--h712d239_1'

    input:
    tuple val(meta), path(vcf), path(tbi)    // the index is not used here, but all modules share the same input shape

    output:
    tuple val(meta), path("*.vcf.gz"), emit: vcf
    tuple val(meta), path("*.log"),    emit: log
    tuple val("${task.process}"), val('plink2'), eval("plink2 --version 2>&1 | sed 's/^PLINK v//; s/ 64.*\$//'"), topic: versions, emit: versions_plink2

    script:
    def prefix = task.ext.prefix ?: "${meta.id}"
    def mind   = task.ext.mind          // maximum missing genotype rate per sample
    def geno   = task.ext.geno          // maximum missing genotype rate per variant
    def hwe    = task.ext.hwe           // minimum Hardy-Weinberg exact test p-value
    """
    # Step 1: remove samples with too many missing genotypes.
    # This must be done BEFORE the variant filters, so that one bad sample
    # does not cause many good variants to be removed.
    plink2 \\
        --vcf ${vcf} \\
        --mind ${mind} \\
        --make-pgen \\
        --threads ${task.cpus} \\
        --out ${prefix}.step1_samples

    # Step 2: variant filters on the remaining samples
    # (missing rate, Hardy-Weinberg, and monomorphic variants), then export to VCF.
    plink2 \\
        --pfile ${prefix}.step1_samples \\
        --geno ${geno} \\
        --hwe ${hwe} \\
        --mac 1 \\
        --export vcf bgz id-paste=iid \\
        --output-chr chr26 \\
        --threads ${task.cpus} \\
        --out ${prefix}
    """
}
