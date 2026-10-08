process PANEL_CHECK {
    tag "${meta.id} ${meta.chr}"
    label 'process_single'

    conda "${moduleDir}/environment.yml"
    container 'community.wave.seqera.io/library/bcftools_htslib:1.23.1--9f08ec665533d64a'

    input:
    tuple val(meta), path(vcf), path(tbi), path(panel_bcf), path(panel_csi)

    output:
    tuple val(meta), path("*.panel_checked.vcf.gz"), path("*.panel_checked.vcf.gz.tbi"), emit: vcf
    tuple val(meta), path("*.panel_check.tsv"), emit: report
    tuple val("${task.process}"), val('bcftools'), eval("bcftools --version | sed '1!d; s/^.*bcftools //'"), topic: versions, emit: versions_bcftools

    script:
    def prefix      = task.ext.prefix ?: "${meta.id}.${meta.chr}"
    def min_overlap = task.ext.min_overlap
    """
    check_panel_alleles.sh ${vcf} ${panel_bcf} ${prefix} ${min_overlap}
    """
}
