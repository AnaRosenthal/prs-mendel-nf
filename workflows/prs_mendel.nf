
include { INPUT_CHECK }                                         from '../subworkflows/local/input_check'
include { BCFTOOLS_VIEW }                                       from '../modules/nf-core/bcftools/view/main'
include { BCFTOOLS_STATS }                                      from '../modules/nf-core/bcftools/stats/main'
include { BCFTOOLS_DEDUP }                                      from '../modules/local/bcftools/dedup/main'
include { BCFTOOLS_VIEW as BCFTOOLS_INDEX_QC }                  from '../modules/nf-core/bcftools/view/main'
include { PLINK2_QC }                                           from '../modules/local/plink2/qc/main'
include { BCFTOOLS_STATS as BCFTOOLS_STATS_QC }                 from '../modules/nf-core/bcftools/stats/main'
include { BCFTOOLS_VIEW as BCFTOOLS_VIEW_SPLIT }                from '../modules/nf-core/bcftools/view/main'
include { PANEL_CHECK }                                         from '../modules/local/panel/check/main'
include { EAGLE2 }                                              from '../modules/nf-core/eagle2/main'
include { BCFTOOLS_VIEW as BCFTOOLS_INDEX_PHASED}               from '../modules/nf-core/bcftools/view/main'
include { MINIMAC4_IMPUTE }                                     from '../modules/nf-core/minimac4/impute/main'
include { BCFTOOLS_VIEW  as BCFTOOLS_VIEW_IMPUTED_FILTER }      from '../modules/nf-core/bcftools/view/main'
include { BCFTOOLS_STATS as BCFTOOLS_STATS_IMPUTED_ALL }        from '../modules/nf-core/bcftools/stats/main'
include { BCFTOOLS_STATS as BCFTOOLS_STATS_IMPUTED_FILTERED }   from '../modules/nf-core/bcftools/stats/main'


workflow PRS_MENDEL {

    take:
    samplesheet    // path to the samplesheet CSV
    panel_bcf      // glob of the prepared panel BCFs (empty string if no panel is given)
    eagle_map      // genetic map for phasing (empty string if no panel is given)
    panel_msav     // glob of the panel msav files (empty string if no panel is given)


    main:

    // Read and validate the samplesheet
    INPUT_CHECK(samplesheet)
    ch_vcf = INPUT_CHECK.out.vcf


    // Convert the input VCF to bgzip-compressed VCF + tabix index.
    // The module expects [ meta, vcf, index ]. There is no index yet, so we pass an empty list.
    // The three empty lists are the optional inputs: regions, targets and samples.
    ch_vcf_to_standardize = ch_vcf.map { meta, vcf -> [ meta, vcf, [] ] }
    BCFTOOLS_VIEW(ch_vcf_to_standardize, [], [], [])

    // Join VCF and index into [ meta, vcf, tbi ] for the next steps
    ch_vcf_indexed = BCFTOOLS_VIEW.out.vcf.join(BCFTOOLS_VIEW.out.index)


    // Characterize the standardized VCF.
    // The five [[], []] are the optional inputs: regions, targets, samples, exons and fasta.
    BCFTOOLS_STATS(
        ch_vcf_indexed,
        [[], []], [[], []], [[], []], [[], []], [[], []]
    )


    // Split multiallelic variants and remove exact duplicates.
    // Provisional: reference-based normalization (left-alignment, REF check) will be added with the reference genome.
    BCFTOOLS_DEDUP(ch_vcf_indexed)
    ch_vcf_deduplicated = BCFTOOLS_DEDUP.out.vcf    // [ meta, vcf, tbi ]


    // Sample and variant QC
    PLINK2_QC(ch_vcf_deduplicated)


    // PLINK2 does not create the index, so we index the QC-filtered VCF
    ch_qc_to_index = PLINK2_QC.out.vcf.map { meta, vcf -> [ meta, vcf, [] ] }
    BCFTOOLS_INDEX_QC(ch_qc_to_index, [], [], [])
    ch_vcf_qc = BCFTOOLS_INDEX_QC.out.vcf.join(BCFTOOLS_INDEX_QC.out.index)


    // Characterize the VCF again after QC, to compare with the statistics before QC
    BCFTOOLS_STATS_QC(
        ch_vcf_qc,
        [[], []], [[], []], [[], []], [[], []], [[], []]
    )

    
    // Reference panel files, one per chromosome: [ chr, bcf, csi ].
    // If no panel is given the channel is empty and nothing below runs.
    ch_panel = panel_bcf
        ? channel.fromPath(panel_bcf, checkIfExists: true)
            .map { bcf ->
                def chr = bcf.name.find('chr[0-9XY]+')
                [ chr, bcf, file("${bcf}.csi", checkIfExists: true) ]
            }
        : channel.empty()

    // One element per sampleset and per chromosome that has a panel: [ meta, vcf, tbi ]
    ch_split_input = ch_vcf_qc
        .combine( ch_panel.map { chr, bcf, csi -> chr } )
        .map { meta, vcf, tbi, chr -> [ meta + [chr: chr], vcf, tbi ] }

    BCFTOOLS_VIEW_SPLIT(ch_split_input, [], [], [])
    ch_vcf_chr = BCFTOOLS_VIEW_SPLIT.out.vcf.join(BCFTOOLS_VIEW_SPLIT.out.index)


    // Pair each per-chromosome VCF with the panel of the same chromosome:
    // [ meta, vcf, tbi, panel_bcf, panel_csi ]
    ch_to_check = ch_vcf_chr
        .map { meta, vcf, tbi -> [ meta.chr, meta, vcf, tbi ] }
        .combine( ch_panel, by: 0 )
        .map { chr, meta, vcf, tbi, bcf, csi -> [ meta, vcf, tbi, bcf, csi ] }

    // Remove variants that are not compatible with the panel; stop if the overlap is too low
    PANEL_CHECK(ch_to_check)


    // Genetic map for phasing: one file shared by all chromosomes
    def map_file = eagle_map ? file(eagle_map, checkIfExists: true) : null

    // [ meta, vcf, tbi, panel_bcf, panel_csi, map ]
    ch_to_phase = PANEL_CHECK.out.vcf
        .map { meta, vcf, tbi -> [ meta.chr, meta, vcf, tbi ] }
        .combine( ch_panel, by: 0 )
        .map { chr, meta, vcf, tbi, bcf, csi -> [ meta, vcf, tbi, bcf, csi, map_file ] }

    // Phase the target genotypes using the reference panel
    EAGLE2(ch_to_phase)

    // Index the phased VCF: [ meta, vcf, tbi ]
    ch_phased_to_index = EAGLE2.out.phased_variants.map { meta, vcf -> [ meta, vcf, [] ] }
    BCFTOOLS_INDEX_PHASED(ch_phased_to_index, [], [], [])
    ch_vcf_phased = BCFTOOLS_INDEX_PHASED.out.vcf.join(BCFTOOLS_INDEX_PHASED.out.index)


    // Panel in msav format, one per chromosome: [ chr, msav ]
    ch_msav = panel_msav
        ? channel.fromPath(panel_msav, checkIfExists: true)
            .map { msav -> [ msav.name.find('chr[0-9XY]+'), msav ] }
        : channel.empty()

    // [ meta, vcf, tbi, msav, map, region ]. Minimac4 does not use the Eagle map and we impute whole chromosomes.
    ch_to_impute = ch_vcf_phased
        .map { meta, vcf, tbi -> [ meta.chr, meta, vcf, tbi ] }
        .combine( ch_msav, by: 0 )
        .map { chr, meta, vcf, tbi, msav -> [ meta, vcf, tbi, msav, [], '' ] }

    MINIMAC4_IMPUTE(ch_to_impute, false)


    // Filter by imputation quality: [ meta, vcf, [] ] (no index is needed)
    ch_imputed_to_filter = MINIMAC4_IMPUTE.out.vcf.map { meta, vcf -> [ meta, vcf, [] ] }
    BCFTOOLS_VIEW_IMPUTED_FILTER(ch_imputed_to_filter, [], [], [])
    ch_imputed_filtered = BCFTOOLS_VIEW_IMPUTED_FILTER.out.vcf.join(BCFTOOLS_VIEW_IMPUTED_FILTER.out.index)

    // Statistics before and after the filter
    BCFTOOLS_STATS_IMPUTED_ALL(
        ch_imputed_to_filter,
        [[], []], [[], []], [[], []], [[], []], [[], []]
    )
    BCFTOOLS_STATS_IMPUTED_FILTERED(
        ch_imputed_filtered,
        [[], []], [[], []], [[], []], [[], []], [[], []]
    )


    emit:
    standardized_vcf        = ch_vcf_indexed
    vcf_stats               = BCFTOOLS_STATS.out.stats
    qc_vcf                  = ch_vcf_qc                                     // [ meta, vcf, tbi ]
    qc_logs                 = PLINK2_QC.out.log                             // [ meta, logs ]
    vcf_stats_qc            = BCFTOOLS_STATS_QC.out.stats                   // [ meta, stats.txt ]
    panel_check_report      = PANEL_CHECK.out.report                        // [ meta, report.tsv ]
    imputed_vcf             = MINIMAC4_IMPUTE.out.vcf                       // [ meta, vcf ]
    imputed_filtered_vcf    = ch_imputed_filtered                           // [ meta, vcf, tbi ]
    imputed_stats_all       = BCFTOOLS_STATS_IMPUTED_ALL.out.stats          // [ meta, stats.txt ]
    imputed_stats_filtered  = BCFTOOLS_STATS_IMPUTED_FILTERED.out.stats     // [ meta, stats.txt ]
}
