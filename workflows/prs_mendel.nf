
include { INPUT_CHECK               } from '../subworkflows/local/input_check'
include { PREPROCESS_QC             } from '../subworkflows/local/preprocess_qc'
include { PREPARE_IMPUTATION        } from '../subworkflows/local/prepare_imputation'
include { PHASE_IMPUTE              } from '../subworkflows/local/phase_impute'
include { POST_IMPUTATION_QC        } from '../subworkflows/local/post_imputation_qc'
include { PREPARE_PRS               } from '../subworkflows/local/prepare_prs'
include { NEXTFLOW_RUN as PGSC_CALC } from '../modules/local/nextflow/run/main'


workflow PRS_MENDEL {

    take:
    samplesheet    // path to the samplesheet CSV
    panel_bcf      // glob of the prepared panel BCFs (empty string if no panel is given)
    eagle_map      // genetic map for phasing (empty string if no panel is given)
    panel_msav     // glob of the panel msav files (empty string if no panel is given)

    main:

    // 1. Read and validate the samplesheet
    INPUT_CHECK(samplesheet)

    // 2. Standardize, remove duplicates, sample and variant QC
    PREPROCESS_QC(INPUT_CHECK.out.vcf)

    // Reference panel files, one per chromosome.
    // If no panel is given the channels are empty and the next stages do not run.
    ch_panel = panel_bcf
        ? channel.fromPath(panel_bcf, checkIfExists: true)
            .map { bcf ->
                def chr = bcf.name.find('chr[0-9XY]+')
                [ chr, bcf, file("${bcf}.csi", checkIfExists: true) ]
            }
        : channel.empty()

    ch_msav = panel_msav
        ? channel.fromPath(panel_msav, checkIfExists: true)
            .map { msav -> [ msav.name.find('chr[0-9XY]+'), msav ] }
        : channel.empty()

    // 3. Split by chromosome and check the compatibility with the panel
    PREPARE_IMPUTATION(PREPROCESS_QC.out.qc_vcf, ch_panel)

    // 4. Phasing and imputation
    PHASE_IMPUTE(PREPARE_IMPUTATION.out.vcf, ch_panel, ch_msav, eagle_map)

    // 5. Filter the imputed variants by quality
    POST_IMPUTATION_QC(PHASE_IMPUTE.out.vcf)

    // 6. Join all chromosomes into one VCF per sampleset (input for pgsc_calc)
    PREPARE_PRS(POST_IMPUTATION_QC.out.vcf)

    // 7. Optional: compute the PRS with pgsc_calc, run as a child pipeline
    ch_pgsc_input = params.run_pgsc_calc
        ? PREPARE_PRS.out.samplesheet_work.map { meta, csv -> [ meta, csv.toString() ] }
        : channel.empty()

    PGSC_CALC(ch_pgsc_input, 'pgscatalog/pgsc_calc', "${workflow.workDir}/pgsc_calc")


    emit:
    standardized_vcf       = PREPROCESS_QC.out.standardized_vcf
    vcf_stats              = PREPROCESS_QC.out.stats_before
    qc_vcf                 = PREPROCESS_QC.out.qc_vcf
    qc_logs                = PREPROCESS_QC.out.qc_logs
    vcf_stats_qc           = PREPROCESS_QC.out.stats_after
    panel_check_report     = PREPARE_IMPUTATION.out.report
    imputed_vcf            = PHASE_IMPUTE.out.vcf
    imputed_filtered_vcf   = POST_IMPUTATION_QC.out.vcf
    imputed_stats_all      = POST_IMPUTATION_QC.out.stats_all
    imputed_stats_filtered = POST_IMPUTATION_QC.out.stats_filtered
    prs_vcf                = PREPARE_PRS.out.vcf
    prs_samplesheet        = PREPARE_PRS.out.samplesheet
    pgsc_calc_results      = PGSC_CALC.out.results
}
