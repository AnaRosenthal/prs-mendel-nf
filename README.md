
# prs-mendel-nf

Reproducible Nextflow (DSL2) pipeline that computes a polygenic risk score (PRS) for depression
from array genotypes in a VCF file.

    VCF -> validation and QC -> panel check -> phasing -> imputation -> post-imputation QC -> pgsc_calc -> PRS

The design follows the philosophy of the Michigan Imputation Server: the pipeline does not only run
the imputation, it also validates the input, checks that it is compatible with the reference panel
and verifies the results. The final PRS is always computed with
[pgsc_calc](https://github.com/pgscatalog/pgsc_calc).

Developed as a master's thesis project (bioinformatics).

## Project status

- Verified on four test datasets (see [Verification](#verification)): synthetic, chromosome 22 of
  1000 Genomes (end to end, including an independent recalculation of the PRS), chromosome 1 (up to the
  joined imputed VCF, to measure memory and time) and a full run with the 22 autosomes (10 samples, end to
  end including pgsc_calc and an independent recalculation of the PRS).
- **Not done yet:** a run with the real dataset, and a measurement of memory and time with up to 100
  samples. Memory and time measured so far are in [Resources and run time](#resources-and-run-time).
- Several decisions are provisional and marked as such below.

## Requirements

- Nextflow >= 26.04.0 (developed with 26.04.3) and Java 21.
- Docker. All tools run in containers.
- Internet access the first time: container images, and the score from the PGS Catalog when pgsc_calc runs.
- Docker Desktop (Linux) only shares the home directory with the containers. Keep the repository,
  `work/` and `results/` under `$HOME`; paths in `/tmp` fail with `mounts denied`.

## Input

The input is a samplesheet in CSV format with one row per cohort:

    sampleset,vcf
    my-cohort,genotypes.vcf.gz

| Column | Description |
|---|---|
| `sampleset` | Name of the cohort. Only letters, numbers and hyphens (`-`). The characters `.` and `_` are rejected because pgsc_calc reserves them (its report fails otherwise). |
| `vcf` | `.vcf` or `.vcf.gz` file, path relative to the folder of the samplesheet. One file with all chromosomes and all samples. |

Expected data: Illumina array genotypes, GRCh38, contigs named `chr1`...`chr22`. The case/control status
is not used by the pipeline.

## Quick start

Test with the synthetic VCF (no reference panel; the pipeline stops after the QC):

    nextflow run main.nf -profile test,docker

Test with chromosome 22 (needs the prepared panel, see [Reference data](#reference-data)), including the PRS:

    nextflow run main.nf -profile test_ibs,docker --run_pgsc_calc

Real data (command not tested yet with the 22 chromosomes):

    nextflow run main.nf -profile docker \
        --input samplesheet.csv \
        --panel_bcf 'references/prepared_panel_test_chr22/bcf/*.bcf.gz' \
        --panel_msav 'references/prepared_panel_test_chr22/msav/*.msav' \
        --eagle_map references/maps/Eagle_v2.4.1/tables/genetic_map_hg38_withX.txt.gz \
        --run_pgsc_calc

Add `-resume` to reuse the steps that are already computed.

Without `--panel_bcf` the pipeline stops after the QC. Without `--run_pgsc_calc` it stops after
preparing the pgsc_calc input (see [Computing the PRS](#computing-the-prs)).

## Pipeline steps

| Stage | Subworkflow | What it does | Tools |
|---|---|---|---|
| 1 | `INPUT_CHECK` | Reads the samplesheet and checks the sampleset name and the VCF file. | Nextflow |
| 2 | `PREPROCESS_QC` | Standardizes the VCF (bgzip + tabix), splits multiallelic variants and removes exact duplicates, removes samples with too much missing data (`--mind`) and then variants (`--geno`, `--hwe`, `--mac 1`). Statistics before and after. | bcftools, PLINK2 |
| 3 | `PREPARE_IMPUTATION` | Splits by chromosome (only those present in the panel). `PANEL_CHECK` classifies every variant against the panel (`match`, `switch`, `flip`, `flip_switch`, `mismatch`, `absent`), keeps only `match` and stops if the overlap is below `min_panel_overlap`. | bcftools, `bin/check_panel_alleles.sh` |
| 4 | `PHASE_IMPUTE` | Phases with the reference panel and imputes (genotypes and dosages: `--format GT,DS`). | Eagle2, Minimac4 |
| 5 | `POST_IMPUTATION_QC` | Keeps genotyped variants (`INFO/TYPED=1`) and imputed variants with `INFO/R2 >= min_imputation_r2`. Statistics before and after. | bcftools |
| 6 | `PREPARE_PRS` | Joins the chromosomes in one VCF per sampleset and writes the pgsc_calc samplesheet. | bcftools concat |
| 7 | `PGSC_CALC` (optional) | Runs pgsc_calc as a child Nextflow pipeline (`--run_pgsc_calc`). | pgsc_calc, `NEXTFLOW_RUN` module |

`prepare_panel.nf` is a second entry point that prepares the reference panel once (see below).

## Parameters

| Parameter | Default | Description |
|---|---|---|
| `input` | `null` | Samplesheet CSV. |
| `outdir` | `results` | Output directory. |
| `max_sample_missing` | `0.05` | Remove samples with more than this fraction of missing genotypes. |
| `max_variant_missing` | `0.05` | Remove variants with more than this fraction of missing genotypes. |
| `hwe_p_threshold` | `1e-6` | Remove variants with a Hardy-Weinberg p-value below this. |
| `panel_bcf` | `null` | Glob of the prepared panel BCF files, one per chromosome. |
| `panel_msav` | `null` | Glob of the panel `.msav` files, one per chromosome. |
| `eagle_map` | `null` | Genetic map for phasing (GRCh38). |
| `min_panel_overlap` | `0.5` | Minimum fraction of variants matching the panel (as in Michigan Imputation Server 2). |
| `min_imputation_r2` | `0.3` | Minimum Minimac4 R2 for imputed variants. Genotyped variants are always kept. |
| `run_pgsc_calc` | `false` | Run pgsc_calc at the end. |
| `pgsc_calc_version` | `v2.3.0` | pgsc_calc release, fixed for reproducibility. |
| `pgsc_calc_profile` | `docker` | Nextflow profile of the child pipeline. |
| `pgs_id` | `PGS002759` | Score from the PGS Catalog (provisional). |
| `target_build` | `GRCh38` | Genome build of the data. |
| `pgsc_min_overlap` | `0.75` | Minimum fraction of score variants found in the data (pgsc_calc default). |

Only for `prepare_panel.nf`: `panel_vcf` (glob of the panel VCF files) and `panel_exclude_samples`
(test only: comma-separated list of samples to remove from the panel).

## Outputs

Results are published in `outdir` (default `results/`), by copy.

| Directory | Content |
|---|---|
| `standardized/` | Standardized input VCF. |
| `characterization/` | `bcftools stats` of the input, before and after the QC. |
| `qc/` and `qc/logs/` | VCF after QC and PLINK2 logs. |
| `panel_check/` | Report of the comparison with the panel, per chromosome. |
| `imputed/` | Imputed VCF per chromosome (all variants). |
| `imputed_filtered/` | Imputed VCF per chromosome after the R2 filter. |
| `imputation_stats/` | `bcftools stats` of the imputed VCF, before and after the filter. |
| `prs_input/` | VCF with all chromosomes and the pgsc_calc samplesheet. |
| `pgsc_calc/` | Output of pgsc_calc (only with `--run_pgsc_calc`). |

The PRS is in `pgsc_calc/results/<sampleset>/score/aggregated_scores.txt.gz` (columns `SUM`, `DENOM`,
`AVG`). The HTML report is `score/report.html` and the match statistics are in `match/`.

## Computing the PRS

pgsc_calc is run on the VCF and the samplesheet that the pipeline writes in `results/prs_input/`.

**Chained execution (supported way, one command).** With `--run_pgsc_calc` the module `NEXTFLOW_RUN` launches
`nextflow run pgscatalog/pgsc_calc -r <pgsc_calc_version> ...` as a child process. The child pipeline
runs in `work/pgsc_calc/<sampleset>/`, a fixed folder without `nextflow.config`, so that it is not
affected by this repository's configuration and `-resume` works also in the child pipeline. The exact
command is saved in `nf-cmd.sh` and the log in `child_pipeline.nextflow.log`, both inside the task
directory of `PGSC_CALC`. The idea comes from
[nf-cascade](https://github.com/mahesh-panchal/nf-cascade), a proof of concept by its author, and the
module in this repository is a simplified rewrite.

**Alternative: separate execution.** Because the joined VCF and the samplesheet are published, pgsc_calc
can also be run by hand, for example with another score, even if `work/` was deleted. It is also the
fallback if the chained execution fails in another environment. Run it from a directory that has no
`nextflow.config`: launching it from the root of this repository mixes both configurations.

    nextflow run pgscatalog/pgsc_calc -r v2.3.0 -profile docker \
        --input /absolute/path/to/results/prs_input/<sampleset>.pgsc_calc_samplesheet.csv \
        --target_build GRCh38 --pgs_id PGS002759 \
        --outdir "$PWD/results" -work-dir "$PWD/work"

pgsc_calc is run with the dosage field (`vcf_genotype_field = DS`) of the imputed VCF. It reads the
contigs as `chr22`, so they do not need to be renamed.

## Reference data

Reference resources are large and are not stored in the repository. They are downloaded into
`references/` with `scripts/download_references.sh` (chromosome 22 by default;
`bash scripts/download_references.sh "$(seq 1 22)"` for all autosomes).

| Resource | Source | Used for |
|---|---|---|
| Phased reference panel | 1000 Genomes high-coverage (NYGC), GRCh38, 3,202 samples | phasing and imputation |
| Genetic map | `genetic_map_hg38_withX.txt.gz`, from the Eagle v2.4.1 package | phasing |
| Sample metadata | 1000 Genomes | selecting the test samples |

The panel is a pipeline parameter, so another panel can be used by changing `--panel_vcf`
and `--eagle_map` without changing the code.

The panel is prepared once (structural variants removed, BCF and msav formats) with:

    nextflow run prepare_panel.nf -profile docker --panel_vcf 'references/panel/*.vcf.gz' --outdir references/prepared_panel

For the tests, the samples used as test data (and their relatives, 15 in total, listed one per line in
`test_data/panel_exclude_samples.txt`) must be removed from the panel, so that the imputation is not
tested against the samples themselves. `--panel_exclude_samples` takes a comma-separated list:

    nextflow run prepare_panel.nf -profile docker \
        --panel_vcf 'references/panel/*chr22.*.vcf.gz' \
        --panel_exclude_samples "$(paste -sd, test_data/panel_exclude_samples.txt)" \
        --outdir references/prepared_panel_test_chr22

The panel prepared this way (3,187 samples) is only for the tests. **The panel for real data must be
prepared without `--panel_exclude_samples`** (all 3,202 samples). The pattern `*chr22.*` is used so that
`chr1` does not also match `chr10` to `chr19`.

For the test with the 22 autosomes (profile `test_full`), the panel is prepared in the same way from all
the chromosomes:

    nextflow run prepare_panel.nf -profile docker \
        --panel_vcf 'references/panel/*.vcf.gz' \
        --panel_exclude_samples "$(paste -sd, test_data/panel_exclude_samples.txt)" \
        --outdir references/prepared_panel_test_chr1-22

Folders in `references/`: `panel/` (raw download), `maps/`, `metadata/`, `prepared_panel/` (panel for real
data, 3,202 samples), `prepared_panel_test_chr22/` and `prepared_panel_test_chr1-22/` (test panels, 3,187
samples).

Notes:
- The Eagle genetic map names chromosomes without the `chr` prefix (`22`), while the data and
  the panel use `chr22`. Eagle accepts this combination (verified on chromosome 22).
- The genome build of the input data is verified indirectly: a wrong build produces an
  overlap with the panel below `min_panel_overlap` and the pipeline stops.
- Only the autosomes (chromosomes 1 to 22) are processed. The default score, `PGS002759`, has no variants
  on chromosome X: the 1,091,613 variants of the score are all on chromosomes 1 to 22 (counted in the
  pgsc_calc match log), so imputing chromosome X would not change the PRS. If another score is used, check
  this first, for example with:

      zcat <sampleset>_log.csv.gz | cut -d, -f3 | sort | uniq -c

## Resources and run time

Measured on a laptop with 12 cores and 32 GB of RAM (limits in `conf/base.config`: 12 cpus, 28 GB).

| Item | Chromosome 22 | Chromosome 1 | 22 autosomes |
|---|---|---|---|
| Panel VCF (download) | 426 MB | 2.3 GB (18.6 min) | 28 GB |
| Prepared panel (BCF + msav) | 394 MB | 1.7 GB + 356 MB | 26 GB |
| Panel preparation | not measured | 14.5 min (`BCFTOOLS_VIEW_PANEL` 9.3 min, `MINIMAC4_COMPRESSREF` 5.1 min) | 2 h 31 min (run in parallel with other work) |

Run of the pipeline on chromosome 1 with 10 samples (up to the joined VCF, without pgsc_calc): 2 min 55 s,
15 processes, none failed.

Run of the pipeline with the 22 autosomes and 10 samples, including pgsc_calc: 24 min 36 s, 184
processes, none failed. Peak memory per chromosome (Nextflow trace):

| Process | Peak memory | Time per chromosome |
|---|---|---|
| `EAGLE2` | 219 - 468 MB | 27 s - 2 min 12 s |
| `MINIMAC4_IMPUTE` | 0.70 - 1.0 GB | 12 s - 1 min 30 s |
| `MINIMAC4_COMPRESSREF` | about 14 MB | 7 min 51 s - 9 min 54 s (largest chromosomes) |
| `PANEL_CHECK` | about 19 MB | about 1.5 min (chromosomes 1 and 2) |
| `BCFTOOLS_CONCAT` (all chromosomes) | 38 MB | 29 s |
| `PGSC_CALC` (child pipeline) | not recorded by the trace | 6 min 52 s |

All are far below the default limits of their labels (4 GB for Eagle2, 12 GB for Minimac4), so
`conf/base.config` was not changed.

Not measured yet: more samples (up to 100 are expected). With 10 samples the memory margin is about 12
times for Minimac4, so the risk is expected to be low (hypothesis, not verified).

## Design decisions

| Decision | Reason |
|---|---|
| Eagle2 + Minimac4 for phasing and imputation | Same engine as the Michigan Imputation Server, which makes the method easy to justify. Beagle is the alternative if needed. |
| 1000 Genomes NYGC panel (GRCh38, 3,202 samples) | The largest public panel that can be downloaded and is natively in GRCh38 (no liftOver). TOPMed is only available through a server and HRC is restricted, so neither allows a reproducible local run. |
| Variants that do not match the panel (`switch`, `flip`) are removed, not corrected | Simpler and safer. Provisional: revise it if the real data has a large fraction of them. A/T and C/G variants cannot be told apart by strand. |
| No reference FASTA | The overlap with the panel validates the build indirectly, and array data does not need indel realignment. Provisional. |
| `min_imputation_r2 = 0.3`, genotyped variants always kept | In the chromosome 22 test it keeps 81% of the common variants (r2 0.867), while 0.8 loses 18% of the common variants and only improves r2 by 0.07. It is a parameter, so it can be used for a sensitivity analysis. |
| Imputed indels are kept | The default score `PGS002759` has 1,091,613 variants and none has an indel allele, so imputed indels do not contribute to this PRS. They are kept because the score is a parameter (another score may include indels) and they do not cost much. Provisional. |
| HWE `1e-6` using all samples together | For a polygenic trait the bias from mixing cases and controls is negligible. Documented as a limitation. |
| pgsc_calc run once per cohort, on a single VCF with all chromosomes | It is the path verified in the tests (`chromosome ALL`). Provisional: if the joined VCF is too large with the real data, use one row per chromosome in the samplesheet. |
| pgsc_calc as a child pipeline, version fixed with `-r` | Avoids coupling versions and configuration. Importing it as a subworkflow was discarded. |
| Local modules where nf-core has no fitting one (`bcftools/norm` needs a FASTA, PLINK2) | nf-core modules are never edited. |

## Verification

The critical steps were checked with an independent calculation (a different tool from the one in the
pipeline). A Nextflow tick does not guarantee a correct result.

### Reference numbers of the tests

Synthetic VCF (`-profile test`): 10 samples, 22 autosomes, with injected defects.

| Step | Samples | Records |
|---|---|---|
| Input | 10 | 443 |
| After removing duplicates | 10 | 440 |
| After QC | 9 | 415 |

Chromosome 22 test (`-profile test_ibs`): 10 IBS samples, 6,302 common array-like SNPs, with injected
flips, switches and duplicates. The 10 samples and their relatives (15 in total) are excluded from the
prepared panel (3,187 samples).

| Step | Variants |
|---|---|
| Input | 7,987 |
| After removing duplicates | 7,984 |
| After QC | 6,411 |
| Panel check | 6,302 `match` / 52 `switch` / 57 `flip` (only `match` is kept) |
| Imputed | 1,065,095 |
| After R2 >= 0.3 | 138,575 (110,607 SNPs and 27,968 indels) |

Imputation accuracy (r2 against the true genotype, on 919,428 untyped SNPs), from the rarest to the most
common variants: 0.035 / 0.229 / 0.341 / 0.562 / 0.864. This is a reference, not a fixed expected value:
it depends on the marker density of the test (6,302 markers in chromosome 22, below a commercial array).
Real accuracy cannot be evaluated because some relatives of the test samples are not in the pedigree.

Chromosome 1 test: same 10 samples, generated outside the repository with
`OUT_VCF=<path> bash scripts/make_ibs_test_vcf.sh 1`. It has 49,506 records, with 418 strand flips,
417 allele switches and 17 duplicated records injected.

| Step | Variants |
|---|---|
| Input | 49,506 |
| After QC | 40,165 |
| Panel check | 39,476 `match` / 348 `switch` / 341 `flip` (`mismatch` 0, `absent` 0, overlap 0.983) |
| Imputed | 5,751,396 |
| After R2 >= 0.3 | 748,635 |

The proportions are similar to chromosome 22 (98.3% `match` in the panel check, 13.0% of the imputed
variants kept by the R2 filter). Imputation accuracy and the PRS were not evaluated for chromosome 1.

### PRS verification (test `ibs-chr22`)

The PRS of the 10 test samples was recomputed independently with bcftools and awk (sum of effect weight
x effect-allele dosage over the 14,655 variants matched by pgsc_calc, joined by `CHROM:POS:REF:ALT`) and
compared with the `SUM` column of pgsc_calc.

| Sample | Independent | pgsc_calc | Abs. difference |
|---|---|---|---|
| HG01500 |  0.0264780 |  0.0264777 | 2.6e-07 |
| HG01501 | -0.0043778 | -0.0043776 | 1.8e-07 |
| HG01503 |  0.0210026 |  0.0210029 | 2.8e-07 |
| HG01504 |  0.0175428 |  0.0175427 | 1.1e-07 |
| HG01506 |  0.0069319 |  0.0069321 | 1.4e-07 |
| HG01507 |  0.0121523 |  0.0121524 | 1.1e-07 |
| HG01509 |  0.0097036 |  0.0097034 | 1.7e-07 |
| HG01510 | -0.0025892 | -0.0025891 | 5.8e-08 |
| HG01512 | -0.0166771 | -0.0166771 | 4.7e-08 |
| HG01513 |  0.0119570 |  0.0119570 | 1.0e-08 |

Tolerance fixed in advance: 1e-5. In this test pgsc_calc matched 14,655 of the 16,095 score variants
located in chromosome 22 (91.1%), and was run with `--min_overlap 0` because it has a single chromosome.
This validates the mechanics, not the biological meaning of the PRS.

Do not join variants by the ID column of the imputed VCF: the IDs inherited from the reference panel do
not always match `CHROM:POS:REF:ALT` (see Limitations). The first version of this check joined by ID and
missed one variant, which explained a difference of 4.3e-05 in one sample.

### Full run (test `ibs-chr1-22`, 22 autosomes)

The 10 test samples (same as for chromosome 22) were generated for the 22 autosomes (593,786 input records,
with injected flips, switches and duplicates) and run with `-profile docker,test_full --run_pgsc_calc`,
using the real `pgsc_min_overlap` of 0.75 and `min_imputation_r2` of 0.3.

- pgsc_calc matched 1,001,186 of the 1,091,613 variants of the score (91.7%), above the threshold of 0.75
  (`DENOM` = 2,002,372 = 2 x 1,001,186).
- The joined VCF has the chromosomes in alphabetical order (`chr1 chr10 chr11 ... chr2 ...`), because
  `bcftools concat` sorts the input files by name. PLINK2 inside pgsc_calc accepts it.
- Independent recalculation of the PRS (same method as above, tolerance fixed in advance: 1e-5). The
  recalculation used 1,001,186 variants, the same as pgsc_calc.

| Sample | Independent | pgsc_calc | Abs. difference |
|---|---|---|---|
| HG01500 |  0.18968370 |  0.189679 | 4.7e-06 |
| HG01501 |  0.45570324 |  0.455699 | 4.24e-06 |
| HG01503 |  0.17757408 |  0.177572 | 2.08e-06 |
| HG01504 |  0.64935084 |  0.649348 | 2.84e-06 |
| HG01506 |  0.17634067 |  0.176339 | 1.67e-06 |
| HG01507 |  0.16637259 |  0.166369 | 3.59e-06 |
| HG01509 | -0.08658617 | -0.08659 | 3.83e-06 |
| HG01510 |  0.08013436 |  0.0801341 | 2.6e-07 |
| HG01512 |  0.27296179 |  0.27296 | 1.79e-06 |
| HG01513 |  0.43806821 |  0.438064 | 4.21e-06 |

Maximum difference: 4.7e-06, below the tolerance. The independent value is slightly higher in all 10
samples, which suggests a systematic effect (possibly numerical precision, e.g. dosage rounding in PLINK2);
this was not investigated. As for chromosome 22, this validates the mechanics, not the biological meaning
of the PRS.

## Limitations

- The panel (3,202 samples) is smaller than HRC or TOPMed, so the imputation of rare variants is worse.
- The QC does not include genetic sex, relatedness, heterozygosity or PCA outliers.
- Ancestry is not analysed. The score comes from a GWAS in European individuals and is applied to an
  Iberian population.
- HWE is computed with cases and controls together.
- The PRS is only comparable within the cohort. It is not an absolute risk.
- `PANEL_CHECK` removes the variants with strand or allele-order differences instead of correcting them.
- The IDs of the reference panel do not always match `CHROM:POS:REF:ALT`. In the original 1000 Genomes
  file of chromosome 22 this happens in 80,761 of 1,066,557 records (7.6%), and Minimac4 inherits the IDs:
  10,754 of 138,575 records (7.8%) of the filtered imputed VCF. Of these, 9,895 are indels and 859 are SNPs;
  the position written in the ID is 0 to 5 bases after `POS` (always equal or later), and there are no
  duplicated IDs. The PRS is not affected, because pgsc_calc builds the IDs from the coordinates, and
  `PANEL_CHECK` compares `CHROM`, `POS`, `REF` and `ALT`, not the ID. The cause was not investigated;
  never join variants by ID.
- The score (`PGS002759`: GRCh38, about 1.09 million variants, from a GWAS of 480,359 European
  individuals, GCST005839) is provisional until it is confirmed by the supervisor. Alternatives for a
  sensitivity analysis: `PGS003333` (GRCh37) and `PGS004760` (hg38, PRSmixPlus).
- The chain with pgsc_calc runs a Nextflow pipeline inside another one. It is a proof of concept and it was
  tested only with Nextflow 26.04.3 and pgsc_calc v2.3.0.
- With the 22-chromosome test, 91.7% of the score variants were matched after the filter `R2 >= 0.3`,
  above the `pgsc_min_overlap` of 0.75. With real data this fraction may differ. If it falls below the
  threshold pgsc_calc stops; the options are to lower `pgsc_min_overlap` or `min_imputation_r2`, a
  scientific decision to be taken with the supervisor.
- Memory and time were measured with 10 samples. Runs with up to 100 samples were not tested.
- The chromosomes are joined in alphabetical order of the file name (`chr1, chr10, chr11, ...`), imposed by
  the nf-core module. tabix and PLINK2 inside pgsc_calc accept it (verified in the 22-chromosome test).

## Repository structure

    main.nf                  entry point: parameter checks, workflow call, published outputs
    prepare_panel.nf         second entry point: prepares the reference panel (once per panel)
    nextflow.config          parameters and profiles (test, test_ibs, docker, conda)
    conf/                    resources per label and arguments of each process
    workflows/               PRS_MENDEL: connects the subworkflows
    subworkflows/local/      input_check, preprocess_qc, prepare_imputation, phase_impute,
                             post_imputation_qc, prepare_prs
    modules/local/           bcftools/dedup, plink2/qc, panel/check, nextflow/run
    modules/nf-core/         nf-core modules (not edited)
    bin/                     scripts used by the pipeline (check_panel_alleles.sh)
    scripts/                 development scripts, not run by the pipeline
    test_data/               test samplesheets and VCF files

## Citations and credits

- pgsc_calc and the PGS Catalog: https://doi.org/10.1101/2024.05.29.24307783 and
  https://doi.org/10.1038/s41588-021-00783-5
- nf-core framework: https://doi.org/10.1038/s41587-020-0439-x
- nf-cascade (idea of the `NEXTFLOW_RUN` module): https://github.com/mahesh-panchal/nf-cascade
- Nextflow: Di Tommaso et al. (2017), Nature Biotechnology 35:316-319. https://doi.org/10.1038/nbt.3820
- Eagle2 (phasing): Loh et al. (2016), Nature Genetics 48:1443-1448. https://doi.org/10.1038/ng.3679
- Michigan Imputation Server and Minimac imputation methods: Das et al. (2016), Nature Genetics
  48:1284-1287. https://doi.org/10.1038/ng.3656. Minimac4 software: https://github.com/statgen/Minimac4
- PLINK 2 (QC): Chang et al. (2015), GigaScience 4:7. https://doi.org/10.1186/s13742-015-0047-8
- bcftools: Danecek et al. (2021), GigaScience 10(2):giab008. https://doi.org/10.1093/gigascience/giab008
- Reference panel, 1000 Genomes high-coverage (NYGC): Byrska-Bishop et al. (2022), Cell 185:3426-3440.
  https://doi.org/10.1016/j.cell.2022.08.004

