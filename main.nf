include { paramsHelp; samplesheetToList; validateParameters } from 'plugin/nf-schema'
include { MUNGE_SUMSTATS } from './modules/munge_sumstats.nf'
include { LDSC_CORRECTION } from './modules/ldsc_correction.nf'
include { COLLECT_LDSC_RESULTS } from './modules/collect_ldsc.nf'
include { META_ANALYZE } from './modules/meta_analysis.nf'
include { COLLECT_META_RESULTS } from './modules/collect_meta.nf'
include { EXTRACT_LEAD_VARIANTS } from './modules/lead_variants.nf'
include { HERITABILITY } from './modules/heritability.nf'
include { ABF_FINEMAPPING } from './modules/abf_finemapping.nf'
include { COLLECT_FILTER_STATS } from './modules/collect_filter_stats.nf'
include { TISSUE_ENRICHMENT } from './modules/tissue_enrichment.nf'
include { COLLECT_LEAD_VARIANTS } from './modules/collect_lead_variants.nf'
include { PLOT_GWAS as PLOT_INPUT_GWAS  } from './modules/plot_gwas.nf'
include { PLOT_GWAS as PLOT_META_GWAS  } from './modules/plot_gwas.nf'
include { QC_INPUT_GWAS                } from './modules/qc_input_gwas.nf'
include { QC_COHORT_SUMMARY            } from './modules/qc_cohort_summary.nf'
include { QC_META_GWAS                 } from './modules/qc_meta_gwas.nf'
include { QC_CREDSET_SIZES             } from './modules/qc_meta_gwas.nf'
include { PREPARE_MAGMA_INPUT          } from './modules/prepare_magma_input.nf'
include { MAGMA_GENE                   } from './modules/magma_gene.nf'
include { MAGMA_TISSUE                 } from './modules/magma_tissue.nf'
include { POPS                         } from './modules/pops.nf'
include { PREPARE_FLAMES_INPUTS        } from './modules/prepare_flames_inputs.nf'
include { FLAMES                       } from './modules/flames.nf'
include { PREPARE_VEP_INPUT            } from './modules/prepare_vep_input.nf'
include { VEP                          } from './modules/vep.nf'
include { ANNOTATE_CREDSET_VEP         } from './modules/annotate_credset_vep.nf'
include { HYPRCOLOC                    } from './modules/hyprcoloc.nf'
include { COLLECT_HYPRCOLOC            } from './modules/collect_hyprcoloc.nf'
include { LOCUS_PLOT                   } from './modules/locus_plot.nf'
include { ANNOTATE_LOCI               } from './modules/annotate_loci.nf'
include { RENDER_REPORT               } from './modules/render_report.nf'

// Optional types let --help run without other parameters. nextflow_schema.json
// sets which parameters are required, and validateParameters() checks them.
params {
    // Input and output
    input: String?
    raw_dir: String = 'data/raw'
    mac: Integer = 50
    keep_indels: Boolean = true

    // Reference files
    chain: String?
    gtf: String?
    population_vcf: Map<String, String> = [:]
    ldsc_reference: Map<String, String> = [:]

    // Tissue enrichment: runs for the populations with all three
    ldcts: Map<String, String> = [:]
    ldcts_weights: Map<String, String> = [:]
    ldbaseline: Map<String, String> = [:]

    // MAGMA and PoPS: run when magma_bfile is set
    magma_bfile: String?
    magma_gene_annot: String?
    magma_gtex_covar: String?
    pops_gene_annot: String?
    pops_feature_prefix: String?
    pops_num_feature_chunks: Integer = 116
    pops_control_features: String?

    // FLAMES: runs when flames_annotation_data is set; also needs MAGMA, PoPS,
    // and VEP with CADD
    flames_annotation_data: String?
    flameschain: String?

    // HyPrColoc: runs when eqtl_catalog_path is set
    eqtl_catalog_path: String?

    // VEP: runs when vep_cache is set
    vep_cache: String?
    cadd_snvs: String?  // CADD scores for SNVs, with their .tbi index

    // Other
    help: String?  // --help, or --help <parameter> for one parameter
    helpFull: Boolean = false
    showHidden: Boolean = false
    validate_params: Boolean = true
}

workflow {
    main:
    if (params.helpFull || (params.help && params.help != 'false')) {
        log.info paramsHelp(
            parameter: params.help in [null, 'true', 'false'] ? null : params.help,
            command: 'nextflow run main.nf -profile <profile> --input <samplesheet.csv>',
            fullHelp: params.helpFull,
            showHidden: params.showHidden
        )
        exit(0)
    }
    if (params.validate_params) {
        validateParameters()
    }

    def ch_flames = null

    def samples = samplesheetToList(params.input, "${projectDir}/assets/schema_input.json")

    // LDSC and the locus plots need references for each population in the samplesheet
    def populations = samples.collect { row -> row[2] }.unique().sort()
    [population_vcf: params.population_vcf, ldsc_reference: params.ldsc_reference].each { name, refs ->
        def missing = populations.findAll { pop -> !refs[pop] }
        if (missing) {
            error "The samplesheet includes populations with no --${name} value: ${missing.join(', ')}"
        }
    }

    // Tissue enrichment only runs for populations with matching LD scores
    def enrichment_refs = [ldcts: params.ldcts, ldcts_weights: params.ldcts_weights, ldbaseline: params.ldbaseline]
    def enrichment_populations = populations.findAll { pop -> enrichment_refs.every { _name, refs -> refs[pop] } }
    populations.each { pop ->
        def missing = enrichment_refs.findAll { _name, refs -> !refs[pop] }.collect { name, _refs -> "--${name}.${pop}" }
        if (missing.size() == enrichment_refs.size()) {
            log.warn "No tissue enrichment for ${pop}: it has no matching LD scores (${missing.join(', ')})"
        }
        else if (missing) {
            error "Tissue enrichment for ${pop} also needs ${missing.join(', ')}"
        }
    }

    // Check every file before any task starts. nf-schema returns the values in the
    // order of schema_input.json, not the CSV, so keep these names in that order.
    // The path isn't in meta because that would change every task's cache key.
    def inputs = samples.withIndex(1).collect { row, entry ->
        def (phenotype, trait_type, population, cohort, col_overrides, sumstats) = row
        def input_file = sumstats ?: file("${params.raw_dir}/${phenotype}/${cohort}-${phenotype}-${population}.sumstats.txt.gz")
        if (!input_file.exists()) error "Input file not found: ${input_file} (samplesheet entry ${entry})"
        [record(phenotype: phenotype, type: trait_type, population: population, cohort: cohort, col_overrides: col_overrides ?: ""), input_file, sumstats as boolean]
    }

    // Different col_overrides can read different results from one file. With the
    // same ones, the meta-analysis would count the same data twice. Two phenotypes
    // may share data on purpose, such as when one leaves out a cohort, so only warn.
    // Symlinks are resolved, so skip groups that don't use the sumstats column:
    // samplesheets from before it was added must keep working.
    inputs
        .groupBy { meta, input_file, _from_column ->
            def uri = input_file.toUriString()
            [uri.startsWith('/') ? input_file.toRealPath().toString() : uri, meta.col_overrides]
        }
        .findAll { _key, rows -> rows.size() > 1 && rows.any { _meta, _file, from_column -> from_column } }
        .each { key, rows ->
            def phenotypes = rows.collect { meta, _file, _from_column -> meta.phenotype }
            def names = rows.collect { meta, _file, _from_column -> "${meta.phenotype}/${meta.cohort}/${meta.population}" }.join(', ')
            if (phenotypes.toUnique().size() < phenotypes.size()) {
                error "The same sumstats file is used more than once for a phenotype: ${key[0]} (phenotype/cohort/population: ${names})"
            }
            log.warn "The same sumstats file is used for more than one phenotype: ${key[0]} (phenotype/cohort/population: ${names})"
        }

    ch_sumstats = channel.fromList(inputs.collect { meta, input_file, _from_column -> [meta, input_file] })

    ch_sumstats_munged = MUNGE_SUMSTATS(ch_sumstats)
    ch_ldsc_out = LDSC_CORRECTION(ch_sumstats_munged.sumstats_munged)

    // Gather filter stats per phenotype and publish combined file
    ch_filter_stats_collected = COLLECT_FILTER_STATS(
        ch_sumstats_munged.filter_stats
            .map { meta, txt -> tuple(record(phenotype: meta.phenotype), txt) }
            .groupTuple(by: 0)
    )

    // Gather LDSC h2 results per phenotype and publish combined file
    ch_ldsc_collected = COLLECT_LDSC_RESULTS(
        ch_ldsc_out.ldsc_h2
            .map { meta, txt -> tuple(record(phenotype: meta.phenotype), txt) }
            .groupTuple(by: 0)
    )

    // One file per cohort and chromosome: [meta, chromosome, file]
    ch_ldsc_corrected = ch_ldsc_out.sumstats_parquet
        .flatMap { meta, files ->
            files.collect { f -> tuple(meta, (f.name =~ /\.chr(\d+)\.parquet$/)[0][1].toInteger(), f) }
        }

    ch_across_populations = ch_ldsc_corrected
        .map { meta, chrom, f ->
            tuple(record(phenotype: meta.phenotype, population: "all", type: meta.type), chrom, f)
        }

    ch_within_populations = ch_ldsc_corrected
        .map { meta, chrom, f ->
            tuple(record(phenotype: meta.phenotype, population: meta.population, type: meta.type), chrom, f)
        }

    // Each task gets its chromosome from every cohort. Sort the files: they arrive
    // in any order, and a different order would make -resume rerun the task.
    ch_meta = META_ANALYZE(
        ch_across_populations.mix(ch_within_populations)
            .groupTuple(by: [0, 1])
            .map { meta, chrom, files -> tuple(meta, chrom, files.sort { f -> f.name }) }
    )
    ch_collected_meta = COLLECT_META_RESULTS(
        ch_meta
            .map { meta, txt ->
                tuple(record(phenotype: meta.phenotype, population: meta.population), txt)
            }
            .groupTuple(by: 0)
    )

    ch_lead = EXTRACT_LEAD_VARIANTS(ch_collected_meta.sumstats)

    // Aggregate lead variants across all populations per phenotype, cluster into loci, flag population-specific hits
    ch_locus_summary = ch_lead.lead_variants
        .map { meta, txt -> tuple(record(phenotype: meta.phenotype), txt) }
        .groupTuple(by: 0)
        | COLLECT_LEAD_VARIANTS

    // Locus plots for all GWS loci — one stacked multi-population regional plot per locus
    ch_all_meta_by_phenotype = ch_collected_meta.sumstats
        .map { meta, f -> [record(phenotype: meta.phenotype), f] }
        .groupTuple(by: 0)

    ch_locus_plots = LOCUS_PLOT(
        ch_locus_summary.locus_summary
            .filter { _meta, locus -> locus.countLines() > 1 }
            .join(ch_all_meta_by_phenotype, by: 0)
    )

    // Heritability estimation on per-population meta results only (ldsc_reference is per-population)
    ch_heritability = HERITABILITY(
        ch_collected_meta.sumstats.filter { meta, _f -> meta.population != "all" }
    )

    // ABF fine-mapping: join collected meta sumstats with lead variants
    // Filter out cases with no GWS hits (header-only lead variants file = 1 line)
    ch_abf = ABF_FINEMAPPING(
        ch_collected_meta.sumstats
            .join(ch_lead.lead_variants, by: 0)
            .filter { _meta, _sumstats, leads -> leads.countLines() > 1 }
    )

    // Tissue and cell type enrichment, only with LD scores from the same population
    ch_enrichment = TISSUE_ENRICHMENT(
        ch_collected_meta.sumstats.filter { meta, _f -> meta.population in enrichment_populations }
    )

    // Manhattan and QQ plots for each input GWAS (post-munging)
    ch_plot_input = PLOT_INPUT_GWAS(ch_sumstats_munged.sumstats_munged)

    // Manhattan and QQ plots for each meta-analysis result
    ch_plot_meta = PLOT_META_GWAS(ch_collected_meta.sumstats)

    // ---------------------------------------------------------------------------
    // QC figures (Issue #4)
    // ---------------------------------------------------------------------------

    // Per-cohort QC plots + summary stats for cross-cohort comparison
    ch_qc_input = QC_INPUT_GWAS(ch_sumstats_munged.sumstats_munged)

    // Join per-phenotype collected tables with grouped per-cohort summaries
    ch_qc_summaries_by_phenotype = ch_qc_input.qc_summary
        .map { meta, tsv -> [record(phenotype: meta.phenotype), tsv] }
        .groupTuple(by: 0)

    ch_qc_cohort = QC_COHORT_SUMMARY(
        ch_filter_stats_collected.filter_stats
            .join(ch_ldsc_collected.ldsc_h2,          by: 0)
            .join(ch_qc_summaries_by_phenotype,        by: 0)
    )

    // Meta-analysis heterogeneity and N_CONTRIBUTIONS QC plots
    ch_qc_meta = QC_META_GWAS(ch_collected_meta.sumstats)

    // 99% credible set size distribution violin plot per phenotype
    ch_qc_credsets = QC_CREDSET_SIZES(
        ch_abf.credset
            .map { meta, f -> [record(phenotype: meta.phenotype), f] }
            .groupTuple(by: 0)
    )

    // ---------------------------------------------------------------------------
    // VEP annotation of credible set variants — opt-in (params.vep_cache)
    // Annotates each credset with one VEP consequence per variant. FLAMES uses the
    // results for every gene, with the CADD scores (params.cadd_snvs).
    // ---------------------------------------------------------------------------

    def ch_vep_annotated  = channel.empty()
    def ch_vep_annotation = channel.empty()
    def ch_vep_files      = channel.empty()
    if (params.vep_cache) {
        ch_vep_prep = PREPARE_VEP_INPUT(ch_abf.credset)
        ch_vep_annotation = VEP(ch_vep_prep.vep_input).vep_annotation
        ch_vep_annotated = ANNOTATE_CREDSET_VEP(
            ch_abf.credset.join(ch_vep_annotation, by: 0)
        ).annotated_credset
        ch_vep_files = ch_vep_annotation.mix(ch_vep_annotated)
    }

    // ---------------------------------------------------------------------------
    // MAGMA / PoPS / FLAMES gene-prioritisation pipeline — opt-in
    //
    // Set params.magma_bfile (and related MAGMA/PoPS params) to enable MAGMA
    // and PoPS. Set params.flames_annotation_data to additionally enable FLAMES.
    // Leave any param null to skip that tier. The core pipeline (harmonisation,
    // meta-analysis, fine-mapping) always runs regardless of these params.
    // ---------------------------------------------------------------------------

    // Files to publish from the optional analyses; these stay empty when they're off
    def ch_magma_files       = channel.empty()
    def ch_pops_files        = channel.empty()
    def ch_flames_inputs     = channel.empty()
    def ch_flames_files      = channel.empty()
    def ch_coloc_files       = channel.empty()

    if (params.magma_bfile) {
        ch_magma_input = PREPARE_MAGMA_INPUT(ch_collected_meta.sumstats)

        ch_magma = MAGMA_GENE(ch_magma_input.magma_input)

        ch_magma_tissue = MAGMA_TISSUE(ch_magma.genes_raw)
        ch_pops_input   = ch_magma.genes_raw.join(ch_magma.genes_out)
        ch_pops         = POPS(ch_pops_input)

        ch_magma_files = ch_magma_input.magma_input
            .mix(ch_magma.genes_raw, ch_magma.genes_out, ch_magma_tissue.gsa_out)
        ch_pops_files = ch_pops.pops_preds

        // FLAMES additionally requires annotation data; ch_abf is always defined
        // (gated upstream by GWS hits) so this reference is always safe
        if (params.flames_annotation_data) {
            ch_flames_prep = PREPARE_FLAMES_INPUTS(ch_abf.credset)

            ch_for_flames = ch_flames_prep.flames_inputs
                .join(ch_pops.pops_preds,      by: 0)
                .join(ch_magma.genes_out,      by: 0)
                .join(ch_magma_tissue.gsa_out, by: 0)
                .join(ch_vep_annotation,       by: 0)

            ch_flames = FLAMES(ch_for_flames)

            ch_flames_files  = ch_flames.annotated.mix(ch_flames.scores)
            // Publish the locus and index files, but not the credsets/ folder
            ch_flames_inputs = ch_flames_prep.flames_inputs
                .map { meta, _credsets, locus, index -> [meta, [locus, index]] }
        }
    }

    // ---------------------------------------------------------------------------
    // HyPrColoc eQTL colocalization — opt-in (params.eqtl_catalog_path)
    // Runs on cross-population ("all") meta only; one job per eQTL study file;
    // results aggregated per phenotype.
    // ---------------------------------------------------------------------------

    def ch_coloc_results = channel.empty()
    if (params.eqtl_catalog_path) {
        ch_eqtl_files = channel.fromPath("${params.eqtl_catalog_path}/*.parquet")

        ch_for_coloc = ch_collected_meta.sumstats
            .filter  { meta, _f -> meta.population == "all" }
            .join(
                ch_lead.lead_variants.filter { meta, _f -> meta.population == "all" },
                by: 0
            )
            .filter { _meta, _sumstats, leads -> leads.countLines() > 1 }
            .combine(ch_eqtl_files)

        ch_hyprcoloc = HYPRCOLOC(ch_for_coloc)

        ch_coloc = COLLECT_HYPRCOLOC(
            ch_hyprcoloc.results
                .map  { meta, tsv -> [record(phenotype: meta.phenotype), tsv] }
                .groupTuple(by: 0)
                .join(
                    ch_hyprcoloc.failures
                        .map  { meta, tsv -> [record(phenotype: meta.phenotype), tsv] }
                        .groupTuple(by: 0),
                    by: 0
                )
        )
        ch_coloc_results = ch_coloc.results
        ch_coloc_files   = ch_coloc.results.mix(ch_coloc.failures)
    }

    // ---------------------------------------------------------------------------
    // Locus annotation: add NEAREST_GENE (from credsets) and optionally
    // PRIORITIZED_GENE from FLAMES gene prioritisation. Always runs when
    // fine-mapping credsets are available. Produces locus_annotated.txt.
    // ---------------------------------------------------------------------------

    ch_credsets_by_phenotype = ch_abf.credset
        .map { meta, f -> [record(phenotype: meta.phenotype), f] }
        .groupTuple(by: 0)

    // One entry per phenotype: [meta, [populations, score directories]]
    def ch_flames_by_phenotype = channel.empty()
    if (ch_flames != null) {
        ch_flames_by_phenotype = ch_flames.scores
            .map { meta, dir -> [record(phenotype: meta.phenotype), [meta.population, dir]] }
            .groupTuple(by: 0)
            .map { meta, pairs ->
                def sorted = pairs.sort { pair -> pair[0] }
                [meta, [sorted.collect { pair -> pair[0] }, sorted.collect { pair -> pair[1] }]]
            }
    }

    // remainder: true keeps phenotypes without GWS hits, which have no
    // credible sets or FLAMES results (issue #28)
    ch_locus_annotated = ANNOTATE_LOCI(
        ch_locus_summary.locus_summary
            .join(ch_credsets_by_phenotype, by: 0, remainder: true)
            .join(ch_flames_by_phenotype,   by: 0, remainder: true)
            .map { meta, locus, credsets, flames ->
                [meta, locus, credsets ?: [], flames ? flames[0] : [], flames ? flames[1] : []]
            }
    )

    // ---------------------------------------------------------------------------
    // HTML reports: QC report and results report, one of each per phenotype.
    // Plots and tables are passed as inputs, so each report waits for them and
    // -resume re-renders it when they change (issue #29).
    // ---------------------------------------------------------------------------

    def run_vep       = params.vep_cache         as boolean
    def run_hyprcoloc = params.eqtl_catalog_path as boolean
    def run_flames    = ch_flames != null

    ch_report_files = channel.empty()
        .mix(
            ch_plot_input.qq_png,
            ch_plot_meta.manhattan_png,
            ch_plot_meta.qq_png,
            ch_qc_input.qc_plots,
            ch_qc_cohort,
            ch_qc_meta,
            ch_qc_credsets,
            ch_locus_plots.png,
            ch_vep_annotated,
            ch_coloc_results
        )
        .map { meta, files -> [record(phenotype: meta.phenotype), files] }
        .groupTuple(by: 0)
        .map { meta, files ->
            def keep = files.flatten().findAll { f -> !f.name.endsWith('.pdf') }
            [meta, keep.sort { f -> f.name }]
        }

    ch_report_input = ch_locus_annotated.locus_annotated
        .join(ch_filter_stats_collected.filter_stats, by: 0, failOnMismatch: true)
        .join(ch_ldsc_collected.ldsc_h2,              by: 0, failOnMismatch: true)
        .join(ch_report_files,                        by: 0, failOnMismatch: true)
        .join(ch_credsets_by_phenotype,               by: 0, remainder: true)
        .map { meta, locus, fs, ldsc, files, credsets ->
            tuple(meta, locus, credsets ?: [], fs, ldsc,
                  run_vep, run_hyprcoloc, run_flames, files)
        }

    ch_reports = RENDER_REPORT(ch_report_input, file("${projectDir}/assets/reports"))

    publish:
    sumstats       = ch_ldsc_out.sumstats_txt
    meta_analysis  = ch_collected_meta.sumstats
    filter_stats   = ch_filter_stats_collected.filter_stats
    ldsc           = ch_ldsc_collected.ldsc_h2
    heritability   = ch_heritability
    enrichment     = ch_enrichment
    lead_variants  = ch_lead.lead_variants.mix(ch_locus_summary.locus_summary, ch_locus_annotated.locus_annotated)
    finemapping    = ch_abf.credset
    manhattan      = ch_plot_input.manhattan_png.mix(
        ch_plot_input.manhattan_pdf, ch_plot_meta.manhattan_png, ch_plot_meta.manhattan_pdf
    )
    qc_plots       = ch_plot_input.qq_png.mix(
        ch_plot_input.qq_pdf, ch_plot_meta.qq_png, ch_plot_meta.qq_pdf,
        ch_qc_input.qc_plots, ch_qc_cohort, ch_qc_meta, ch_qc_credsets
    )
    locus_plots    = ch_locus_plots.png.mix(ch_locus_plots.pdf)
    magma          = ch_magma_files
    pops           = ch_pops_files
    flames_inputs  = ch_flames_inputs
    flames         = ch_flames_files
    vep            = ch_vep_files
    colocalization = ch_coloc_files
    reports        = ch_reports.qc_report.mix(ch_reports.results_report)
}

// Where results are published, relative to the output directory (-output-dir,
// default: results). If two files have the same path, one silently overwrites
// the other, so keep the paths unique. After adding or moving an output, update
// tests/stub/expected_outputs_*.txt.
output {
    sumstats       { path { meta, _files -> "sumstats-processed/${meta.phenotype}" } }
    meta_analysis  { path { meta, _files -> "meta-analysis/${meta.phenotype}" } }
    filter_stats   { path 'filter_stats' }
    ldsc           { path { meta, _files -> "ldsc/${meta.phenotype}" } }
    heritability   { path { meta, _files -> "heritability/${meta.phenotype}" } }
    enrichment     { path { meta, _files -> "enrichment/${meta.phenotype}" } }
    lead_variants  { path { meta, _files -> "lead-variants/${meta.phenotype}" } }
    finemapping    { path { meta, _files -> "finemapping/${meta.phenotype}" } }
    manhattan      { path { meta, _files -> "plots/manhattan/${meta.phenotype}" } }
    qc_plots       { path { meta, _files -> "plots/qc/${meta.phenotype}" } }
    locus_plots    { path { meta, _files -> "plots/locus/${meta.phenotype}" } }
    magma          { path { meta, _files -> "magma/${meta.phenotype}" } }
    pops           { path { meta, _files -> "pops/${meta.phenotype}" } }
    flames_inputs  { path { meta, _files -> "flames/${meta.phenotype}" } }
    flames         { path { meta, _files -> "flames/${meta.phenotype}/${meta.population}" } }
    vep            { path { meta, _files -> "vep/${meta.phenotype}" } }
    colocalization { path { meta, _files -> "colocalization/${meta.phenotype}" } }
    reports        { path { meta, _files -> "reports/${meta.phenotype}" } }
}
