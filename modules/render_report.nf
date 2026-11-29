nextflow.enable.types = true

record Meta {
    phenotype: String
}

process RENDER_REPORT {
    cpus 2
    container 'ghcr.io/ampregnall/nf-meta-gwas/reports:latest'
    clusterOptions "-R \"rusage[mem=8000]\""

    input:
        tuple(
            meta: Meta,
            locus_annotated: Path,
            credsets: List<Path>,  // empty list when there are no GWS hits
            filter_stats: Path,
            ldsc_h2: Path,
            has_vep: Boolean,
            has_hyprcoloc: Boolean,
            has_flames: Boolean,
            report_files: List<Path>
        )
        templates: Path

    stage:
        stageAs report_files, 'report_files/*'
        stageAs templates, 'templates'

    output:
        qc_report: Tuple<Meta, Path> = tuple(meta, file("*.qc.html"))
        results_report: Tuple<Meta, Path> = tuple(meta, file("*.results.html"))

    script:
    def prefix      = "${meta.phenotype}"
    def credsetsArg = credsets ? "--credsets ${credsets.collect { f -> "${f}" }.join(' ')}" : ""
    def vepFlag     = has_vep       ? "--has_vep"       : ""
    def hyprFlag    = has_hyprcoloc ? "--has_hyprcoloc" : ""
    def flamesFlag  = has_flames    ? "--has_flames"    : ""
    """
    render_reports.py \\
        --phenotype       ${prefix} \\
        --files_dir       report_files \\
        --locus_annotated ${locus_annotated} \\
        ${credsetsArg} \\
        --filter_stats    ${filter_stats} \\
        --ldsc_h2         ${ldsc_h2} \\
        ${vepFlag} \\
        ${hyprFlag} \\
        ${flamesFlag} \\
        --templates_dir   ${templates} \\
        --output_prefix   ${prefix}
    """

    stub:
    def prefix = "${meta.phenotype}"
    """
    touch ${prefix}.qc.html ${prefix}.results.html
    """
}
