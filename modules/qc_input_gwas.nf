nextflow.enable.types = true

record Meta {
    phenotype: String
    population: String
    cohort: String
}

process QC_INPUT_GWAS {
    cpus 1
    container 'ghcr.io/ampregnall/nf-meta-gwas/gwaslab:latest'
    clusterOptions { "-R \"rusage[mem=${8000 * task.attempt}]\"" }
    maxRetries 2
    errorStrategy { task.exitStatus in 137..140 ? 'retry' : 'finish' }

    input:
        tuple(meta: Meta, sumstats: Path)

    output:
        qc_plots: Tuple<Meta, Set<Path>> = tuple(meta, files("*.{png,pdf}", optional: true))
        qc_summary: Tuple<Meta, Path> = tuple(meta, file("*.qc-summary.tsv"))

    script:
    def prefix = "${meta.phenotype}-${meta.cohort}-${meta.population}"
    """
    qc_input_gwas.py \
        --input      ${sumstats} \
        --output     ${prefix} \
        --phenotype  ${meta.phenotype} \
        --cohort     ${meta.cohort} \
        --population ${meta.population}
    """

    stub:
    def prefix = "${meta.phenotype}-${meta.cohort}-${meta.population}"
    """
    touch ${prefix}.stub.png ${prefix}.stub.pdf ${prefix}.qc-summary.tsv
    """
}
