nextflow.enable.types = true

record Meta {
    phenotype: String
    population: String
    cohort: String
}

process QC_INPUT_GWAS {
    cpus 1
    label 'mem_8'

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
