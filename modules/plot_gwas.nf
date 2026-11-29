nextflow.enable.types = true

record Meta {
    phenotype: String
    population: String
    cohort: String?  // missing for meta-analysis results
}

process PLOT_GWAS {
    cpus 2
    container 'ghcr.io/ampregnall/nf-meta-gwas/gwaslab:latest'
    clusterOptions { "-R \"rusage[mem=${8000 * task.attempt}]\"" }
    maxRetries 2
    errorStrategy { task.exitStatus in 137..140 ? 'retry' : 'finish' }

    input:
        tuple(meta: Meta, sumstats: Path)

    output:
        manhattan_png: Tuple<Meta, Path> = tuple(meta, file("*.manhattan.png"))
        manhattan_pdf: Tuple<Meta, Path> = tuple(meta, file("*.manhattan.pdf"))
        qq_png: Tuple<Meta, Path> = tuple(meta, file("*.qq.png"))
        qq_pdf: Tuple<Meta, Path> = tuple(meta, file("*.qq.pdf"))

    script:
    def prefix = meta.cohort
        ? "${meta.phenotype}-${meta.cohort}-${meta.population}"
        : "${meta.phenotype}-${meta.population}-meta"
    """
    plot_gwas.py \
      --input  ${sumstats} \
      --output ${prefix} \
      --gtf    ${params.gtf}
    """

    stub:
    def prefix = meta.cohort
        ? "${meta.phenotype}-${meta.cohort}-${meta.population}"
        : "${meta.phenotype}-${meta.population}-meta"
    """
    touch ${prefix}.manhattan.png ${prefix}.manhattan.pdf ${prefix}.qq.png ${prefix}.qq.pdf
    """
}
