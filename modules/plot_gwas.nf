nextflow.enable.types = true

record Meta {
    phenotype: String
    population: String
    cohort: String?  // missing for meta-analysis results
}

process PLOT_GWAS {
    cpus 2
    label 'mem_8'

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
