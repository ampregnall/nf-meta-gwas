nextflow.enable.types = true

record Meta {
    phenotype: String
    population: String
}

process ABF_FINEMAPPING {
    cpus 1
    label 'mem_32'

    input:
        tuple(meta: Meta, sumstats: Path, lead_variants: Path)

    output:
        credset: Tuple<Meta, Path> = tuple(meta, file("*.credset.txt"))

    script:
    def prefix = "${meta.phenotype}-${meta.population}"
    """
    bayesian_finemapping.R \
      --input ${sumstats} \
      --lead ${lead_variants} \
      --output ${prefix} \
      --phenotype ${meta.phenotype} \
      --population ${meta.population}
    """

    stub:
    def prefix = "${meta.phenotype}-${meta.population}"
    """
    touch ${prefix}.credset.txt
    """
}
