nextflow.enable.types = true

record Meta {
    phenotype: String
    population: String
}

process TISSUE_ENRICHMENT {
    cpus 1
    label 'mem_24'

    input:
        tuple(meta: Meta, sumstats: Path)

    output:
        tuple(meta, file("*.enrichment.txt"))

    script:
    def prefix = "${meta.phenotype}-${meta.population}"
    """
    enrichment.py \
      --input ${sumstats} \
      --output ${prefix}.enrichment.txt \
      --ldbaseline ${params.ldbaseline[meta.population]} \
      --ldcts ${params.ldcts[meta.population]} \
      --weights ${params.ldcts_weights[meta.population]}
    """

    stub:
    def prefix = "${meta.phenotype}-${meta.population}"
    """
    touch ${prefix}.enrichment.txt
    """
}
