nextflow.enable.types = true

record Meta {
    phenotype: String
    population: String
}

process TISSUE_ENRICHMENT {
    cpus 1
    container 'ghcr.io/ampregnall/nf-meta-gwas/gwaslab:latest'
    clusterOptions { "-R \"rusage[mem=${24000 * task.attempt}]\"" }
    maxRetries 4
    errorStrategy { task.exitStatus in 137..140 ? 'retry' : 'finish' }

    input:
        tuple(meta: Meta, sumstats: Path)

    output:
        tuple(meta, file("*.enrichment.txt"))

    script:
    def prefix = "${meta.phenotype}-${meta.population}"
    def ldbaseline = params.ldbaseline
    """
    enrichment.py \
      --input ${sumstats} \
      --output ${prefix}.enrichment.txt \
      --ldbaseline ${ldbaseline} \
      --ldcts ${params.ldcts} \
      --weights ${params.ldcts_weights}
    """

    stub:
    def prefix = "${meta.phenotype}-${meta.population}"
    """
    touch ${prefix}.enrichment.txt
    """
}
