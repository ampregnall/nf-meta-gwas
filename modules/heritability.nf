nextflow.enable.types = true

record Meta {
    phenotype: String
    population: String
}

process HERITABILITY {
    cpus 1
    container 'ghcr.io/ampregnall/nf-meta-gwas/gwaslab:latest'
    memory { 16.GB + (12.GB * (task.attempt - 1)) }
    maxRetries 4
    errorStrategy { task.exitStatus in 137..140 ? 'retry' : 'finish' }

    input:
        tuple(meta: Meta, sumstats: Path)

    output:
        tuple(meta, file("*.ldsc_h2.txt"))

    script:
    def prefix = "${meta.phenotype}-${meta.population}"
    def ldsc = params.ldsc_reference[meta.population]
    """
    heritability.py \
      --input ${sumstats} \
      --output ${prefix} \
      --ldsc ${ldsc} \
      --phenotype ${meta.phenotype} \
      --cohort meta \
      --population ${meta.population}
    """

    stub:
    def prefix = "${meta.phenotype}-${meta.population}"
    """
    touch ${prefix}.ldsc_h2.txt
    """
}
