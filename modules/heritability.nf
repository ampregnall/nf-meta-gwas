nextflow.enable.types = true

record Meta {
    phenotype: String
    population: String
}

process HERITABILITY {
    cpus 1
    label 'mem_16'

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
