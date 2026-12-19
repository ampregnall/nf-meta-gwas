nextflow.enable.types = true

record Meta {
    phenotype: String
    population: String
    type: String
}

process META_ANALYZE {
    cpus 1
    label 'mem_48'
    
    input:
        tuple(meta: Meta, sumstats: List<Path>, chrom: Integer)

    output:
        tuple(meta, file("*.txt"))

    script:
    def prefix = "${meta.phenotype}-${meta.population}"
    """
    meta_analysis.R \
      --output ${prefix} \
      --type ${meta.type} \
      --chr ${chrom}
    """

    stub:
    def prefix = "${meta.phenotype}-${meta.population}"
    """
    touch ${prefix}.chr${chrom}.txt
    """
}
