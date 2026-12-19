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
        // One file per cohort, with only this chromosome
        tuple(meta: Meta, chrom: Integer, sumstats: List<Path>)

    output:
        tuple(meta, file("*.txt"))

    script:
    def prefix = "${meta.phenotype}-${meta.population}"
    """
    meta_analysis.R \
      --inputs ${sumstats.collect { f -> "${f}" }.join(' ')} \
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
