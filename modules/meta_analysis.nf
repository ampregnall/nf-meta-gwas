nextflow.enable.types = true

record Meta {
    phenotype: String
    population: String
    type: String
}

process META_ANALYZE {
    cpus 1
    container 'ghcr.io/ampregnall/nf-meta-gwas/meta-analysis:latest'
    clusterOptions { "-R \"rusage[mem=${48000 * task.attempt}]\"" }
    maxRetries 4
    errorStrategy { task.exitStatus in 137..140 ? 'retry' : 'finish' }
    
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
