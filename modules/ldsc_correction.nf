nextflow.enable.types = true

record Meta {
    phenotype: String
    population: String
    cohort: String
}

process LDSC_CORRECTION {
    cpus 1
    container 'ghcr.io/ampregnall/nf-meta-gwas/gwaslab:latest'
    memory { 16.GB + (12.GB * (task.attempt - 1)) }
    maxRetries 4
    errorStrategy { task.exitStatus in 137..140 ? 'retry' : 'finish' }
    input:
        tuple(meta: Meta, sumstats: Path)
    output:
        sumstats_parquet: Tuple<Meta, Path> = tuple(meta, file("*.sumstats.parquet"))
        sumstats_txt: Tuple<Meta, Path> = tuple(meta, file("*.sumstats.processed.txt.gz"))
        ldsc_h2: Tuple<Meta, Path> = tuple(meta, file("*.ldsc_h2.txt"))
    script:
    def prefix = "${meta.phenotype}-${meta.cohort}-${meta.population}"
    def ldsc = params.ldsc_reference[meta.population]
    """
    ldsc.py \
      --input ${sumstats} \
      --output ${prefix} \
      --ldsc ${ldsc} \
      --phenotype ${meta.phenotype} \
      --cohort ${meta.cohort} \
      --population ${meta.population} \
      --gtf ${params.gtf}
    """

    stub:
    def prefix = "${meta.phenotype}-${meta.cohort}-${meta.population}"
    """
    touch ${prefix}.sumstats.parquet ${prefix}.ldsc_h2.txt
    echo "" | gzip > ${prefix}.sumstats.processed.txt.gz
    """
}
