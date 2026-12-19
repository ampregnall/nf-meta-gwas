nextflow.enable.types = true

record Meta {
    phenotype: String
    population: String
    cohort: String
}

process LDSC_CORRECTION {
    cpus 1
    label 'mem_16'
    input:
        tuple(meta: Meta, sumstats: Path)
    output:
        // One file per chromosome: <prefix>.chr1.parquet to <prefix>.chr22.parquet
        sumstats_parquet: Tuple<Meta, Set<Path>> = tuple(meta, files("*.chr*.parquet"))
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
    touch ${prefix}.chr{1..22}.parquet ${prefix}.ldsc_h2.txt
    echo "" | gzip > ${prefix}.sumstats.processed.txt.gz
    """
}
