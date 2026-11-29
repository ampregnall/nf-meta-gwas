nextflow.enable.types = true

record Meta {
    phenotype: String
    type: String
    population: String
    cohort: String
    col_overrides: String
}

process MUNGE_SUMSTATS {
    cpus 4
    container 'ghcr.io/ampregnall/nf-meta-gwas/gwaslab:latest'
    clusterOptions { "-R \"rusage[mem=${48000 * task.attempt}]\"" }
    maxRetries 4
    errorStrategy { task.exitStatus in 137..140 ? 'retry' : 'finish' }

    input:
        tuple(meta: Meta, sumstats: Path)

    output:
        sumstats_munged: Tuple<Meta, Path> = tuple(meta, file("*.sumstats.munged.txt.gz"))
        filter_stats: Tuple<Meta, Path> = tuple(meta, file("*.filter_stats.txt"))

    script:
    def prefix = "${meta.phenotype}-${meta.cohort}-${meta.population}"
    def popvcf = params.population_vcf[meta.population]
    def ldsc = params.ldsc_reference[meta.population]
    def override_arg = meta.col_overrides ? "--col_overrides '${meta.col_overrides}'" : ""
    """
    munge_sumstats.py \
      --input ${sumstats} \
      --output ${prefix} \
      --type ${meta.type} \
      --mac ${params.mac} \
      --chain ${params.chain} \
      --fasta ${params.fasta} \
      --dbsnp ${params.dbsnp} \
      --popvcf ${popvcf} \
      --ldsc ${ldsc} \
      --threads ${task.cpus} \
      --phenotype ${meta.phenotype} \
      --cohort ${meta.cohort} \
      --population ${meta.population} \
      ${override_arg}
    """

    stub:
    def prefix = "${meta.phenotype}-${meta.cohort}-${meta.population}"
    """
    echo "" | gzip > ${prefix}.sumstats.munged.txt.gz
    touch ${prefix}.filter_stats.txt
    """
}
