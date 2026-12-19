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
    label 'mem_48'

    input:
        tuple(meta: Meta, sumstats: Path)

    output:
        sumstats_munged: Tuple<Meta, Path> = tuple(meta, file("*.sumstats.munged.txt.gz"))
        filter_stats: Tuple<Meta, Path> = tuple(meta, file("*.filter_stats.txt"))

    script:
    def prefix = "${meta.phenotype}-${meta.cohort}-${meta.population}"
    def indels = params.keep_indels ? 'keep' : 'remove'
    def override_arg = meta.col_overrides ? "--col_overrides '${meta.col_overrides}'" : ""
    """
    munge_sumstats.R \
      --input ${sumstats} \
      --output ${prefix} \
      --type ${meta.type} \
      --mac ${params.mac} \
      --indels ${indels} \
      --chain ${params.chain} \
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
