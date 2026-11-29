nextflow.enable.types = true

record Meta {
    phenotype: String
    population: String
}

process EXTRACT_LEAD_VARIANTS {
    cpus 1
    container 'ghcr.io/ampregnall/nf-meta-gwas/gwaslab:latest'
    clusterOptions { "-R \"rusage[mem=${16000 * task.attempt}]\"" }
    maxRetries 4
    errorStrategy { task.exitStatus in 137..140 ? 'retry' : 'finish' }

    input:
        tuple(meta: Meta, sumstats: Path)

    output:
        lead_variants: Tuple<Meta, Path> = tuple(meta, file("*.lead.variants.txt"))

    script:
    def prefix = "${meta.phenotype}-${meta.population}"
    """
    lead_variants.py \
      --input ${sumstats} \
      --output ${prefix} \
      --phenotype ${meta.phenotype} \
      --cohort meta \
      --population ${meta.population} \
      --gtf ${params.gtf}
    """

    stub:
    def prefix = "${meta.phenotype}-${meta.population}"
    """
    printf 'SNPID\\trsID\\tCHR\\tPOS\\tEA\\tNEA\\tBETA\\tSE\\tP\\tGENE\\n' > ${prefix}.lead.variants.txt
    # Phenotypes named NOHITS* have a header-only file, like a real run without GWS hits
    [[ "${meta.phenotype}" == NOHITS* ]] || printf '1:1000000:A:G\\trs1\\t1\\t1000000\\tG\\tA\\t0.1\\t0.01\\t1e-20\\tGENE1\\n' >> ${prefix}.lead.variants.txt
    """
}
