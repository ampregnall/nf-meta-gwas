nextflow.enable.types = true

record Meta {
    phenotype: String
}

process COLLECT_LEAD_VARIANTS {
    cpus 1
    container 'ghcr.io/ampregnall/nf-meta-gwas/gwaslab:latest'

    input:
        tuple(meta: Meta, lead_files: List<Path>)

    output:
        locus_summary: Tuple<Meta, Path> = tuple(meta, file("*.locus_summary.txt"))

    script:
    def prefix = "${meta.phenotype}"
    """
    collect_lead_variants.py \
      --inputs ${lead_files.collect { f -> "${f}" }.join(' ')} \
      --phenotype ${meta.phenotype} \
      --output ${prefix}
    """

    stub:
    def prefix = "${meta.phenotype}"
    """
    printf 'LOCUS\\tCHR\\tLOCUS_START\\tLOCUS_END\\tPOS\\tEA\\tNEA\\tBETA\\tSE\\tP\\tGENE\\tPOPULATIONS\\tPOPULATION_SPECIFIC\\n' > ${prefix}.locus_summary.txt
    [[ "${meta.phenotype}" == NOHITS* ]] || printf '0\\t1\\t500000\\t1500000\\t1000000\\tG\\tA\\t0.1\\t0.01\\t1e-20\\tGENE1\\tall;eur\\tFalse\\n' >> ${prefix}.locus_summary.txt
    """
}
