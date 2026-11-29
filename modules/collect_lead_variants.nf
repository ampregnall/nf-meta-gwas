process COLLECT_LEAD_VARIANTS {
    cpus 1
    container 'ghcr.io/ampregnall/nf-meta-gwas/gwaslab:latest'
    publishDir { "${launchDir}/results/lead-variants/${meta.phenotype}" }, mode: 'copy'

    input:
        tuple val(meta), path(lead_files)

    output:
        tuple val(meta), path("*.locus_summary.txt"), emit: locus_summary

    script:
    def prefix = "${meta.phenotype}"
    """
    collect_lead_variants.py \
      --inputs ${lead_files} \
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
