nextflow.enable.types = true

record Meta {
    phenotype: String
}

process QC_COHORT_SUMMARY {
    cpus 1
    container 'ghcr.io/ampregnall/nf-meta-gwas/gwaslab:latest'
    clusterOptions "-R \"rusage[mem=8000]\""

    input:
        tuple(meta: Meta, filter_stats: Path, ldsc_h2: Path, qc_summaries: List<Path>)

    output:
        tuple(meta, files("*.{png,pdf}"))

    script:
    def prefix = "${meta.phenotype}"
    """
    qc_cohort_summary.py \
        --filter_stats ${filter_stats} \
        --ldsc_h2      ${ldsc_h2} \
        --qc_summaries ${qc_summaries.collect { f -> "${f}" }.join(' ')} \
        --output       ${prefix}
    """

    stub:
    def prefix = "${meta.phenotype}"
    """
    touch ${prefix}.stub.png ${prefix}.stub.pdf
    """
}
