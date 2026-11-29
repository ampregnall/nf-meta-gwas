nextflow.enable.types = true

record Meta {
    phenotype: String
    population: String
}

process MAGMA_TISSUE {
    cpus 1
    container 'ghcr.io/ampregnall/nf-meta-gwas/magma:latest'
    clusterOptions { "-R \"rusage[mem=${8000 * task.attempt}]\"" }
    maxRetries 2
    errorStrategy { task.exitStatus in 137..140 ? 'retry' : 'finish' }

    input:
        tuple(meta: Meta, genes_raw: Path)

    output:
        gsa_out: Tuple<Meta, Path> = tuple(meta, file("*.gsa.out"))

    script:
    def prefix = "${meta.phenotype}-${meta.population}-gtex"
    """
    magma \
        --gene-results ${genes_raw} \
        --gene-covar   ${params.magma_gtex_covar} \
        --out          ${prefix}
    """

    stub:
    def prefix = "${meta.phenotype}-${meta.population}-gtex"
    """
    touch ${prefix}.gsa.out
    """
}
