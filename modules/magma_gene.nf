nextflow.enable.types = true

record Meta {
    phenotype: String
    population: String
}

process MAGMA_GENE {
    cpus 1
    container 'ghcr.io/ampregnall/nf-meta-gwas/magma:latest'
    clusterOptions { "-R \"rusage[mem=${16000 * task.attempt}]\"" }
    maxRetries 2
    errorStrategy { task.exitStatus in 137..140 ? 'retry' : 'finish' }

    input:
        tuple(meta: Meta, magma_input: Path)

    output:
        genes_raw: Tuple<Meta, Path> = tuple(meta, file("*.genes.raw"))
        genes_out: Tuple<Meta, Path> = tuple(meta, file("*.genes.out"))

    script:
    def prefix = "${meta.phenotype}-${meta.population}"
    """
    magma \
        --bfile        ${params.magma_bfile} \
        --gene-annot   ${params.magma_gene_annot} \
        --pval         ${magma_input} use=SNP,P ncol=N \
        --gene-model   snp-wise=mean \
        --out          ${prefix}
    """

    stub:
    def prefix = "${meta.phenotype}-${meta.population}"
    """
    touch ${prefix}.genes.raw ${prefix}.genes.out
    """
}
