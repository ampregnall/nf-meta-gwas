nextflow.enable.types = true

record Meta {
    phenotype: String
    population: String
}

process PREPARE_MAGMA_INPUT {
    cpus 1
    container 'ghcr.io/ampregnall/nf-meta-gwas/magma:latest'
    clusterOptions "-R \"rusage[mem=8000]\""

    input:
        tuple(meta: Meta, sumstats: Path)

    output:
        magma_input: Tuple<Meta, Path> = tuple(meta, file("*.magma-input.txt"))

    script:
    def prefix = "${meta.phenotype}-${meta.population}"
    """
    prepare_magma_input.py \
        --input  ${sumstats} \
        --output ${prefix}.magma-input.txt
    """

    stub:
    def prefix = "${meta.phenotype}-${meta.population}"
    """
    touch ${prefix}.magma-input.txt
    """
}
