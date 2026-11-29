nextflow.enable.types = true

record Meta {
    phenotype: String
    population: String
}

process PREPARE_VEP_INPUT {
    cpus 1
    container 'ghcr.io/ampregnall/nf-meta-gwas/gwaslab:latest'
    clusterOptions "-R \"rusage[mem=4000]\""

    input:
        tuple(meta: Meta, credset: Path)

    output:
        vep_input: Tuple<Meta, Path> = tuple(meta, file("*.vep"))

    script:
    def prefix = "${meta.phenotype}-${meta.population}"
    """
    prepare_vep_input.py \
        --credset ${credset} \
        --output  ${prefix}.vep_input
    """

    stub:
    def prefix = "${meta.phenotype}-${meta.population}"
    """
    touch ${prefix}.vep_input.vep
    """
}
