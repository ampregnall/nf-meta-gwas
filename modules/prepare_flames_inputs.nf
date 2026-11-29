nextflow.enable.types = true

record Meta {
    phenotype: String
    population: String
}

process PREPARE_FLAMES_INPUTS {
    cpus 1
    container 'ghcr.io/ampregnall/nf-meta-gwas/meta-analysis:latest'
    clusterOptions "-R \"rusage[mem=8000]\""

    input:
        tuple(meta: Meta, credset: Path)

    output:
        flames_inputs: Tuple<Meta, Path, Path, Path> = tuple(
            meta,
            file("credsets/"),
            file("*.genomic-locus.txt"),
            file("*.index.txt")
        )

    script:
    def prefix = "${meta.phenotype}-${meta.population}"
    """
    prepare_flames_inputs.R \
        --credset ${credset} \
        --output  ${prefix}
    """

    stub:
    def prefix = "${meta.phenotype}-${meta.population}"
    """
    mkdir credsets
    touch credsets/1.txt ${prefix}.genomic-locus.txt ${prefix}.index.txt
    """
}
