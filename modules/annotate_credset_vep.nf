nextflow.enable.types = true

record Meta {
    phenotype: String
    population: String
}

process ANNOTATE_CREDSET_VEP {
    cpus 1
    container 'ghcr.io/ampregnall/nf-meta-gwas/gwaslab:latest'
    clusterOptions "-R \"rusage[mem=4000]\""

    input:
        tuple(meta: Meta, credset: Path, vep_annotation: Path)

    output:
        annotated_credset: Tuple<Meta, Path> = tuple(meta, file("*.vep_annotated_credset.txt"))

    script:
    def prefix = "${meta.phenotype}-${meta.population}"
    """
    annotate_credset_vep.py \\
        --credset    ${credset} \\
        --vep_output ${vep_annotation} \\
        --output     ${prefix}.vep_annotated_credset.txt
    """

    stub:
    def prefix = "${meta.phenotype}-${meta.population}"
    """
    touch ${prefix}.vep_annotated_credset.txt
    """
}
