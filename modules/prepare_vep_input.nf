nextflow.enable.types = true

record Meta {
    phenotype: String
    population: String
}

process PREPARE_VEP_INPUT {
    cpus 1
    label 'mem_4'

    input:
        tuple(meta: Meta, credset: Path)

    output:
        vep_input: Tuple<Meta, Path> = tuple(meta, file("*.vep_input.vcf"))

    script:
    def prefix = "${meta.phenotype}-${meta.population}"
    """
    prepare_vep_input.py \
        --credset ${credset} \
        --output  ${prefix}.vep_input.vcf
    """

    stub:
    def prefix = "${meta.phenotype}-${meta.population}"
    """
    touch ${prefix}.vep_input.vcf
    """
}
