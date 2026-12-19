nextflow.enable.types = true

record Meta {
    phenotype: String
    population: String
}

process VEP {
    cpus 4
    label 'mem_8'

    input:
        tuple(meta: Meta, vep_input: Path)

    output:
        vep_annotation: Tuple<Meta, Path> = tuple(meta, file("*.vep_annotation.tab"))

    script:
    def prefix = "${meta.phenotype}-${meta.population}"
    """
    vep \\
        --input_file  ${vep_input} \\
        --output_file ${prefix}.vep_annotation.tab \\
        --cache \\
        --offline \\
        --pick \\
        --symbol \\
        --variant_class \\
        --tab \\
        --fields "Uploaded_variation,SYMBOL,Consequence,IMPACT,VARIANT_CLASS" \\
        --dir         ${params.vep_cache} \\
        --species     homo_sapiens \\
        --assembly    GRCh38 \\
        --force_overwrite \\
        --fork        ${task.cpus}
    """

    stub:
    def prefix = "${meta.phenotype}-${meta.population}"
    """
    touch ${prefix}.vep_annotation.tab
    """
}
