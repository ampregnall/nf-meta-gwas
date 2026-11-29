nextflow.enable.types = true

record Meta {
    phenotype: String
    population: String
}

process VEP {
    cpus 4
    container 'ensemblorg/ensembl-vep:release_113.4'
    clusterOptions { "-R \"rusage[mem=${8000 * task.attempt}]\"" }
    maxRetries 2
    errorStrategy { task.exitStatus in 137..140 ? 'retry' : 'finish' }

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
