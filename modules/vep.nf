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

    // Each variant has a row for every transcript, because FLAMES needs the
    // consequences for every gene. PICK marks the row for the reports.
    // --safe stops the run if the CADD plugin can't load.
    script:
    def prefix = "${meta.phenotype}-${meta.population}"
    def cadd = params.cadd_snvs ? "--plugin CADD,snv=${params.cadd_snvs}" : ''
    """
    vep \\
        --input_file  ${vep_input} \\
        --format      vcf \\
        --output_file ${prefix}.vep_annotation.tab \\
        --cache \\
        --offline \\
        --flag_pick \\
        --safe \\
        --no_stats \\
        --symbol \\
        --variant_class \\
        --tab \\
        --fields "Uploaded_variation,Gene,SYMBOL,Consequence,IMPACT,VARIANT_CLASS,PICK,CADD_PHRED" \\
        ${cadd} \\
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
