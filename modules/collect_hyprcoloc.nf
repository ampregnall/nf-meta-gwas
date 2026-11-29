nextflow.enable.types = true

record Meta {
    phenotype: String
}

process COLLECT_HYPRCOLOC {
    cpus 1

    input:
        tuple(meta: Meta, result_files: List<Path>, failure_files: List<Path>)

    output:
        results: Tuple<Meta, Path> = tuple(meta, file("*.hyprcoloc.tsv"))
        failures: Tuple<Meta, Path> = tuple(meta, file("*.hyprcoloc.failures.tsv"))

    script:
    def prefix = "${meta.phenotype}"
    """
    awk 'NR==1 || FNR>1' ${result_files.collect { f -> "${f}" }.join(' ')}  > ${prefix}.hyprcoloc.tsv
    awk 'NR==1 || FNR>1' ${failure_files.collect { f -> "${f}" }.join(' ')} > ${prefix}.hyprcoloc.failures.tsv
    """

    stub:
    def prefix = "${meta.phenotype}"
    """
    touch ${prefix}.hyprcoloc.tsv ${prefix}.hyprcoloc.failures.tsv
    """
}
