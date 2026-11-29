nextflow.enable.types = true

record Meta {
    phenotype: String
}

process COLLECT_LDSC_RESULTS {
    cpus 1

    input:
        tuple(meta: Meta, ldsc_files: List<Path>)

    output:
        ldsc_h2: Tuple<Meta, Path> = tuple(meta, file("*.ldsc_h2.txt"))

    script:
    def prefix = "${meta.phenotype}"
    """
    awk 'NR==1 || FNR>1' ${ldsc_files.collect { f -> "${f}" }.join(' ')} > ${prefix}.ldsc_h2.txt
    """

    stub:
    def prefix = "${meta.phenotype}"
    """
    touch ${prefix}.ldsc_h2.txt
    """
}
