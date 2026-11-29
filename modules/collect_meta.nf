nextflow.enable.types = true

record Meta {
    phenotype: String
    population: String
}

process COLLECT_META_RESULTS {
    cpus 1

    input:
        tuple(meta: Meta, meta_files: List<Path>)

    output:
        sumstats: Tuple<Meta, Path> = tuple(meta, file("*.txt.gz"))

    script:
    def prefix = "${meta.phenotype}-${meta.population}"
    // "${f}" escapes special characters in the name, but join() alone doesn't.
    // ls would then skip the file, and the pipe would hide the error.
    def files = meta_files.collect { f -> "${f}" }.join(' ')
    """
    sorted_files=\$(ls ${files} | sort -V)
    awk 'NR==1 || FNR>1' \${sorted_files} > ${prefix}.txt
    gzip ${prefix}.txt
    """

    stub:
    def prefix = "${meta.phenotype}-${meta.population}"
    """
    echo "" | gzip > ${prefix}.txt.gz
    """
}
