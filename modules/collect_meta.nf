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
    """
    sorted_files=\$(ls ${meta_files.join(' ')} | sort -V)
    awk 'NR==1 || FNR>1' \${sorted_files} > ${prefix}.txt
    gzip ${prefix}.txt
    """

    stub:
    def prefix = "${meta.phenotype}-${meta.population}"
    """
    echo "" | gzip > ${prefix}.txt.gz
    """
}
