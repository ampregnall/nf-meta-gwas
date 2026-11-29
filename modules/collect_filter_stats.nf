nextflow.enable.types = true

record Meta {
    phenotype: String
}

process COLLECT_FILTER_STATS {
    cpus 1

    input:
        tuple(meta: Meta, filter_stats_files: List<Path>)

    output:
        filter_stats: Tuple<Meta, Path> = tuple(meta, file("*.filter_stats.txt"))

    script:
    def prefix = "${meta.phenotype}"
    """
    awk 'NR==1 || FNR>1' ${filter_stats_files.collect { f -> "${f}" }.join(' ')} > ${prefix}.filter_stats.txt
    """

    stub:
    def prefix = "${meta.phenotype}"
    """
    touch ${prefix}.filter_stats.txt
    """
}
