process COLLECT_FILTER_STATS {
    cpus 1

    input:
        tuple val(meta), path(filter_stats_files)

    output:
        tuple val(meta), path("*.filter_stats.txt"), emit: filter_stats

    script:
    def prefix = "${meta.phenotype}"
    """
    awk 'NR==1 || FNR>1' ${filter_stats_files} > ${prefix}.filter_stats.txt
    """

    stub:
    def prefix = "${meta.phenotype}"
    """
    touch ${prefix}.filter_stats.txt
    """
}
