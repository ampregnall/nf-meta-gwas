nextflow.enable.types = true

record Meta {
    phenotype: String
}

process ANNOTATE_LOCI {
    cpus 1
    container 'ghcr.io/ampregnall/nf-meta-gwas/gwaslab:latest'
    clusterOptions "-R \"rusage[mem=4000]\""

    input:
        // credsets and the FLAMES inputs are empty lists when there are none. credsets
        // is a List because Nextflow warns when a Bag input gets an empty list. The
        // FLAMES inputs are matched by position, so they must keep their order.
        tuple(
            meta: Meta,
            locus_summary: Path,
            credsets: List<Path>,
            flames_populations: List<String>,
            flames_dirs: List<Path>
        )

    stage:
        stageAs flames_dirs, 'flames??/*'

    output:
        locus_annotated: Tuple<Meta, Path> = tuple(meta, file("*.locus_annotated.txt"))

    script:
    def prefix = "${meta.phenotype}"
    def pairs       = flames_populations.withIndex().collect { pop, i -> "${pop}=${flames_dirs[i]}" }
    def flamesArg   = pairs  ? "--flames ${pairs.join(' ')}" : ""
    def credsetsArg = credsets ? "--credsets ${credsets.collect { f -> "${f}" }.join(' ')}" : ""
    """
    annotate_loci.py \
        --locus_summary ${locus_summary} \
        ${credsetsArg} \
        ${flamesArg} \
        --output ${prefix}.locus_annotated.txt
    """

    stub:
    def prefix = "${meta.phenotype}"
    """
    touch ${prefix}.locus_annotated.txt
    """
}
