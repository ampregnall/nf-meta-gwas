process ANNOTATE_LOCI {
    cpus 1
    container 'ghcr.io/ampregnall/nf-meta-gwas/gwaslab:latest'
    clusterOptions "-R \"rusage[mem=4000]\""
    publishDir { "${launchDir}/results/lead-variants/${meta.phenotype}" }, mode: 'copy'

    input:
        // credsets and the FLAMES inputs are empty lists when there are none
        tuple val(meta),
              path(locus_summary),
              path(credsets),
              val(flames_populations),
              path(flames_dirs, stageAs: 'flames??/*')

    output:
        tuple val(meta), path("*.locus_annotated.txt"), emit: locus_annotated

    script:
    def prefix = "${meta.phenotype}"
    def dirs        = flames_dirs instanceof List ? flames_dirs : [flames_dirs]
    def pairs       = [flames_populations, dirs].transpose().collect { pop, dir -> "${pop}=${dir}" }
    def flamesArg   = pairs  ? "--flames ${pairs.join(' ')}" : ""
    def credsetsArg = credsets ? "--credsets ${credsets}"    : ""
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
