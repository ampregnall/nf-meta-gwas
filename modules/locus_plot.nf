nextflow.enable.types = true

record Meta {
    phenotype: String
}

process LOCUS_PLOT {
    cpus 4
    container 'ghcr.io/ampregnall/nf-meta-gwas/gwaslab:latest'
    clusterOptions { "-R \"rusage[mem=${32000 * task.attempt}]\"" }
    maxRetries 2
    errorStrategy { task.exitStatus in 137..140 ? 'retry' : 'finish' }

    input:
        tuple(meta: Meta, locus_summary: Path, sumstats_files: List<Path>)

    output:
        png: Tuple<Meta, Set<Path>> = tuple(meta, files("*.locus.png", optional: true))
        pdf: Tuple<Meta, Set<Path>> = tuple(meta, files("*.locus.pdf", optional: true))

    script:
    def vcf_map = params.population_vcf + [all: params.population_vcf.eur]
    def vcf_map_json = groovy.json.JsonOutput.toJson(vcf_map)
    """
    locus_plot.py \
        --locus_summary ${locus_summary} \
        --sumstats ${sumstats_files.collect { f -> "${f}" }.join(' ')} \
        --phenotype ${meta.phenotype} \
        --gtf ${params.gtf} \
        --population_vcf_map '${vcf_map_json}'
    """

    stub:
    """
    touch 1-500000-1500000-GENE1.locus.png 1-500000-1500000-GENE1.locus.pdf
    """
}
