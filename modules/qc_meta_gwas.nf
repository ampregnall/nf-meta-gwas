nextflow.enable.types = true

// Two records, so that QC_META_GWAS still needs a population
record PhenotypeMeta {
    phenotype: String
}

record Meta {
    phenotype: String
    population: String
}

process QC_CREDSET_SIZES {
    cpus 1
    container 'ghcr.io/ampregnall/nf-meta-gwas/gwaslab:latest'
    clusterOptions "-R \"rusage[mem=4000]\""

    input:
        tuple(meta: PhenotypeMeta, credset_files: List<Path>)

    output:
        tuple(meta, files("*.{png,pdf}"))

    script:
    def prefix = "${meta.phenotype}"
    """
    qc_meta_gwas.py \
        --credsets ${credset_files.collect { f -> "${f}" }.join(' ')} \
        --phenotype ${meta.phenotype} \
        --output ${prefix}
    """

    stub:
    def prefix = "${meta.phenotype}"
    """
    touch ${prefix}.credset-sizes.png ${prefix}.credset-sizes.pdf
    """
}

process QC_META_GWAS {
    cpus 1
    container 'ghcr.io/ampregnall/nf-meta-gwas/gwaslab:latest'
    clusterOptions "-R \"rusage[mem=8000]\""

    input:
        tuple(meta: Meta, sumstats: Path)

    output:
        tuple(meta, files("*.{png,pdf}"))

    script:
    def prefix = "${meta.phenotype}-${meta.population}-meta"
    """
    qc_meta_gwas.py \
        --input  ${sumstats} \
        --output ${prefix}
    """

    stub:
    def prefix = "${meta.phenotype}-${meta.population}-meta"
    """
    touch ${prefix}.stub.png ${prefix}.stub.pdf
    """
}
