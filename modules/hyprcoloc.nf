nextflow.enable.types = true

record Meta {
    phenotype: String
    population: String
}

process HYPRCOLOC {
    cpus 1
    container 'ghcr.io/ampregnall/nf-meta-gwas/meta-analysis:latest'
    clusterOptions { "-R \"rusage[mem=${16000 * task.attempt}]\"" }
    maxRetries 2
    errorStrategy { task.exitStatus in 137..140 ? 'retry' : 'finish' }

    input:
        tuple(meta: Meta, sumstats: Path, lead_variants: Path, eqtl_parquet: Path)

    output:
        results: Tuple<Meta, Path> = tuple(meta, file("*.hyprcoloc.tsv"))
        failures: Tuple<Meta, Path> = tuple(meta, file("*.hyprcoloc.failures.tsv"))

    script:
    def study_name = eqtl_parquet.baseName
    def prefix     = "${meta.phenotype}-${meta.population}-${study_name}"
    """
    hyprcoloc_eqtl.R \\
        --sumstats     ${sumstats} \\
        --lead         ${lead_variants} \\
        --eqtl_parquet ${eqtl_parquet} \\
        --output       ${prefix} \\
        --phenotype    ${meta.phenotype} \\
        --population   ${meta.population} \\
        --eqtl_study   ${study_name}
    """

    stub:
    def prefix = "${meta.phenotype}-${meta.population}-${eqtl_parquet.baseName}"
    """
    touch ${prefix}.hyprcoloc.tsv ${prefix}.hyprcoloc.failures.tsv
    """
}
