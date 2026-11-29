nextflow.enable.types = true

record Meta {
    phenotype: String
    population: String
}

process HYPRCOLOC {
    cpus 1
    label 'mem_16'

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
