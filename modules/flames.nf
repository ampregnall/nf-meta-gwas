nextflow.enable.types = true

// The script doesn't use meta, but main.nf reads these fields from the outputs
record Meta {
    phenotype: String
    population: String
}

process FLAMES {
    cpus 1
    container 'ghcr.io/ampregnall/nf-meta-gwas/flames:latest'
    clusterOptions { "-R \"rusage[mem=${8000 * task.attempt}]\"" }
    maxRetries 2
    errorStrategy { task.exitStatus in 137..140 ? 'retry' : 'finish' }

    input:
        tuple(
            meta: Meta,
            credsets_dir: Path,
            genomic_locus: Path,
            index_file: Path,
            pops_preds: Path,
            genes_out: Path,
            gsa_out: Path
        )

    output:
        annotated: Tuple<Meta, Path> = tuple(meta, file("flames-annotate/"))
        scores: Tuple<Meta, Path> = tuple(meta, file("flames-scores/"))

    script:
    """
    mkdir -p flames-annotate flames-scores

    FLAMES.py annotate \
        -o  flames-annotate \
        -a  ${params.flames_annotation_data} \
        -p  ${pops_preds} \
        -m  ${genes_out} \
        -mt ${gsa_out} \
        --ch ${params.flameschain} \
        --GenomicRiskLoci ${genomic_locus} \
        -id ${index_file} \
        --build      GRCh38 \
        --credset_95 False

    FLAMES.py FLAMES \
        -id ${index_file} \
        -o  flames-scores
    """

    stub:
    """
    mkdir -p flames-annotate flames-scores
    touch flames-annotate/stub.txt flames-scores/stub.txt
    """
}
