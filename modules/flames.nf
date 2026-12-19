nextflow.enable.types = true

// The script doesn't use meta, but main.nf reads these fields from the outputs
record Meta {
    phenotype: String
    population: String
}

process FLAMES {
    cpus 1
    label 'mem_8'

    input:
        tuple(
            meta: Meta,
            credsets_dir: Path,
            genomic_locus: Path,
            index_file: Path,
            pops_preds: Path,
            genes_out: Path,
            gsa_out: Path,
            vep_annotation: Path
        )

    output:
        annotated: Tuple<Meta, Path> = tuple(meta, file("flames-annotate/"))
        scores: Tuple<Meta, Path> = tuple(meta, file("flames-scores/"))

    // FLAMES adds the number of variants without annotations to the index file,
    // so give it a copy. Otherwise it would change the input through its link.
    script:
    """
    set -o pipefail
    mkdir -p flames-annotate flames-scores
    cp ${index_file} flames-annotate/annotated.${index_file.name}

    FLAMES.py annotate \
        -o  flames-annotate \
        -a  ${params.flames_annotation_data} \
        -p  ${pops_preds} \
        -m  ${genes_out} \
        -mt ${gsa_out} \
        --ch ${params.flameschain} \
        --GenomicRiskLoci ${genomic_locus} \
        -id flames-annotate/annotated.${index_file.name} \
        --variant_annotations ${vep_annotation} \
        --build      GRCh38 \
        --credset_95 False | tee flames-annotate/annotate.log

    FLAMES.py FLAMES \
        -id flames-annotate/annotated.${index_file.name} \
        -o  flames-scores
    """

    stub:
    """
    mkdir -p flames-annotate flames-scores
    touch flames-annotate/stub.txt flames-scores/stub.txt
    """
}
