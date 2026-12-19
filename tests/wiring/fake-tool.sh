#!/usr/bin/env bash
# Stands in for tools that need large reference files. The files in bin/ are
# links to this script, so it runs under each tool's name. It records the
# command, checks the staged inputs that aren't in the command, and makes empty
# versions of the files the real tool makes, including ones that aren't outputs.
#
# This tests the script block's arguments, staging, and output patterns. It says
# nothing about results.
set -euo pipefail

tool=$(basename "$0")
command=$tool
for a in "$@"; do
    # Brackets show which words are one argument
    case "$a" in *" "*) a="[$a]" ;; esac
    command="$command $a"
done
echo "$command" >> wiring-commands.txt

# The value after an option
arg() {
    local name=$1
    shift
    while [ $# -gt 0 ]; do
        if [ "$1" = "$name" ]; then
            echo "$2"
            return
        fi
        shift
    done
    echo "fake $tool: missing $name" >&2
    return 1
}

case "$tool" in
    munge_sumstats.py)
        out=$(arg --output "$@")
        touch "$out.filter_stats.txt"
        gzip -c < /dev/null > "$out.sumstats.munged.txt.gz"
        ;;
    ldsc.py)
        out=$(arg --output "$@")
        touch "$out".chr{1..22}.parquet "$out.ldsc_h2.txt"
        gzip -c < /dev/null > "$out.sumstats.processed.txt.gz"
        ;;
    heritability.py)
        out=$(arg --output "$@")
        touch "$out.ldsc_h2.txt"
        ;;
    enrichment.py)
        out=$(arg --output "$@")
        touch "$out"
        ;;
    magma)
        out=$(arg --out "$@")
        touch "$out.log"
        case " $* " in
            *" --gene-results "*) touch "$out.gsa.out" ;;
            *) touch "$out.genes.raw" "$out.genes.out" ;;
        esac
        ;;
    pops.py)
        # PoPS finds these files from the prefix
        magma=$(arg --magma_prefix "$@")
        ls "$magma.genes.raw" "$magma.genes.out"
        out=$(arg --out_prefix "$@")
        touch "$out.preds" "$out.coefs" "$out.marginals"
        ;;
    FLAMES.py)
        # FLAMES finds the credible sets from the index file
        tail -n +2 "$(arg -id "$@")" | cut -f 1 | while read -r credset; do
            ls "$credset"
        done
        out=$(arg -o "$@")
        if [ "$1" = annotate ]; then
            touch "$out/FLAMES_annotated_2:20000500.txt" "$out/FLAMES_annotated_10:20000500.txt"
        else
            touch "$out/FLAMES_scores.pred" "$out/FLAMES_scores.raw"
        fi
        ;;
    vep)
        out=$(arg --output_file "$@")
        touch "$out" "${out}_summary.html" "${out}_warnings.txt"
        ;;
    hyprcoloc_eqtl.R)
        out=$(arg --output "$@")
        touch "$out.hyprcoloc.tsv" "$out.hyprcoloc.failures.tsv"
        ;;
    locus_plot.py)
        # One plot per locus
        touch gwaslab_config.json
        tail -n +2 "$(arg --locus_summary "$@")" | while IFS=$'\t' read -r _ chrom start end _; do
            touch "$chrom-$start-$end-GENE.locus.png" "$chrom-$start-$end-GENE.locus.pdf"
        done
        ;;
    render_reports.py)
        ls "$(arg --templates_dir "$@")/qc_report.qmd" "$(arg --templates_dir "$@")/results_report.qmd"
        ls "$(arg --files_dir "$@")" > staged-report-files.txt
        out=$(arg --output_prefix "$@")
        touch params.yml "$out.qc.html" "$out.results.html"
        ;;
    *)
        echo "fake-tool.sh doesn't know how to stand in for $tool" >&2
        exit 1
        ;;
esac
