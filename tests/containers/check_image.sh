#!/usr/bin/env bash
# Check that an image has ps, which Nextflow needs to collect task metrics, and
# that its main tools start without root access or a home directory.
# Usage: check_image.sh <image>
set -euo pipefail

name=$1
image="ghcr.io/ampregnall/nf-meta-gwas/$name:latest"

case "$name" in
    gwaslab)       check='python -c "import gwaslab, plotnine, pyarrow"' ;;
    meta-analysis) check='Rscript -e "for (p in c(\"arrow\", \"vroom\", \"dplyr\", \"tidyr\", \"purrr\", \"glue\", \"box\", \"logger\", \"argparse\", \"hyprcoloc\")) loadNamespace(p)"' ;;
    magma)         check='command -v magma && python3 -c "import pandas"' ;;
    pops)          check='pops.py --help' ;;
    flames)        check='FLAMES.py annotate --help | grep -- --variant_annotations && python3 -c "import xgboost, fastparquet, pyliftover"' ;;
    reports)       check='quarto --version && python -c "import pandas, papermill, yaml"' ;;
    mungesumstats) check='Rscript -e "for (p in c(\"argparse\", \"data.table\", \"MungeSumstats\", \"rtracklayer\", \"BSgenome.Hsapiens.NCBI.GRCh38\", \"SNPlocs.Hsapiens.dbSNP155.GRCh38\")) loadNamespace(p)"' ;;
    *)             echo "Unknown image: $name" >&2; exit 1 ;;
esac

docker run --rm --network none --user 12345:12345 --env HOME=/nonexistent \
    --workdir /tmp --entrypoint bash "$image" -euo pipefail -c "command -v ps; $check" > /dev/null
echo "OK: $name"
