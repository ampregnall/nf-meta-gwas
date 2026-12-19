#!/usr/bin/env bash
# Check that invalid parameters stop the run with a clear error, and that --help works.
set -uo pipefail

repo=$(cd "$(dirname "$0")/../.." && pwd)
work=$(mktemp -d)
trap 'rm -rf "$work"' EXIT
cd "$work"
failed=0

run() { nextflow run "$repo/main.nf" -stub -ansi-log false "$@" > out.log 2>&1; }

# check <expected exit code: 0 or 1> <expected text> <nextflow options>
check() {
    local want=$1 text=$2; shift 2
    run "$@"; local got=$?
    [ "$got" -ne 0 ] && got=1
    if [ "$got" -eq "$want" ] && grep -qF -- "$text" out.log; then
        echo "OK:     $*"
    else
        echo "FAILED: $* (exit $got, expected $want and: $text)"; cat out.log; failed=1
    fi
}

header='phenotype,trait_type,population,cohort,col_overrides'
printf '%s\nT1,binary,mid,C1,\n' "$header" > mid.csv
printf '%s\nT1,binry,eur,C1,\n' "$header" > bad_type.csv
echo '{"magma_gtex_covar": null}' > magma.json
echo '{"magma_bfile": null}' > flames.json
echo '{"ldcts_weights": {}}' > enrichment.json

check 0 '--magma_bfile'                  --help
check 0 '--population_vcf.eur'           --helpFull
check 0 'PLINK file prefix'              --help magma_bfile
check 1 'Missing required parameter(s)'  -profile standard
check 1 '--population_vcf'               -profile standard
check 1 'is not declared'                -profile test --macc 5
check 1 'cannot be assigned'             -profile test --mac abc
check 1 'does not exist'                 -profile test --gtf /missing.gtf.gz
check 1 'no --population_vcf value: mid' -profile test --input mid.csv
check 1 "Expected any of"                -profile test --input bad_type.csv
check 1 'magma_gtex_covar'               -profile test -params-file magma.json
check 1 'magma_bfile'                    -profile test -params-file flames.json
check 1 'also needs --ldcts_weights.eur' -profile test -params-file enrichment.json
check 0 'No tissue enrichment for afr'   -profile test

exit $failed
