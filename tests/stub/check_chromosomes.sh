#!/usr/bin/env bash
# Check that each META_ANALYZE task gets its own chromosome, from every cohort
# in its group and no others. A wrong file wouldn't cause an error: the cohort
# would just be missing from the results.
set -euo pipefail

repo=$(cd "$(dirname "$0")/../.." && pwd)
work=$(mktemp -d)
trap 'rm -rf "$work"' EXIT
cd "$work"

nextflow run "$repo/main.nf" -stub -profile test -params-file "$repo/tests/stub/core.json" \
    -ansi-log false > out.log 2>&1 || { cat out.log; exit 1; }

# One line for each staged file: <result file> <cohort file>
find work -name '*.command.run' -exec grep -l 'META_ANALYZE' {} + | while read -r run; do
    dir=$(dirname "$run")
    result=$(cd "$dir" && ls ./*-*.chr*.txt)
    (cd "$dir" && ls ./*.parquet) | while read -r f; do echo "${result#./} ${f#./}"; done
done | LC_ALL=C sort > actual.txt

for chrom in $(seq 1 22); do
    for pair in "NOHITS-all NOHITS-C1-eur" "NOHITS-eur NOHITS-C1-eur" \
                "T1-all T1-C1-afr" "T1-all T1-C1-eur" "T1-all T1-C2-eur" \
                "T1-afr T1-C1-afr" "T1-eur T1-C1-eur" "T1-eur T1-C2-eur"; do
        read -r group cohort <<< "$pair"
        echo "$group.chr$chrom.txt $cohort.chr$chrom.parquet"
    done
done | LC_ALL=C sort > expected.txt

diff -u expected.txt actual.txt || { echo "ERROR: META_ANALYZE tasks got the wrong files" >&2; exit 1; }
echo "OK: each META_ANALYZE task gets its own chromosome from every cohort in its group"
