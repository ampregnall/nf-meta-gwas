#!/usr/bin/env bash
# Run the workflow with stubs and check the result.
# Usage: tests/stub/check.sh [extra nextflow options]
set -euo pipefail

repo=$(cd "$(dirname "$0")/../.." && pwd)
work=$(mktemp -d)
trap 'rm -rf "$work"' EXIT
cd "$work"

nextflow run "$repo/main.nf" -stub -profile test -ansi-log false -with-trace trace.txt "$@"

# Each phenotype must get its reports, including the one without hits (issue #28)
phenotypes=$(tail -n +2 "$repo/tests/stub/samplesheet.csv" | cut -d, -f1 | sort -u | wc -l | tr -d ' ')
reports=$(awk -F'\t' 'NR == 1 { for (i = 1; i <= NF; i++) { if ($i == "name") n = i; if ($i == "status") s = i } next }
                      $n ~ /^RENDER_REPORT/ && $s == "COMPLETED" { c++ } END { print c + 0 }' trace.txt)
if [ "$reports" -ne "$phenotypes" ]; then
    echo "ERROR: expected $phenotypes RENDER_REPORT tasks, found $reports" >&2
    exit 1
fi

# Stub runs must not publish placeholder files
for dir in results data stub-publish; do
    if [ -e "$dir" ]; then
        echo "ERROR: the stub run published files to $dir/" >&2
        exit 1
    fi
done

echo "OK: $reports of $phenotypes phenotypes have reports, and nothing was published"
