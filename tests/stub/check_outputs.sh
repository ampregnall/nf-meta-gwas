#!/usr/bin/env bash
# Publish stub results to a temporary directory and compare every path with
# expected_outputs_full.txt and expected_outputs_core.txt.
set -euo pipefail

repo=$(cd "$(dirname "$0")/../.." && pwd)
work=$(mktemp -d)
trap 'rm -rf "$work"' EXIT
cd "$work"

# The test profile turns publishing off; turn it on for this check only.
echo "workflow.output.enabled = true" > publish.config

check() {
    local mode=$1; shift
    mkdir "$work/$mode" && cd "$work/$mode"
    nextflow run "$repo/main.nf" -stub -profile test -c "$work/publish.config" \
        -ansi-log false -output-dir "$work/$mode/published" "$@" > out.log 2>&1 || { cat out.log; exit 1; }

    if [ -n "$(find published -type l)" ]; then
        echo "ERROR: results were published as symlinks, not copies" >&2
        exit 1
    fi
    if [ -e results ] || [ -e data ]; then
        echo "ERROR: files were published outside -output-dir" >&2
        exit 1
    fi
    (cd published && find . -type f | sed 's|^\./||' | LC_ALL=C sort) > actual.txt
    if ! diff -u "$repo/tests/stub/expected_outputs_$mode.txt" actual.txt; then
        echo "ERROR: published files don't match expected_outputs_$mode.txt" >&2
        exit 1
    fi
    echo "OK: $mode, $(wc -l < actual.txt | tr -d ' ') files match"
}

check full
check core -params-file "$repo/tests/stub/core.json"
