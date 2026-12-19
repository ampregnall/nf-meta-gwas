#!/usr/bin/env bash
# Check the LSF requests for -profile voltron, using a fake bsub.
#
# Jobs must reserve memory with rusage, and never have a hard limit (-M): LSF
# kills jobs that go over it, even briefly. The first attempt of every task
# fails, to check that retries ask for more memory.
# After changing a request on purpose, update expected_requests.txt.
# Usage: check_lsf.sh [profiles]
set -euo pipefail

here=$(cd "$(dirname "$0")" && pwd)
repo=$(cd "$here/../.." && pwd)
work=$(mktemp -d)
trap 'rm -rf "$work"' EXIT
fail() { echo "ERROR: $*" >&2; exit 1; }

# Every label needs settings for voltron and for the other profiles
labels=$(grep -hoE "label 'mem_[0-9]+'" "$repo"/modules/*.nf | cut -d"'" -f2 | sort -u)
for label in $labels; do
    for config in resources voltron; do
        grep -q "withLabel: '$label'" "$repo/conf/$config.config" || fail "conf/$config.config has no settings for $label"
    done
done
! grep -nE '^ *(memory|clusterOptions) ' "$repo"/modules/*.nf || fail "set memory with a label, not in a module"

cat > "$work/params.json" <<JSON
{
    "input": "$repo/tests/stub/samplesheet.csv",
    "raw_dir": "$repo/tests/stub/raw",
    "eqtl_catalog_path": "$repo/tests/stub/eqtl",
    "validate_params": false
}
JSON

export LSF_STATE="$work/state" FAIL_FIRST="${FAIL_FIRST:-1}"
mkdir "$LSF_STATE"
cd "$work"
PATH="$here/bin:$PATH" nextflow run "$repo/main.nf" -stub -profile "${1:-voltron}" \
    -c "$here/fake.config" -params-file params.json -ansi-log false > out.log 2>&1 || { cat out.log; exit 1; }

sort -u "$LSF_STATE/requests.log" | sed 's/[[:space:]]*$//' > requests.txt
if grep -E -- '-M ' requests.txt; then
    fail "these jobs have a hard memory limit (-M)"
fi
if [ "$FAIL_FIRST" = 1 ]; then
    diff -u "$here/expected_requests.txt" requests.txt || fail "the LSF requests changed"
else
    cat requests.txt
fi
echo "OK (${1:-voltron}): $(cut -f1 requests.txt | sort -u | wc -l | tr -d ' ') processes, no hard memory limits"
