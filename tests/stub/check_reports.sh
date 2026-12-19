#!/usr/bin/env bash
# Check that the reports profile writes the trace, report and timeline to
# pipeline_info/ in the output directory, that a later run keeps the earlier
# files, and that reports are off without the profile.
set -euo pipefail

repo=$(cd "$(dirname "$0")/../.." && pwd)
work=$(mktemp -d)
trap 'rm -rf "$work"' EXIT
cd "$work"

fail() { echo "ERROR: $*" >&2; exit 1; }

run() {
    nextflow run "$repo/main.nf" -stub -ansi-log false \
        -params-file "$repo/tests/stub/core.json" "$@" > out.log 2>&1 || { cat out.log; exit 1; }
}

# check_files <folder> <number of runs>: each run adds one file of each type,
# and nothing else is published
check_files() {
    local dir=$1 runs=$2 pattern count
    [ -d "$dir/pipeline_info" ] || fail "$dir/pipeline_info wasn't created"
    for pattern in 'trace-*.txt' 'report-*.html' 'timeline-*.html'; do
        count=$(find "$dir/pipeline_info" -type f -name "$pattern" -size +0c | wc -l | tr -d ' ')
        [ "$count" -eq "$runs" ] || fail "expected $runs $pattern in $dir/pipeline_info, found $count"
    done
    count=$(find "$dir" -type f | wc -l | tr -d ' ')
    [ "$count" -eq $((runs * 3)) ] || fail "unexpected files in $dir: $(find "$dir" -type f)"
}

# Reports are off by default, and in the test profile
run -profile test
[ ! -e results ] || fail "reports were written without the reports profile"

# The default output directory
run -profile test,reports
check_files results 1
(cd results/pipeline_info && shasum ./* > "$work/first_run.sha")

trace=$(find results/pipeline_info -name 'trace-*.txt')
for field in native_id process tag status exit attempt cpus memory realtime %cpu peak_rss peak_vmem read_bytes write_bytes; do
    head -n 1 "$trace" | tr '\t' '\n' | grep -qx -- "$field" || fail "the trace has no $field column"
done
[ "$(wc -l < "$trace")" -gt 1 ] || fail "the trace has no tasks"

python3 "$repo/scripts/summarize_resources.py" results/pipeline_info --tsv "$work/summary.tsv" > /dev/null
grep -q '^MUNGE_SUMSTATS' "$work/summary.tsv" || fail "summarize_resources.py didn't list MUNGE_SUMSTATS"

# A second run, with -resume, adds its own files and doesn't change the first run's
run -profile test,reports -resume
check_files results 2
(cd results/pipeline_info && shasum -c "$work/first_run.sha" > /dev/null) || fail "the second run changed the first run's files"

# -output-dir
cp -R results results.before
run -profile test,reports -output-dir "$work/custom"
check_files custom 1
diff -r results.before results > /dev/null || fail "files were written outside -output-dir"

echo "OK: reports are opt-in, go to pipeline_info/ in the output directory, and are kept by later runs"
