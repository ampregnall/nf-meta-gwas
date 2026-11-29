#!/usr/bin/env bash
# In a typed module, files.join(' ') doesn't escape special characters in file
# names. That can break the command, or leave out a file without an error.
set -euo pipefail

cd "$(dirname "$0")/../.."

# pairs in annotate_loci.nf is text, not files: it's already escaped
if grep -nE '[A-Za-z_]+\.join\(' modules/*.nf | grep -v 'pairs\.join('; then
    echo "ERROR: use files.collect { f -> \"\${f}\" }.join(' ') for lists of files" >&2
    exit 1
fi
echo "OK: every list of files is escaped"
