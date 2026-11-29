#!/usr/bin/env bash
# Check conf/containers.config. A process whose name doesn't match a selector,
# for example because of a typo, would use the default container instead.
set -euo pipefail

cd "$(dirname "$0")/../.."
config=conf/containers.config
fail() { echo "ERROR: $*" >&2; exit 1; }

processes=$(grep -hoE '^process [A-Z_]+' modules/*.nf | cut -d' ' -f2)
selected=$(grep -oE "withName: '[^']+'" "$config" | cut -d"'" -f2 | tr '|' '\n')

for name in $selected; do
    grep -qx "$name" <<< "$processes" || fail "$config lists $name, but there is no process with that name"
done
[ -z "$(sort <<< "$selected" | uniq -d)" ] || fail "$config lists a process more than once"

# Keep every container in one place
! grep -nE '^ *container ' modules/*.nf || fail "set containers in $config, not in modules"

# Our images must be pinned. Others need a version.
while read -r image; do
    case "$image" in
        ghcr.io/ampregnall/*) [[ "$image" =~ @sha256:[0-9a-f]{64}$ ]] || fail "$image isn't pinned to a digest" ;;
        *:latest) fail "$image isn't pinned" ;;
        *:*) ;;
        *) fail "$image has no version" ;;
    esac
done < <(grep -oE "container = '[^']+'" "$config" | cut -d"'" -f2)

echo "OK: every listed process exists, and every container has a fixed version"
