#!/usr/bin/env bash
# Get one of our images, and tag it :latest for the tests that use docker run.
# Normally, pull the version pinned in conf/containers.config. If its files in
# containers/ changed since BASE, build it instead, because the pinned version
# is still the old one. Then use the new image in conf/containers.config, so
# the module tests don't test the old one. That edit is only for CI.
# This never publishes anything.
# Usage: BASE=<commit> get_image.sh <image>
set -euo pipefail

name=$1
repo="ghcr.io/ampregnall/nf-meta-gwas/$name"
image="$repo:latest"
config=conf/containers.config
cd "$(dirname "$0")/../.."

# A new image has no pinned version until it's published. Use :latest until then.
pinned=$(grep -oE "$repo@sha256:[0-9a-f]{64}" "$config" | sort -u || true)
if [ "$(grep -c . <<< "$pinned" || true)" -gt 1 ]; then
    echo "Expected one pinned version of $name in $config" >&2
    exit 1
fi

# An unknown base (such as a new branch) counts as changed
if git diff --quiet "$BASE...HEAD" -- "containers/$name"; then
    echo "Pulling ${pinned:-$image}"
    docker pull --quiet "${pinned:-$image}"
    docker tag "${pinned:-$image}" "$image"
else
    echo "Building $image"
    docker build --platform linux/amd64 --tag "$image" "containers/$name"
    if [ "${CI:-}" != true ]; then
        echo "$config still uses the pinned version: it's only changed in CI"
    elif [ -n "$pinned" ]; then
        sed -i "s|$pinned|$image|" "$config"
    fi
fi
