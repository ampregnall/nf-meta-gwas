#!/usr/bin/env bash
# Get one of our images, under the name the modules use. If its files in
# containers/ changed since BASE, build it, because the published image is still
# the old one. Otherwise, pull it. This never publishes anything.
# Usage: BASE=<commit> get_image.sh <image>
set -euo pipefail

name=$1
image="ghcr.io/ampregnall/nf-meta-gwas/$name:latest"
cd "$(dirname "$0")/../.."

# An unknown base (such as a new branch) counts as changed
if git diff --quiet "$BASE...HEAD" -- "containers/$name"; then
    echo "Pulling $image"
    docker pull --quiet "$image"
else
    echo "Building $image"
    docker build --platform linux/amd64 --tag "$image" "containers/$name"
fi
