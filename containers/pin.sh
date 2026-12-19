#!/usr/bin/env bash
# Pin conf/containers.config to the images that are now published as :latest.
# Run this after a change to containers/ is merged and the build has finished.
# Then open a PR, so CI tests those exact versions.
set -euo pipefail

cd "$(dirname "$0")/.."
config=conf/containers.config
accept='application/vnd.oci.image.index.v1+json, application/vnd.docker.distribution.manifest.list.v2+json, application/vnd.oci.image.manifest.v1+json, application/vnd.docker.distribution.manifest.v2+json'

for name in gwaslab meta-analysis magma pops flames reports mungesumstats; do
    repo="ampregnall/nf-meta-gwas/$name"
    token=$(curl -fsS "https://ghcr.io/token?scope=repository:$repo:pull" | sed -E 's/.*"token":"([^"]+)".*/\1/')
    digest=$(curl -fsSI -H "Authorization: Bearer $token" -H "Accept: $accept" \
        "https://ghcr.io/v2/$repo/manifests/latest" | tr -d '\r' |
        awk 'tolower($1) == "docker-content-digest:" { print $2 }')
    [[ "$digest" =~ ^sha256:[0-9a-f]{64}$ ]] || { echo "No published version found for $name" >&2; exit 1; }
    grep -q "ghcr.io/$repo@sha256:" "$config" || { echo "$name isn't in $config" >&2; exit 1; }
    sed -E "s|ghcr.io/$repo@sha256:[0-9a-f]{64}|ghcr.io/$repo@$digest|" "$config" > "$config.tmp"
    mv "$config.tmp" "$config"
    echo "$name $digest"
done
