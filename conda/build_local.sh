#!/bin/bash
## Build the mirandmore2 conda package from this checkout (not from the
## release archive) and run the recipe tests, in a Docker container.
## The packages go to conda/build/ (or the given folder).
##
## usage: conda/build_local.sh [OUTPUT_DIR]
set -euo pipefail

REPO=$(cd "$(dirname "$(readlink -f "$0")")/.." && pwd)
OUT=$(mkdir -p "${1:-$REPO/conda/build}" && cd "${1:-$REPO/conda/build}" && pwd)
MICROMAMBA_VERSION=2.10.0

## the files a release archive would have: tracked and new files
## (uncommitted changes included), without the ignored files and the local
## build products that are not ignored (as in docker/Dockerfile.dockerignore)
SRC=$(mktemp -d "${TMPDIR:-/tmp}/mnm2_recipe_src.XXXXXX")
trap 'rm -rf "$SRC"' EXIT
(cd "$REPO" && git ls-files -z --cached --others --exclude-standard |
    grep -zvE '^(bin|tools|lib/python[^/]*|docker/build|conda/build|tests/(out|tmp)[^/]*)/|(^|/)__pycache__/|\.pyc$|(^|/)\.sconsign' |
    while IFS= read -r -d '' f; do [ -e "$f" ] && printf '%s\0' "$f"; done |
    tar --null -T - -cf -) | tar -xf - -C "$SRC"

docker run --rm -v "$SRC":/srctree:ro -v "$OUT":/out \
    -e HOST_IDS="$(id -u):$(id -g)" -e MICROMAMBA_VERSION="$MICROMAMBA_VERSION" \
    debian:bookworm-slim bash -euo pipefail -c '
apt-get update -qq && apt-get install -y -qq --no-install-recommends ca-certificates curl bzip2 > /dev/null
curl -fsSL "https://conda.anaconda.org/conda-forge/linux-64/micromamba-${MICROMAMBA_VERSION}-0.tar.bz2" |
    tar -xj -C /usr/local bin/micromamba
export MAMBA_ROOT_PREFIX=/opt/conda CONDA_CHANNEL_PRIORITY=strict
micromamba create -y -q -n build -c conda-forge conda-build
## the recipe, with the checkout as source instead of the release archive
mkdir /recipe
sed -e "/^  url: /d" -e "s|^  sha256: .*|  path: /srctree|" /srctree/conda/recipe/meta.yaml > /recipe/meta.yaml
cp /srctree/conda/recipe/build.sh /recipe/
status=0
micromamba run -n build conda-build /recipe -c conda-forge -c bioconda --override-channels \
    --output-folder /out || status=$?
chown -R "$HOST_IDS" /out
exit $status
'
echo "Package built and tested: $(ls "$OUT"/noarch/mirandmore2-*.conda "$OUT"/noarch/mirandmore2-*.tar.bz2 2> /dev/null)"
