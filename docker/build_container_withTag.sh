#!/bin/bash
# Build the miR&moRe2 Docker image from this repository checkout.
# See docker/README.md.
set -euo pipefail

usage() {
    cat <<USAGE
Build the miR&moRe2 Docker image (mirandmore2:TAG) from this repository
checkout, run the regression tests inside it, and export it to a .tar archive.

Usage: $(basename "$0") [options] TAG

  TAG              image tag, e.g. v0.2.4

Options:
  -j N             threads used to compile the bundled tools (default 4)
  -o DIR           where to save the image archive (default docker/build)
  --no-save        do not export the image to a .tar archive
  --no-tests       do not run the regression tests during the build
  --allow-dirty    build even with uncommitted changes
  -y               do not ask for confirmation
  -h, --help       show this help

Examples:
  $(basename "$0") v0.2.4                  build, test, save docker/build/mirandmore2_v0.2.4.tar
  $(basename "$0") -y -j 8 -o /tmp v0.2.4  no prompt, 8 threads, save to /tmp
  $(basename "$0") --no-save --allow-dirty test  quick local test image

Run the image (from the project directory with vars.py and meta.csv):
  docker run --rm -u \$(id -u):\$(id -g) -v "\$PWD":/data mirandmore2:TAG mirandmore

Full guide: docker/README.md
USAGE
}

need_value() { [ $# -ge 2 ] && [ -n "$2" ] && [[ "$2" != -* ]] || { echo "Option $1 needs a value" >&2; echo >&2; usage >&2; exit 1; }; }

APP='mirandmore2'
SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
REPO="$(cd "$SCRIPT_DIR/.." && pwd)"
THREADS=4; OUT_DIR="$SCRIPT_DIR/build"; SAVE=1; RUN_TESTS=1; ALLOW_DIRTY=0; YES=0; TAG=''

while [ $# -gt 0 ]; do
    case "$1" in
        -j) need_value "$@"; THREADS="$2"; shift 2 ;;
        -o) need_value "$@"; OUT_DIR="$2"; shift 2 ;;
        --no-save) SAVE=0; shift ;;
        --no-tests) RUN_TESTS=0; shift ;;
        --allow-dirty) ALLOW_DIRTY=1; shift ;;
        -y) YES=1; shift ;;
        -h|--help) usage; exit 0 ;;
        -*) echo "Unknown option: $1" >&2; echo >&2; usage >&2; exit 1 ;;
        *) [ -z "$TAG" ] || { echo "Only one TAG allowed"; exit 1; }; TAG="$1"; shift ;;
    esac
done
[ -n "$TAG" ] || { usage; exit 0; }

cd "$REPO"
COMMIT=$(git rev-parse --short HEAD)
DESCRIBE=$(git describe --tags --always --dirty)
BRANCH=$(git rev-parse --abbrev-ref HEAD)

if [ -n "$(git status --porcelain --untracked-files=no)" ] && [ "$ALLOW_DIRTY" -eq 0 ]; then
    echo "Uncommitted changes in $REPO: the image would not match any commit."
    echo "Commit them, or rerun with --allow-dirty."
    exit 1
fi

echo "Image:  $APP:$TAG"
echo "Source: $REPO (branch $BRANCH, $DESCRIBE)"
echo "Tests:  $([ $RUN_TESTS -eq 1 ] && echo yes || echo no)"
if [ "$YES" -eq 0 ]; then
    read -r -p "Continue? [No (default); Yes] " input
    [[ "$input" == "Yes" ]] || { echo "Aborting"; exit 0; }
fi

echo "Start building $(date)"
# BuildKit is required for docker/Dockerfile.dockerignore to be honoured.
DOCKER_BUILDKIT=1 docker build \
    --build-arg INSTALL_THREADS="$THREADS" \
    --build-arg RUN_TESTS="$RUN_TESTS" \
    --build-arg GIT_COMMIT="$COMMIT" \
    --build-arg GIT_DESCRIBE="$DESCRIBE" \
    -f docker/Dockerfile -t "$APP:$TAG" .

if [ "$SAVE" -eq 1 ]; then
    mkdir -p "$OUT_DIR"
    docker save -o "$OUT_DIR/${APP}_${TAG}.tar" "$APP:$TAG"
    echo "Saved $OUT_DIR/${APP}_${TAG}.tar"
fi
echo "End building $(date)"
