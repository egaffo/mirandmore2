#!/bin/bash
# Build the miR&moRe2 Docker image from this repository checkout.
# See docker/README.md.
set -euo pipefail

usage() {
    cat <<USAGE
Build the miR&moRe2 Docker image (mirandmore2:TAG) from this repository
checkout, run the regression tests inside it, and export it to a .tar archive.
Dependencies are installed from conda, pinned by docker/conda-linux-64.lock.
The build output is logged to DIR/mirandmore2_TAG_build.log and the error
lines to DIR/mirandmore2_TAG_errors.log.

Usage: $(basename "$0") [options] TAG

  TAG              image tag, e.g. v0.3.0-rc1

Options:
  -o DIR           where to save the image archive and the logs (default docker/build)
  --no-save        do not export the image to a .tar archive
  --no-tests       do not run the regression tests during the build
  --unlocked       solve environment.yml (repository root) again instead of using the lock file
  --no-cache       rebuild every layer (docker build --no-cache)
  --allow-dirty    build even with uncommitted changes
  -y               do not ask for confirmation
  -h, --help       show this help

Examples:
  $(basename "$0") v0.3.0-rc1                  build, test, save docker/build/mirandmore2_v0.3.0-rc1.tar
  $(basename "$0") -y -o /tmp v0.3.0-rc1       no prompt, save image and logs to /tmp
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
OUT_DIR="$SCRIPT_DIR/build"; SAVE=1; RUN_TESTS=1; ALLOW_DIRTY=0; YES=0; TAG=''
CONDA_SPEC=lock; NO_CACHE=''

while [ $# -gt 0 ]; do
    case "$1" in
        -o) need_value "$@"; OUT_DIR="$2"; shift 2 ;;
        --no-save) SAVE=0; shift ;;
        --no-tests) RUN_TESTS=0; shift ;;
        --unlocked) CONDA_SPEC=yml; shift ;;
        --no-cache) NO_CACHE=--no-cache; shift ;;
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

mkdir -p "$OUT_DIR"
OUT_DIR="$(cd "$OUT_DIR" && pwd)"
LOG="$OUT_DIR/${APP}_${TAG}_build.log"
ERR="$OUT_DIR/${APP}_${TAG}_errors.log"

echo "Image:  $APP:$TAG"
echo "Source: $REPO (branch $BRANCH, $DESCRIBE)"
echo "Conda:  $([ $CONDA_SPEC = lock ] && echo 'lock file (exact versions)' || echo 'environment.yml (new solve)')"
echo "Tests:  $([ $RUN_TESTS -eq 1 ] && echo yes || echo no)"
echo "Logs:   $LOG"
if [ "$YES" -eq 0 ]; then
    read -r -p "Continue? [No (default); Yes] " input
    [[ "$input" == "Yes" ]] || { echo "Aborting"; exit 0; }
fi

# Lines that usually point to the cause of a failure.
ERR_PATTERN='(^|[^[:alnum:]_])(ERROR|Error|error:|FAILED|Failed|failed|fatal|Fatal|Traceback|No such file|command not found|Could not|cannot|non-zero exit|exit code: [1-9])'

extract_errors() {
    {
        echo "# Errors from $LOG"
        echo "# $(date)"
        echo
        if grep -nE "$ERR_PATTERN" "$LOG" >/dev/null; then
            echo "## Matching lines (with line numbers in the build log)"
            grep -nE -B2 -A2 "$ERR_PATTERN" "$LOG" | head -n 400
        else
            echo "## No line matched the error patterns"
        fi
        echo
        echo "## Last 40 lines of the build log"
        tail -n 40 "$LOG"
    } > "$ERR"
}

{
    echo "# Build of $APP:$TAG"
    echo "# Started:  $(date)"
    echo "# Source:   $REPO (branch $BRANCH, $DESCRIBE, commit $COMMIT)"
    echo "# Options:  CONDA_SPEC=$CONDA_SPEC RUN_TESTS=$RUN_TESTS NO_CACHE=${NO_CACHE:-no}"
    echo "# Docker:   $(docker version --format '{{.Server.Version}}' 2>/dev/null || echo unknown)"
    echo
} > "$LOG"

echo "Start building $(date)"
set +e
# BuildKit is required for docker/Dockerfile.dockerignore to be honoured;
# --progress=plain writes the full output of every step to the log.
DOCKER_BUILDKIT=1 docker build --progress=plain $NO_CACHE \
    --build-arg CONDA_SPEC="$CONDA_SPEC" \
    --build-arg RUN_TESTS="$RUN_TESTS" \
    --build-arg GIT_COMMIT="$COMMIT" \
    --build-arg GIT_DESCRIBE="$DESCRIBE" \
    -f docker/Dockerfile -t "$APP:$TAG" . 2>&1 | tee -a "$LOG"
STATUS=${PIPESTATUS[0]}
set -e

if [ "$STATUS" -ne 0 ]; then
    extract_errors
    echo
    echo "BUILD FAILED (exit code $STATUS) $(date)"
    echo "  Full log:    $LOG"
    echo "  Error lines: $ERR"
    exit "$STATUS"
fi
echo "# Build finished: $(date)" >> "$LOG"
extract_errors   # warnings that did not stop the build, if any

if [ "$SAVE" -eq 1 ]; then
    docker save -o "$OUT_DIR/${APP}_${TAG}.tar" "$APP:$TAG" 2>&1 | tee -a "$LOG"
    echo "Saved $OUT_DIR/${APP}_${TAG}.tar"
fi
echo "Tool versions: docker run --rm $APP:$TAG cat /mirandmore2/TOOL_VERSIONS.txt"
echo "End building $(date)"
