# miR&moRe2 container, built from the local source tree.
# Dependencies come from conda (conda-forge + bioconda): nothing is compiled.
# Build from the repository root (see docker/README.md):
#   docker/build_container_withTag.sh <tag>
# or
#   DOCKER_BUILDKIT=1 docker build -f docker/Dockerfile -t mirandmore2:<tag> .
ARG BASE_IMAGE=debian:bookworm-slim
FROM ${BASE_IMAGE}

LABEL maintainer="Enrico Gaffo <enrico.gaffo@unipd.it>" \
      org.opencontainers.image.title="miR&moRe2" \
      org.opencontainers.image.description="Characterize microRNAs and microRNA-offset RNAs from small RNA-seq data" \
      org.opencontainers.image.source="https://github.com/egaffo/mirandmore2" \
      org.opencontainers.image.licenses="GPL-3.0-or-later"

ARG MICROMAMBA_VERSION=2.10.0
# lock: exact versions from docker/conda-linux-64.lock (reproducible)
# yml:  solve environment.yml again (latest compatible versions)
ARG CONDA_SPEC=lock
ARG RUN_TESTS=1
ARG GIT_COMMIT=unknown
ARG GIT_DESCRIBE=unknown

ENV MAMBA_ROOT_PREFIX=/opt/conda \
    DEBIAN_FRONTEND=noninteractive \
    LANG=C.UTF-8 \
    LC_ALL=C.UTF-8

# System packages: certificates and tools to fetch micromamba. Everything
# else, Perl included, comes from conda.
RUN apt-get update && apt-get install -y --no-install-recommends \
        ca-certificates curl bzip2 procps \
    && rm -rf /var/lib/apt/lists/*

RUN curl -fsSL "https://conda.anaconda.org/conda-forge/linux-64/micromamba-${MICROMAMBA_VERSION}-0.tar.bz2" \
        | tar -xj -C /usr/local bin/micromamba \
    && micromamba --version

# Conda environment. Copied before the source code, so that changing the
# code does not rebuild this layer.
COPY environment.yml docker/conda-linux-64.lock /tmp/conda/
RUN set -e; \
    if [ "${CONDA_SPEC}" = "lock" ]; then \
        micromamba create -y -n mnm2 -f /tmp/conda/conda-linux-64.lock; \
    elif [ "${CONDA_SPEC}" = "yml" ]; then \
        micromamba create -y --strict-channel-priority -f /tmp/conda/environment.yml; \
    else echo "CONDA_SPEC must be 'lock' or 'yml'" >&2; exit 1; fi; \
    micromamba clean -a -y; \
    rm -rf /tmp/conda
ENV PATH="/opt/conda/envs/mnm2/bin:${PATH}"

ENV APP_NAME=mirandmore2
COPY . /${APP_NAME}
WORKDIR /${APP_NAME}

# Record the tool versions, and the git describe of the commit (GIT_DESCRIBE,
# read by lib/parameters.py: the image has no .git). The launcher puts
# src/utils on the PATH: no links to make (miRDeep2 comes from the bioconda
# mirdeep2 package).
RUN set -e; \
    echo "${GIT_DESCRIBE}" > /${APP_NAME}/GIT_DESCRIBE; \
    { echo "miR&moRe2 ${GIT_DESCRIBE} (commit ${GIT_COMMIT})"; \
      echo; micromamba list -n mnm2 \
        | grep -E '^\s*(python|numpy|htseq|biopython|cutadapt|scons|bowtie|bedtools|samtools|viennarna|fastqc|mirdeep2|perl|openjdk|r-base|r-data.table|r-plyr|r-getopt|r-optparse)\s'; \
    } > /${APP_NAME}/TOOL_VERSIONS.txt; \
    cat /${APP_NAME}/TOOL_VERSIONS.txt

ENV PATH="/${APP_NAME}:${PATH}" \
    MNM2_COMMIT=${GIT_COMMIT} \
    MNM2_VERSION=${GIT_DESCRIBE}
LABEL org.opencontainers.image.revision="${GIT_COMMIT}" \
      org.opencontainers.image.version="${GIT_DESCRIBE}"

# The image is produced only if the regression suite passes inside it.
# On failure, the end of each failed test's run.log is printed, so that the
# cause is in the build log (the test projects are lost with the container).
RUN if [ "${RUN_TESTS}" != "1" ]; then echo "Skipping regression tests"; exit 0; fi; \
    if [ ! -x tests/run_tests.sh ]; then \
        echo "ERROR: tests/run_tests.sh not found (build with --no-tests to skip)" >&2; exit 1; fi; \
    if tests/run_tests.sh; then exit 0; fi; \
    for log in /tmp/mnm2_tests.*/*/run.log; do \
        [ -f "$log" ] || continue; \
        echo; echo "===== last 30 lines of $log ====="; tail -n 30 "$log"; \
    done; \
    exit 1

WORKDIR /data
CMD ["mirandmore"]
