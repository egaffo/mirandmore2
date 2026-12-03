# miR&moRe2 container, built from the local source tree.
# Build from the repository root (see docker/README.md):
#   docker/build_container_withTag.sh <tag>
# or
#   DOCKER_BUILDKIT=1 docker build -f docker/Dockerfile -t mirandmore2:<tag> .
FROM python:3.13-bookworm

LABEL maintainer="Enrico Gaffo <enrico.gaffo@gmail.com>" \
      org.opencontainers.image.title="miR&moRe2" \
      org.opencontainers.image.description="Characterize microRNAs and microRNA-offset RNAs from small RNA-seq data" \
      org.opencontainers.image.source="https://github.com/egaffo/mirandmore2"

ARG INSTALL_THREADS=4
ARG RUN_TESTS=1
ARG GIT_COMMIT=unknown
ARG GIT_DESCRIBE=unknown
LABEL org.opencontainers.image.revision="${GIT_COMMIT}" \
      org.opencontainers.image.version="${GIT_DESCRIBE}"

ENV APP_NAME=mirandmore2 \
    MNM2_COMMIT=${GIT_COMMIT} \
    MNM2_VERSION=${GIT_DESCRIBE} \
    DEBIAN_FRONTEND=noninteractive

# System dependencies. The python:3.13-bookworm image already provides gcc,
# make, git and wget. Java is required by FastQC; Perl by miRDeep2.
RUN apt-get update && apt-get install -y --no-install-recommends \
        r-base-core r-base-dev \
        default-jre-headless \
        unzip perl \
        libncurses-dev libbz2-dev liblzma-dev zlib1g-dev \
        libcurl4-openssl-dev libssl-dev \
    && rm -rf /var/lib/apt/lists/*

COPY . /${APP_NAME}
WORKDIR /${APP_NAME}

# Only the RNAfold binary is used: skip ViennaRNA's Perl/Python bindings,
# which may not compile against Python 3.13. (No-op if install.py already
# passes these flags.)
RUN sed -i 's|"cd `dirname ${SOURCE}` \&\& ./configure"|"cd `dirname ${SOURCE}` \&\& ./configure --without-perl --without-python --without-python2 --without-python3 --without-swig"|' \
        src/sconstructs/install.py \
    && ./install_mnm2 -j${INSTALL_THREADS} \
    && rm -f tools/*.gz tools/*.zip tools/*.bz2

ENV PATH="/${APP_NAME}:/${APP_NAME}/bin:${PATH}"

# The image is produced only if the regression suite passes inside it.
RUN if [ "${RUN_TESTS}" = "1" ] && [ -x tests/run_tests.sh ]; then \
        tests/run_tests.sh ; \
    else echo "Skipping regression tests"; fi

WORKDIR /data
CMD ["mirandmore"]
