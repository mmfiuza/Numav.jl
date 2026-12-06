# Copyright (c) 2026 Matheus Machado Fiuza <matheusmachadofiuza@gmail.com>

# Dev container image for Numav. See "Docker development container" in
# contributing.md.

# Debian 13 (trixie) slim, pinned by the digest of its multi-architecture
# index for reproducibility (works on x86_64 and aarch64 hosts). To update,
# take the new digest from
# `docker buildx imagetools inspect debian:trixie-slim`.
# Keep this FROM on a single line: the Dev Containers extension reads the
# image name from the Dockerfile itself and does not understand a `\`
# continuation here.
FROM debian:trixie-slim@sha256:8aa5a7bf5a1955bddbe7d74fcdd0b91ab30e74362a8b73af672b0481b35b44a0

# make pipes (e.g. `curl | bash`) fail if any command in them fails
SHELL ["/bin/bash", "-o", "pipefail", "-c"]

# install apt dependencies
RUN apt-get update && apt-get install -y \
        libc6-dev \
        git \
        openssh-client \
        gcc \
        g++ \
        gdb \
        clang \
        make \
        cmake \
        curl \
        ca-certificates \
        wget \
        squashfs-tools \
        gosu \
        tree \
        sudo \
        jq \
        less \
        procps \
        libblas-dev \
        liblapack-dev \
        libmumps-seq-dev \
        patchelf \
        xorg-dev \
        mesa-utils \
        xvfb \
        libgl1 \
        libglut-dev \
        libxrandr-dev \
        libxinerama-dev \
        libxcursor-dev \
        libxi-dev \
        libxext-dev \
        locales && \
    rm -rf /var/lib/apt/lists/*

# generate the en_US.UTF-8 locale. Editors (VS Code, ...) forward the host's
# locale into the container, and without it bash warns "setlocale: cannot
# change locale (en_US.UTF-8)".
RUN sed -i 's/^# *\(en_US.UTF-8 UTF-8\)/\1/' /etc/locale.gen && \
    locale-gen
ENV LANG=en_US.UTF-8

# install Eigen (headers only)
ARG EIGEN_VERSION="5.0.1"
ARG EIGEN_URL="https://gitlab.com/libeigen/eigen/-/archive/${EIGEN_VERSION}"
ARG EIGEN_SHA256=\
"e9c326dc8c05cd1e044c71f30f1b2e34a6161a3b6ecf445d56b53ff1669e3dec"
RUN cd /tmp && \
    curl -fsSL --retry 5 -o eigen.tar.gz \
        "${EIGEN_URL}/eigen-${EIGEN_VERSION}.tar.gz" && \
    echo "${EIGEN_SHA256}  eigen.tar.gz" | sha256sum -c - && \
    tar -xzf eigen.tar.gz && \
    cmake -S eigen-${EIGEN_VERSION} -B eigen-build \
        -D CMAKE_INSTALL_PREFIX=/opt \
        -D EIGEN_BUILD_BLAS=OFF \
        -D EIGEN_BUILD_LAPACK=OFF && \
    cmake --install eigen-build && \
    rm -rf eigen.tar.gz eigen-${EIGEN_VERSION} eigen-build

# install Intel oneMKL (x86_64 only; on other architectures use the EIGEN,
# MUMPS or INTERNAL solver backends). Download, install and delete in a single
# step so the ~750 MB installer does not stay in the image.
ARG MKL_URL="https://registrationcenter-download.intel.com/akdlm/IRC_NAS/\
47c7d946-fca1-441a-b0df-b094e3f045ea/intel-onemkl-2025.2.0.629_offline.sh"
ARG MKL_SHA256=\
"7bfdde1379a9cd3c2784af4352931a0527a5c483c9da71e851a3f06e055af7c7"
RUN if [ "$(uname -m)" = "x86_64" ]; then \
        cd /tmp && \
        curl -fsSL --retry 5 -o mkl.sh "${MKL_URL}" && \
        echo "${MKL_SHA256}  mkl.sh" | sha256sum -c - && \
        sh ./mkl.sh -a --silent --eula accept && \
        rm -rf mkl.sh /var/intel /tmp/intel* ; \
    else \
        echo "Skipping oneMKL: not available on $(uname -m)"; \
    fi
ENV MKL_INTERFACE_LAYER="ILP64"
ENV MKL_THREADING_LAYER="GNU"

# install Julia
ARG JULIAUP_VERSION="1.20.1"
ARG JULIAUP_SHA256_X86_64=\
"bbfcb05358f713d99b9ff15657d68737e352facdb36e6c3af7c25f53731be9b7"
ARG JULIAUP_SHA256_AARCH64=\
"67528dc3efef8955d1dfcc8577904c89d152b81bc8aed25841acea4b22324409"
ARG BINARY_BUILDER_JULIA_VERSION="1.12.4"
ARG BINARY_BUILDER_VERSION="0.6.6"
ENV JULIA_DEPOT_PATH=/usr/local/share/julia
ENV JULIAUP_DEPOT_PATH=/usr/local/share
RUN case "$(uname -m)" in \
        x86_64)  arch="x86_64";  sha="${JULIAUP_SHA256_X86_64}" ;; \
        aarch64) arch="aarch64"; sha="${JULIAUP_SHA256_AARCH64}" ;; \
        *)       echo "Unsupported arch: $(uname -m)" && exit 1 ;; \
    esac && \
    url="https://github.com/JuliaLang/juliaup/releases/download" && \
    url="${url}/v${JULIAUP_VERSION}/juliaup-${JULIAUP_VERSION}" && \
    url="${url}-${arch}-unknown-linux-musl-portable.tar.gz" && \
    curl -fsSL --retry 5 --retry-delay 5 --retry-all-errors \
        -o /tmp/juliaup.tar.gz \
        "${url}" && \
    echo "${sha}  /tmp/juliaup.tar.gz" | sha256sum -c - && \
    tar -xzf /tmp/juliaup.tar.gz -C /usr/local/bin && \
    rm /tmp/juliaup.tar.gz
RUN juliaup add release && \
    juliaup default release && \
    for v in 1.10 1.11 1.12 1.13 ${BINARY_BUILDER_JULIA_VERSION}; do \
        juliaup add "$v"; \
    done && \
    chmod -R 777 ${JULIAUP_DEPOT_PATH}/juliaup

# install Julia packages
RUN julia +release -e 'using Pkg; Pkg.add([ \
        PackageSpec(name="Plots"), \
        PackageSpec(name="Symbolics"), \
        PackageSpec(name="Revise"), \
        PackageSpec(name="HDF5"), \
        PackageSpec(name="Documenter"), \
        PackageSpec(name="LiveServer"), \
        PackageSpec(name="Luxor") \
    ])' && \
    julia +${BINARY_BUILDER_JULIA_VERSION} -e "using Pkg; Pkg.add([ \
        PackageSpec(name=\"BinaryBuilder\", \
            version=\"${BINARY_BUILDER_VERSION}\"),\
        PackageSpec(name=\"BinaryBuilderBase\")\
    ])" && \
    chmod -R 777 ${JULIA_DEPOT_PATH}

# agree to the Xcode license terms (needed to run BinaryBuilder)
ENV BINARYBUILDER_AUTOMATIC_APPLE=true

# create devuser
ARG DEFAULT_UID=1000
ARG DEFAULT_GID=1000
RUN groupadd -g ${DEFAULT_GID} devgroup && \
    useradd -m -u ${DEFAULT_UID} -g devgroup -G sudo -s /bin/bash devuser && \
    echo "devuser ALL=(ALL) NOPASSWD:ALL" > /etc/sudoers.d/devuser && \
    chmod 440 /etc/sudoers.d/devuser

# install Claude Code for devuser. Its settings and login live in
# /home/devuser/.claude, a named volume (see docker-compose.yml), so they
# survive container rebuilds. The directory is created here so the volume
# gets devuser's ownership.
USER devuser
RUN mkdir -p /home/devuser/.claude && \
    curl -fsSL https://claude.ai/install.sh | bash
USER root
ENV PATH="/home/devuser/.local/bin:${PATH}"

# set the entrypoint
COPY entrypoint.sh /usr/local/bin/entrypoint.sh
RUN chmod +x /usr/local/bin/entrypoint.sh
ENTRYPOINT ["/usr/local/bin/entrypoint.sh"]
CMD ["bash"]
