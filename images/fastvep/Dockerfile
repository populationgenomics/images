FROM debian:trixie-slim

# set bash as the shell of choice
SHELL ["/bin/bash", "-c"]

ARG VERSION=v0.6.2
ARG BASE=https://github.com/Huang-lab/fastVEP/releases/download/${VERSION}

# pull the prebuilt Linux binary directly from GitHub, matching the build architecture (x86_64 or aarch64)
RUN TARGET="$(uname -m)-unknown-linux-gnu" && \
    apt-get update && \
    apt-get install -y --no-install-recommends \
        ca-certificates \
        curl \
    && \
    rm -r /var/lib/apt/lists/* && \
    rm -r /var/cache/apt/* && \
    curl -LO "$BASE/fastVEP-${VERSION}-${TARGET}.tar.gz" && \
    curl -LO "$BASE/fastVEP-${VERSION}-${TARGET}.tar.gz.sha256" && \
    sha256sum -c "fastVEP-${VERSION}-${TARGET}.tar.gz.sha256" && \
    tar -xzf "fastVEP-${VERSION}-${TARGET}.tar.gz" && \
    mv "fastVEP-${VERSION}-${TARGET}/fastvep" /usr/local/bin/fastvep && \
    chmod +x /usr/local/bin/fastvep && \
    fastvep --version
