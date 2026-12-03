FROM debian:trixie-slim AS base

ENV VERSION=1.25
ENV DEBIAN_FRONTEND=noninteractive
RUN apt-get update && apt-get install -y \
        libbz2-1.0 \
        libcurl4 \
        libdeflate0 \
        liblzma5 \
        libncursesw6 \
        libssl3 \
        procps \
        zlib1g && \
    rm -r /var/lib/apt/lists/* && \
    rm -r /var/cache/apt/*

# second stage - add compile-relevant tools, obtain release, install from release
FROM base AS compiler
RUN apt-get update && apt-get install -y \
        bzip2 \
        gcc \
        libbz2-dev \
        libcurl4-openssl-dev \
        libdeflate-dev \
        liblzma-dev \
        libncurses5-dev \
        libssl-dev \
        make \
        wget \
        zlib1g-dev

# Each optional library is asked for by name, so configure fails if one is missing. Left to its
# defaults it builds without libcurl, GCS, S3 or libdeflate when it does not find them.
RUN wget https://github.com/samtools/samtools/releases/download/${VERSION}/samtools-${VERSION}.tar.bz2 && \
    tar -xf samtools-${VERSION}.tar.bz2 && \
    cd samtools-${VERSION} && \
    ./configure --with-curses --enable-libcurl --enable-s3 --enable-gcs --with-libdeflate \
        --enable-bz2 --enable-lzma && \
    make && \
    make DESTDIR=/samtools_install install && \
    make -C htslib-$VERSION DESTDIR=/samtools_install install

FROM base
COPY --from=compiler /samtools_install/usr/local/bin/* /usr/local/bin/
