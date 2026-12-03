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

	# Install samtools
RUN wget https://github.com/samtools/samtools/releases/download/${VERSION}/samtools-${VERSION}.tar.bz2 && \
    tar -xf samtools-${VERSION}.tar.bz2 && \
    cd samtools-${VERSION} && \
    ./configure --enable-libcurl --enable-s3 --enable-gcs --with-libdeflate && \
    make && \
    make DESTDIR=/samtools_install install && \
    make -C htslib-$VERSION DESTDIR=/samtools_install install

FROM base
COPY --from=compiler /samtools_install/usr/local/bin/* /usr/local/bin/

# configure probes for each optional library and builds without one it does not find, so a missing package
# gives a slower or less capable samtools with no error. Fail the build unless every optional feature is
# compiled in. Running samtools here also shows this stage has the libraries it links.
RUN features="$(samtools --version | grep 'Features:')" && \
    echo "$features" && \
    for feature in curses libcurl S3 GCS libdeflate lzma bzip2; do \
        echo "$features" | grep -q "${feature}=yes" || { echo "samtools was built without ${feature}" >&2; exit 1; }; \
    done
