# stripy-nf: the one image every nf-stripy (github.com/populationgenomics/nf-stripy) task runs in.
# - STRipy (stripy-pipeline at STRIPY_HASH) with ExpansionHunter, REViewer, samtools and bwa, as images/stripy
# - jq, for RUN_STRIPY's config patch
# - libcurl4 (libcurl.so.4), liblzma5, libbz2: ExpansionHunter's shared libraries. Without them it fails to start, and
#   STRipy only notices when the locus output is missing (FileNotFoundError .../tmpXXXX.json)
# - the bin/ scripts' packages: metamist and cpg-utils (sample sheet, dataset state, registration), jinja2 (index),
#   loguru (reports), pysam and tabix (joint call)
# Python 3.10: stripy-pipeline pins pysam 0.19.1, which has no wheels for newer Pythons.
FROM python:3.10-slim-bookworm

ENV VERSION=0.1.1

ARG STRIPY_HASH=91a4ad837ac263b71367186eacddfa307d4992de
ARG EXPANSIONHUNTER_VERSION=v5.0.0
ARG REVIEWER_VERSION=v0.2.7

ENV DEBIAN_FRONTEND=noninteractive

RUN apt-get update -y && \
    apt-get install -y --no-install-recommends \
        bwa \
        ca-certificates \
        git \
        jq \
        libbz2-1.0 \
        libcurl4 \
        liblzma5 \
        procps \
        samtools \
        tabix \
        wget && \
    rm -r /var/lib/apt/lists/* && \
    rm -r /var/cache/apt/*

WORKDIR /usr/local/bin

RUN wget -q https://github.com/Illumina/ExpansionHunter/releases/download/${EXPANSIONHUNTER_VERSION}/ExpansionHunter-${EXPANSIONHUNTER_VERSION}-linux_x86_64.tar.gz && \
    tar xzf ExpansionHunter-${EXPANSIONHUNTER_VERSION}-linux_x86_64.tar.gz && \
    rm ExpansionHunter-${EXPANSIONHUNTER_VERSION}-linux_x86_64.tar.gz && \
    ln -s /usr/local/bin/ExpansionHunter-${EXPANSIONHUNTER_VERSION}-linux_x86_64/bin/ExpansionHunter /usr/local/bin/ExpansionHunter && \
    wget -q https://github.com/Illumina/REViewer/releases/download/${REVIEWER_VERSION}/REViewer-${REVIEWER_VERSION}-linux_x86_64.gz && \
    gunzip REViewer-${REVIEWER_VERSION}-linux_x86_64.gz && \
    mv REViewer-${REVIEWER_VERSION}-linux_x86_64 /usr/local/bin/REViewer && \
    chmod 755 /usr/local/bin/REViewer && \
    if ldd /usr/local/bin/ExpansionHunter | grep 'not found'; then exit 1; fi

# RUN_STRIPY calls /usr/local/bin/stripy-pipeline/stri.py, and patches the config.json beside it
RUN git clone https://gitlab.com/andreassh/stripy-pipeline.git && \
    git -C stripy-pipeline checkout ${STRIPY_HASH} && \
    rm -rf stripy-pipeline/.git && \
    pip install --no-cache-dir -r stripy-pipeline/requirements.txt

RUN pip install --no-cache-dir \
        'cpg-utils>=5.8' \
        jinja2 \
        loguru \
        metamist

WORKDIR /
