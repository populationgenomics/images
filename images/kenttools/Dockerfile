FROM debian:trixie-slim

# no real versioning, so using the current date
ENV VERSION=2026_12_01

ENV DEBIAN_FRONTEND=noninteractive

RUN apt-get update &&  \
    apt-get install -y --no-install-recommends \
          procps \
          rsync && \
      for tool in bedGraphToBigWig bigWigInfo; do \
          rsync -a hgdownload.soe.ucsc.edu::genome/admin/exe/linux.x86_64/$tool /usr/local/bin/; \
      done && \
      apt-get purge -y rsync && apt-get autoremove -y && \
      rm -rf /var/lib/apt/lists/* /var/cache/apt/*
