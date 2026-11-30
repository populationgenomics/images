FROM debian:trixie-slim

# no real versioning, so using the current date
ENV VERSION=2026_11_30

ENV DEBIAN_FRONTEND=noninteractive

# Install dependencies
RUN apt-get update && apt-get install -y \
      build-essential \
      rsync \
    && \
    rm -r /var/lib/apt/lists/* && \
    rm -r /var/cache/apt/*

# Compile and install kentUtils
WORKDIR /kent
RUN rsync -aP hgdownload.soe.ucsc.edu::genome/admin/exe/linux.x86_64/ ./
