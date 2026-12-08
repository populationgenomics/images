FROM debian:bookworm-slim

# install procps for NextFlow compatibility
RUN apt-get update && apt-get install -y procps && rm -rf /var/lib/apt/lists/*

ARG VERSION=v0.2.4

ADD "https://github.com/brentp/echtvar/releases/download/${VERSION}/echtvar-${VERSION}-x86_64-unknown-linux-musl" /bin/echtvar

RUN chmod +x /bin/echtvar

# designed for the gnomAD v4 joint-dataset
COPY config.json /config.json

# designed for a subset of the gnomAD v4 joint values
COPY simple_config.json /simple_config.json

ENV ECHTVAR_CONFIG=/config.json
ENV ECHTVAR_SIMPLE_CONFIG=/simple_config.json
