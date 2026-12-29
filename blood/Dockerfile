# Keep the interpreter and task utilities identical on both paths.
FROM python:3.12-bookworm@sha256:1881c05f01b230414fa4b1fc23f0ac4890a34d1ebdfddbf8e06324dc0bf02ff3 AS base

FROM ubuntu:24.04@sha256:541f4bc68ba6724c7bbf055e3f8e9fd1be134f690a5521a22e7904249ed82f09 AS builder
ARG TARGETARCH
RUN apt-get update && apt-get install -y --no-install-recommends clang ca-certificates curl libc6-dev \
    && rm -rf /var/lib/apt/lists/*
RUN set -eu; \
    case "$TARGETARCH" in \
        amd64) arch=x86_64; digest=48d8559540831112ae35d5699db990eec5176566eee8e3ac29505fd34e62c1e6 ;; \
        arm64) arch=arm64; digest=5dfb7513c951b806aa32caf6c2bfedefd07e509571634624f5f27062ad219870 ;; \
        *) echo "Unsupported architecture: $TARGETARCH" >&2; exit 1 ;; \
    esac; \
    curl -fsSL --retry 3 "https://github.com/anomalyco/blood/releases/download/v0.0.26/blood-0.0.26-linux-$arch.tar.gz" -o /tmp/compiler.tar.gz; \
    echo "$digest  /tmp/compiler.tar.gz" | sha256sum --check; \
    mkdir /opt/blood; tar -xzf /tmp/compiler.tar.gz -C /opt/blood
WORKDIR /src
COPY *.blood ./
ENV BLOOD_CC=clang BLOOD_DB=/tmp/blood-db
RUN set -eu; \
    mkdir -m 700 "$BLOOD_DB"; \
    compiler=$(find /opt/blood -type f -name blood -print -quit); \
    test -x "$compiler"; \
    export BLOOD_HOME="$(dirname "$compiler")"; \
    "$compiler" check; "$compiler" lint; "$compiler" test; \
    "$compiler" build --opt 3 -o /opt/resync

FROM base AS runtime
COPY --from=builder --chmod=0755 /opt/resync /usr/local/bin/resync
RUN ps --version >/dev/null && gzip --version >/dev/null && python3 --version
