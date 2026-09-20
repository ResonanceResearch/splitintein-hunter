FROM node:22.21.0-bookworm-slim AS frontend
WORKDIR /build
COPY frontend/package*.json ./
RUN npm ci
COPY frontend/ ./
RUN npm run build

FROM python:3.12.10-slim-bookworm AS compute-build
ARG MMSEQS_VERSION=18-8cc5c
RUN apt-get update && apt-get install -y --no-install-recommends build-essential cmake git ca-certificates curl zlib1g-dev libbz2-dev && rm -rf /var/lib/apt/lists/*
WORKDIR /build
RUN curl -fsSL "https://github.com/soedinglab/MMseqs2/archive/refs/tags/${MMSEQS_VERSION}.tar.gz" -o mmseqs.tar.gz && \
    tar -xzf mmseqs.tar.gz && case "$(uname -m)" in aarch64) SIMD_FLAG=-DHAVE_ARM8=1 ;; x86_64) SIMD_FLAG=-DHAVE_SSE4_1=1 ;; *) exit 1 ;; esac && cmake -S "MMseqs2-${MMSEQS_VERSION}" -B out -DCMAKE_BUILD_TYPE=Release -DCMAKE_INSTALL_PREFIX=/opt/mmseqs -DVERSION_OVERRIDE="${MMSEQS_VERSION}" -DNATIVE_ARCH=0 "$SIMD_FLAG" && \
    cmake --build out -j2 && cmake --install out

RUN curl -fsSL --retry 3 https://distfiles.macports.org/hmmer/hmmer-3.4.tar.gz -o hmmer.tar.gz && \
    echo "ca70d94fd0cf271bd7063423aabb116d42de533117343a9b27a65c17ff06fbf3  hmmer.tar.gz" | sha256sum -c - && \
    tar -xzf hmmer.tar.gz && cd hmmer-3.4 && ./configure --prefix=/opt/hmmer && make -j2 && make install

FROM python:3.12.10-slim-bookworm
# Build HMMER 3.4 from upstream: Debian bookworm's HMMER binary is x86-only.
RUN apt-get update && apt-get install -y --no-install-recommends mafft=7.505-1 libgomp1 ca-certificates tini && rm -rf /var/lib/apt/lists/*
COPY --from=compute-build /opt/mmseqs /opt/mmseqs
COPY --from=compute-build /opt/hmmer /opt/hmmer
ENV PATH="/opt/mmseqs/bin:/opt/hmmer/bin:$PATH" SIH_DATA_DIR=/data PYTHONUNBUFFERED=1
WORKDIR /app
COPY requirements.lock ./
RUN pip install --no-cache-dir -r requirements.lock
COPY pyproject.toml ./
COPY backend ./backend
COPY config ./config
COPY migrations ./migrations
COPY alembic.ini ./
COPY references ./references
COPY scripts ./scripts
RUN pip install --no-deps greenlet==3.5.6 . && pip check && useradd --uid 10001 --create-home sih && mkdir /data && chown sih:sih /data
COPY --from=frontend /build/dist ./frontend/dist
ENV SIH_FRONTEND_DIR=/app/frontend/dist SIH_CONFIG_DIR=/app/config SIH_APP_ROOT=/app
RUN apt-get update && apt-get install -y --no-install-recommends libatomic1 && rm -rf /var/lib/apt/lists/*
USER sih
EXPOSE 8000
ENTRYPOINT ["/usr/bin/tini", "--"]
CMD ["sih", "serve", "--host", "0.0.0.0"]
