# =============================================================================
# Ancient DNA Tests of Polygenic Selection — Docker Image
# =============================================================================
# Builds a reproducible Linux x86_64 image with PLINK 2.0, LDSC (the CBIIT
# Python 3 port, patched) and the pinned Python environment pre-installed. The
# ~29 GB of public data is downloaded at runtime, never baked into the image.
#
# Build:
#   docker build -t adna-selection .
#
# Run (defaults: TRAITS=all, NFLIP=100):
#   docker run --rm --user $(id -u):$(id -g) \
#     -v $(pwd)/adna-data:/app/pipeline-output \
#     ghcr.io/human-genomics/adna-polygenic-selection:latest
#
# Run one trait with more sign-flip replicates:
#   docker run --rm --user $(id -u):$(id -g) \
#     -e TRAITS=conscientiousness -e NFLIP=1000 \
#     -v $(pwd)/adna-data:/app/pipeline-output \
#     ghcr.io/human-genomics/adna-polygenic-selection:latest
#
# =============================================================================

# Pinned by digest, not just by tag: PLINK, LDSC and every Python package here
# are pinned exactly, and a floating base image would be the one moving part.
# Refresh with: docker inspect python:3.11-slim-bookworm --format '{{index .RepoDigests 0}}'
FROM python:3.11-slim-bookworm@sha256:2e32f7d302adc1c37428355c1e646897c0c53f4fd60b6a551245fb90ee129f91

LABEL org.opencontainers.image.source="https://github.com/human-genomics/aDNA-polygenic-selection"
LABEL org.opencontainers.image.description="Ancient DNA tests of directional polygenic selection for any GWAS"
# The image BUNDLES PLINK 2 and LDSC, both GPL-3.0; their licence texts travel
# with them under tools/. The pipeline's own source carries no licence.
LABEL org.opencontainers.image.licenses="GPL-3.0-or-later"

# ---- System dependencies -----------------------------------------------------
# curl             — every download in setup_*.sh and download_data.sh
# unzip            — setup_plink.sh unpacks the PLINK 2 zip
# tar, gzip        — setup_ldsc.sh unpacks the LDSC and LD score tarballs
# ca-certificates  — HTTPS to Dataverse, OSF, Zenodo, GitHub and S3
# procps           — free/ps, so the 16 GB GRM eigendecomposition can be watched
#
# No compiler and no BLAS packages: every pin in requirements.txt publishes a
# cp311 manylinux wheel, so pip never falls back to building from source.
RUN apt-get update && apt-get install -y --no-install-recommends \
        curl \
        unzip \
        tar \
        gzip \
        ca-certificates \
        procps \
    && rm -rf /var/lib/apt/lists/*

WORKDIR /app

# ---- Python dependencies (cached layer) --------------------------------------
# The environment is built at exactly the path setup_python.sh uses, with the
# same `python3 -m venv`, so at runtime that script's import check succeeds and
# it installs nothing. main.sh needs no Docker-awareness as a result.
COPY requirements.txt .
RUN python3 -m venv /app/tools/venv \
    && /app/tools/venv/bin/pip install --no-cache-dir --upgrade pip \
    && /app/tools/venv/bin/pip install --no-cache-dir -r requirements.txt \
    && chmod -R a+rwX /app/tools/venv

# ---- Pipeline code -----------------------------------------------------------
COPY . .

# ---- Pre-install PLINK 2.0 and LDSC ------------------------------------------
# Both setup scripts detect Linux x86_64 and fetch their pinned builds. Neither
# touches the ~29 GB dataset — download_data.sh runs at runtime only.
#
# setup_ldsc.sh is run here, with DOWNLOADS_DIR set explicitly, because the LDSC
# checkout lands in tools/ldsc/ and is patched during install: the patch asserts
# the exact upstream line it rewrites, so drift in CBIIT/ldsc breaks this build
# rather than somebody's run. The 32 MB of European LD scores it also fetches
# land in downloads/. That copy serves a container started without a volume;
# when a volume is mounted, main.sh replaces downloads/ with a symlink into the
# mount, so the LD scores are re-fetched once into the mount and skipped by
# every run after that.
RUN bash setup_plink.sh \
    && DOWNLOADS_DIR=/app/downloads bash setup_ldsc.sh \
    && chmod -R a+rwX /app/tools/bin /app/tools/ldsc /app/downloads \
    && chmod a+rwX /app && chmod a+rw /app/*.py /app/*.sh

# ---- Verify tools work -------------------------------------------------------
RUN tools/bin/plink2 --version \
    && tools/venv/bin/python -c \
        "import numpy, pandas, scipy, matplotlib, openpyxl, PIL, bitarray" \
    && tools/venv/bin/python tools/ldsc/ldsc.py -h > /dev/null \
    && test -f tools/ldsc/.patched \
    && test -s downloads/eur_w_ld_chr/22.l2.ldscore.gz \
    && test -s downloads/w_hm3.snplist

# ---- Default configuration (override with -e at runtime) ---------------------
ENV TRAITS=all
ENV NFLIP=100

# ---- Run as the invoking host user -------------------------------------------
# Without --user the container runs as root and everything it writes to a bind
# mount — including the ~29 GB of downloads — lands on the host owned by uid 0.
# The permissions that make `--user $(id -u):$(id -g)` work are set inside the
# layers above rather than in a `chmod -R /app` of their own, which would
# duplicate the whole virtualenv into a second layer and add ~514 MB.
# MPLCONFIGDIR keeps matplotlib from writing a cache into a home directory an
# arbitrary uid does not have.
ENV MPLCONFIGDIR=/tmp/mpl

# ---- Runtime -----------------------------------------------------------------
# Mount a volume at /app/pipeline-output to persist results — the entrypoint
# detects the mount and symlinks downloads/, work/, results/ and logs/ there
# automatically. Without a mount all of that lives inside the container and is
# lost on --rm. Pass --user $(id -u):$(id -g) so the results are owned by you.
#
# The run downloads ~29 GB (the .pgen alone is 26.3 GB) and peaks near 40 GB of
# disk. The ancient GRM is a dense 15,836 x 15,836 float64 matrix, so give the
# container at least 16 GB of RAM to eigendecompose it; the resulting
# grm.eigen.npz is ~2 GB on disk, built once and reused by every trait.
ENTRYPOINT ["bash", "main.sh"]
