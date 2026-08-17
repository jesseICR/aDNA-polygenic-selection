#!/usr/bin/env bash
#
# setup_plink.sh — Install PLINK 2.0
# ==================================
# Downloads a static PLINK 2.0 build into tools/bin/ and verifies it runs.
# Idempotent: exits immediately if the binary is already present and working.
#
# PLINK 2.0 is the only external genomics tool this pipeline needs. It does the
# clumping (Stage 2), the scoring (Stage 3), the LD pruning and relationship
# matrix (Stage 4), and the genotype export (Stage 5).
#
# Usage:
#   bash setup_plink.sh
#
set -euo pipefail

# ---------------------------------------------------------------------------
# Paths
# ---------------------------------------------------------------------------
PROJECT_DIR="$(cd "$(dirname "$0")" && pwd)"
TOOLS_BIN="${PROJECT_DIR}/tools/bin"
PLINK2_BIN="${TOOLS_BIN}/plink2"

# Pinned build — change the date suffix to move to a newer PLINK 2 release.
# This is the build the reference results in outputs/ were produced with.
PLINK2_VERSION="20260110"
PLINK2_BASE="https://s3.amazonaws.com/plink2-assets/alpha6"
# Every other download in this repo is checksummed; this one is too. Update both
# values together with PLINK2_VERSION. (Linux x86_64 only -- the other platforms
# fall back to a size check, since upstream publishes no checksums.)
PLINK2_LINUX_X86_64_MD5="e85de9d897200143ba023ed8ed520594"
PLINK2_LINUX_X86_64_BYTES="7453934"

mkdir -p "${TOOLS_BIN}"

# Progress bars are useful on a terminal and pure noise in a Docker build log
# or a CI transcript, so pick per-invocation.
if [[ -t 2 ]]; then CURL_PROGRESS="--progress-bar"; else CURL_PROGRESS="-sS"; fi

# ---------------------------------------------------------------------------
# Skip if already installed
# ---------------------------------------------------------------------------
if [[ -x "${PLINK2_BIN}" ]] && "${PLINK2_BIN}" --version > /dev/null 2>&1; then
    echo "  [skip] PLINK 2 already installed — $("${PLINK2_BIN}" --version | head -1)"
    exit 0
fi

# ---------------------------------------------------------------------------
# Platform detection
# ---------------------------------------------------------------------------
OS="$(uname -s)"
ARCH="$(uname -m)"

case "${OS}/${ARCH}" in
    Linux/x86_64)   PLINK2_ZIP="plink2_linux_x86_64_${PLINK2_VERSION}.zip" ;;
    Darwin/arm64)   PLINK2_ZIP="plink2_mac_arm64_${PLINK2_VERSION}.zip" ;;
    Darwin/x86_64)  PLINK2_ZIP="plink2_mac_${PLINK2_VERSION}.zip" ;;
    Linux/aarch64|Linux/arm64)
        # No upstream Linux ARM build is published for PLINK 2 alpha6.
        echo "Error: PLINK 2 publishes no Linux ARM64 binary." >&2
        echo "       Run on x86_64, or build PLINK 2 from source and place it" >&2
        echo "       at ${PLINK2_BIN}." >&2
        exit 1
        ;;
    *)
        echo "Error: unsupported platform ${OS}/${ARCH}." >&2
        echo "       Install PLINK 2.0 manually and place it at ${PLINK2_BIN}." >&2
        exit 1
        ;;
esac

# ---------------------------------------------------------------------------
# Download and install
# ---------------------------------------------------------------------------
echo "  Installing PLINK 2.0 (${PLINK2_VERSION}) for ${OS}/${ARCH} ..."
TMP_DIR="$(mktemp -d)"
trap 'rm -rf "${TMP_DIR}"' EXIT

curl -fL --retry 5 --retry-delay 3 --retry-connrefused "${CURL_PROGRESS}" \
     -o "${TMP_DIR}/plink2.zip" "${PLINK2_BASE}/${PLINK2_ZIP}"

if [[ "${OS}/${ARCH}" == "Linux/x86_64" ]]; then
    GOT_BYTES="$(stat -Lc %s "${TMP_DIR}/plink2.zip" 2>/dev/null \
                 || stat -Lf %z "${TMP_DIR}/plink2.zip")"
    if [[ "${GOT_BYTES}" != "${PLINK2_LINUX_X86_64_BYTES}" ]]; then
        echo "Error: plink2 archive is ${GOT_BYTES} bytes, expected ${PLINK2_LINUX_X86_64_BYTES}." >&2
        exit 1
    fi
    GOT_MD5=""
    if command -v md5sum > /dev/null 2>&1; then
        GOT_MD5="$(md5sum "${TMP_DIR}/plink2.zip" | cut -d" " -f1)"
    elif command -v md5 > /dev/null 2>&1; then
        GOT_MD5="$(md5 -q "${TMP_DIR}/plink2.zip")"
    fi
    if [[ -n "${GOT_MD5}" && "${GOT_MD5}" != "${PLINK2_LINUX_X86_64_MD5}" ]]; then
        echo "Error: plink2 archive failed its MD5 check." >&2
        exit 1
    fi
fi

unzip -q -o "${TMP_DIR}/plink2.zip" -d "${TMP_DIR}"
install -m 0755 "${TMP_DIR}/plink2" "${PLINK2_BIN}"
# PLINK 2 is GPL-3.0 and its archive ships a licence notice whose terms require
# it to be reproduced. Keep it next to the binary rather than discarding it.
for lic in "${TMP_DIR}"/*license*.txt "${TMP_DIR}"/*LICENSE*; do
    [[ -f "${lic}" ]] && install -m 0644 "${lic}" "${TOOLS_BIN}/$(basename "${lic}")"
done

if ! "${PLINK2_BIN}" --version > /dev/null 2>&1; then
    echo "Error: PLINK 2 installed but will not run." >&2
    exit 1
fi
echo "  -> $("${PLINK2_BIN}" --version | head -1)"
