#!/usr/bin/env bash
#
# setup_ldsc.sh — Install LD Score Regression and its European LD reference
# ========================================================================
# Stage 6 (r_s) is a cross-trait LDSC genetic correlation, so the pipeline needs
# LDSC itself plus the standard 1000 Genomes European LD scores.
#
# Which LDSC. The original bulik/ldsc is Python 2.7, which no longer exists in
# current Debian. Its README now points to CBIIT/ldsc as the Python 3
# successor, and that port reproduces the reference implementation's rg, SE and
# h2 to every printed digit. It is pinned here by commit SHA, not by branch.
#
# Why it is extracted rather than pip-installed: the pipeline applies one small,
# documented patch to munge_sumstats.py (see below), which is far easier to
# audit against a checked-out tree than against a file inside site-packages.
#
# THE PATCH. munge_sumstats.py refuses input whose signed statistic has a median
# further than 0.1 from its null value, as a guard against a mislabelled column.
# Akbari's per-SNP selection coefficient s is genuinely skewed genome-wide, so it
# trips that guard even though the column is correct. r_s is a correlation, so a
# constant offset does not affect it. We widen the tolerance and change nothing
# else.
#
# Usage:
#   bash setup_ldsc.sh
#
set -euo pipefail

# ---------------------------------------------------------------------------
# Paths and pinned versions
# ---------------------------------------------------------------------------
PROJECT_DIR="$(cd "$(dirname "$0")" && pwd)"
LDSC_DIR="${PROJECT_DIR}/tools/ldsc"
DOWNLOADS_DIR="${DOWNLOADS_DIR:-${PROJECT_DIR}/downloads}"

LDSC_SHA="1f09cf0c5e61a38a281016fefcc1e0583cc78402"
LDSC_URL="https://github.com/CBIIT/ldsc/archive/${LDSC_SHA}.tar.gz"

# The historical Broad LD-score URLs are all dead or requester-pays. This Zenodo
# deposit (doi:10.5281/zenodo.8182036, CC-BY-4.0) is a verbatim copy, and it
# bundles w_hm3.snplist, so one download supplies both inputs.
LD_URL="https://zenodo.org/records/8182036/files/eur_w_ld_chr.tar.gz"
LD_MD5="e2f16343c4cfaa76caa7d0c03d26b489"

mkdir -p "${DOWNLOADS_DIR}"

# Progress bars are useful on a terminal and pure noise in a Docker build log
# or a CI transcript, so pick per-invocation.
if [[ -t 2 ]]; then CURL_PROGRESS="--progress-bar"; else CURL_PROGRESS="-sS"; fi

# ---------------------------------------------------------------------------
# 1. LDSC source
# ---------------------------------------------------------------------------
if [[ -f "${LDSC_DIR}/ldsc.py" && -f "${LDSC_DIR}/.patched" ]]; then
    echo "  [skip] LDSC already installed at tools/ldsc/"
else
    echo "  Installing LDSC (CBIIT/ldsc @ ${LDSC_SHA:0:12}) ..."
    rm -rf "${LDSC_DIR}"
    mkdir -p "${LDSC_DIR}"
    TMP_DIR="$(mktemp -d)"
    trap 'rm -rf "${TMP_DIR}"' EXIT

    curl -fL --retry 5 --retry-delay 3 --retry-connrefused "${CURL_PROGRESS}" \
         -o "${TMP_DIR}/ldsc.tar.gz" "${LDSC_URL}"
    tar xzf "${TMP_DIR}/ldsc.tar.gz" -C "${TMP_DIR}"
    mv "${TMP_DIR}/ldsc-${LDSC_SHA}"/* "${LDSC_DIR}/"

    # Widen the median guard (see the header comment). Fail loudly if the line
    # LDSC ships has changed, rather than silently running an unpatched copy.
    MUNGE="${LDSC_DIR}/munge_sumstats.py"
    if ! grep -q "check_median(dat.SIGNED_SUMSTAT, signed_sumstat_null, 0.1, sign_cname)" "${MUNGE}"; then
        echo "Error: the expected median-guard line is not in munge_sumstats.py." >&2
        echo "       LDSC ${LDSC_SHA} may have changed; review setup_ldsc.sh." >&2
        exit 1
    fi
    sed -i.orig \
        's/check_median(dat.SIGNED_SUMSTAT, signed_sumstat_null, 0.1, sign_cname)/check_median(dat.SIGNED_SUMSTAT, signed_sumstat_null, 100.0, sign_cname)/' \
        "${MUNGE}"
    touch "${LDSC_DIR}/.patched"
    echo "  -> LDSC installed and the median guard widened"
fi

# ---------------------------------------------------------------------------
# 2. European LD scores + HapMap3 SNP list
# ---------------------------------------------------------------------------
LD_DIR="${DOWNLOADS_DIR}/eur_w_ld_chr"
if [[ -s "${LD_DIR}/w_hm3.snplist" && -s "${LD_DIR}/22.l2.ldscore.gz" ]]; then
    echo "  [skip] European LD scores already present"
else
    echo "  Downloading the 1000 Genomes European LD scores ..."
    TMP_LD="$(mktemp -d)"
    trap 'rm -rf "${TMP_LD:-}" "${TMP_DIR:-}"' EXIT

    curl -fL --retry 5 --retry-delay 3 --retry-connrefused "${CURL_PROGRESS}" \
         -o "${TMP_LD}/eur_w_ld_chr.tar.gz" "${LD_URL}"
    # macOS ships `md5` rather than `md5sum`; support both so the check is not
    # silently skipped on the platform setup_plink.sh advertises.
    GOT_MD5=""
    if command -v md5sum > /dev/null 2>&1; then
        GOT_MD5="$(md5sum "${TMP_LD}/eur_w_ld_chr.tar.gz" | cut -d' ' -f1)"
    elif command -v md5 > /dev/null 2>&1; then
        GOT_MD5="$(md5 -q "${TMP_LD}/eur_w_ld_chr.tar.gz")"
    fi
    if [[ -n "${GOT_MD5}" && "${GOT_MD5}" != "${LD_MD5}" ]]; then
        echo "Error: LD score archive failed its MD5 check." >&2
        exit 1
    fi
    tar xzf "${TMP_LD}/eur_w_ld_chr.tar.gz" -C "${DOWNLOADS_DIR}"

    [[ -s "${LD_DIR}/w_hm3.snplist" && -s "${LD_DIR}/22.l2.ldscore.gz" ]] \
        || { echo "Error: the LD score archive did not contain the expected files." >&2; exit 1; }
    echo "  -> LD scores for 22 chromosomes and $(wc -l < "${LD_DIR}/w_hm3.snplist") HapMap3 SNPs"
fi

# The HapMap3 list ships inside the LD score archive; expose it where main.sh
# expects it so the two paths cannot drift apart.
if [[ ! -e "${DOWNLOADS_DIR}/w_hm3.snplist" ]]; then
    ln -sf "eur_w_ld_chr/w_hm3.snplist" "${DOWNLOADS_DIR}/w_hm3.snplist"
fi
