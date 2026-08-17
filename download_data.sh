#!/usr/bin/env bash
#
# download_data.sh — Fetch every public input the pipeline needs
# ==============================================================
# Three public archives, no accounts, no tokens, no restricted data:
#
#   Harvard Dataverse  doi:10.7910/DVN/7RVV9N   ancient genotypes, the
#                                               high-quality variant list, the
#                                               per-SNP selection statistics and
#                                               the qpAdm ancestry estimates
#   OSF                osf.io/hgnsm             the ReGPC Big Five GWAS
#                                               (European-ancestry meta-analyses)
#   Springer Nature    static-content...        Supplementary Table 1, which
#                                               carries each ancient individual's
#                                               date
#
# Every download is resumable (curl -C -), skipped if already complete, and
# verified against the MD5 the archive publishes where one is available.
#
# Usage:
#   bash download_data.sh
#
set -euo pipefail

DOWNLOADS_DIR="${DOWNLOADS_DIR:?DOWNLOADS_DIR must be set}"
mkdir -p "${DOWNLOADS_DIR}"

# Progress bars are useful on a terminal and pure noise in a Docker build log
# or a CI transcript, so pick per-invocation.
if [[ -t 2 ]]; then CURL_PROGRESS="--progress-bar"; else CURL_PROGRESS="-sS"; fi

DATAVERSE_API="https://dataverse.harvard.edu/api/access/datafile"
BROWSER_UA="Mozilla/5.0 (X11; Linux x86_64) AppleWebKit/537.36 (KHTML, like Gecko) Chrome/126.0 Safari/537.36"

# ---------------------------------------------------------------------------
# fetch <url> <dest> <expected_md5|-> <expected_bytes|-> <label>
# ---------------------------------------------------------------------------
# Skips a file that is already the right size, resumes a partial download, and
# fails loudly rather than leaving a truncated or HTML-error file on disk.
fetch() {
    local url="$1" dest="$2" md5="$3" bytes="$4" label="$5"
    local name; name="$(basename "${dest}")"

    if [[ -f "${dest}" && "${bytes}" != "-" ]]; then
        local have; have="$(stat -Lc %s "${dest}" 2>/dev/null || stat -Lf %z "${dest}")"
        if [[ "${have}" == "${bytes}" ]]; then
            # Right size is not the same as right content -- a file placed by hand
            # (see waf_hint) or truncated in place can match on size alone. Verify
            # the checksum once, then record it so later runs skip cheaply.
            if [[ "${md5}" != "-" && ! -f "${dest}.verified" ]]; then
                verify_md5 "${dest}" "${md5}" "${name}" || exit 1
                : > "${dest}.verified"
            fi
            echo "  [skip] ${name} — already complete ($(numfmt --to=iec "${bytes}" 2>/dev/null || echo "${bytes} B"))"
            return 0
        fi
        echo "  Resuming ${name} (${have} of ${bytes} bytes) ..."
    else
        echo "  Downloading ${label}: ${name} ..."
    fi

    mkdir -p "$(dirname "${dest}")"
    local rc=0
    curl -fL -C - --retry 5 --retry-delay 3 --retry-connrefused \
         "${CURL_PROGRESS}" -A "${BROWSER_UA}" -o "${dest}" "${url}" || rc=$?
    if [[ "${rc}" -ne 0 ]]; then
        echo "" >&2
        echo "Error: download failed (curl exit ${rc}) — ${url}" >&2
        case "${rc}" in
            23) echo "       curl could not write the output file. Check free disk" >&2
                echo "       space and that the destination is writable." >&2 ;;
            27|28) echo "       Out of memory, or the transfer timed out." >&2 ;;
            6)  echo "       DNS lookup failed. Check network connectivity." >&2 ;;
            *)  waf_hint "${url}" ;;
        esac
        exit 1
    fi

    # A WAF challenge returns a small HTML body with HTTP 202, which curl -f
    # does not treat as an error. Catch it before it corrupts the run.
    if head -c 512 "${dest}" | grep -qiE 'AwsWafIntegration|<html'; then
        echo "Error: ${name} came back as an HTML challenge page, not data." >&2
        rm -f "${dest}"
        waf_hint "${url}"
        exit 1
    fi

    if [[ "${bytes}" != "-" ]]; then
        local got; got="$(stat -Lc %s "${dest}" 2>/dev/null || stat -Lf %z "${dest}")"
        if [[ "${got}" != "${bytes}" ]]; then
            echo "Error: ${name} is ${got} bytes, expected ${bytes}." >&2
            # A WAF challenge can also come back as an empty 202 body, which the
            # HTML sniff above cannot detect — only the size gives it away.
            [[ "${got}" -lt 1024 ]] && waf_hint "${url}"
            rm -f "${dest}"
            exit 1
        fi
    fi

    if [[ "${md5}" != "-" ]]; then
        verify_md5 "${dest}" "${md5}" "${name}" || exit 1
        : > "${dest}.verified"
    fi
    echo "  -> ${name}"
}

# verify_md5 <file> <expected> <label> — returns non-zero and removes the file on
# mismatch, so a bad copy can never be accepted by a later size-only skip.
verify_md5() {
    local file="$1" want="$2" label="$3" got=""
    command -v md5sum > /dev/null 2>&1 || command -v md5 > /dev/null 2>&1 || return 0
    echo "  Verifying ${label} ..."
    if command -v md5sum > /dev/null 2>&1; then
        got="$(md5sum "${file}" | cut -d' ' -f1)"
    else
        got="$(md5 -q "${file}")"      # macOS
    fi
    if [[ "${got}" != "${want}" ]]; then
        echo "Error: ${label} MD5 mismatch (got ${got}, expected ${want})." >&2
        echo "       Removing it; re-run to download a clean copy." >&2
        rm -f "${file}" "${file}.verified"
        return 1
    fi
    return 0
}

waf_hint() {
    cat >&2 <<'HINT'

       Harvard Dataverse sits behind an AWS WAF bot challenge that blocks
       requests from many datacenter/cloud IP ranges (CI runners, VPS hosts).
       Residential and university networks are normally unaffected.

       If you are hitting the challenge, download the six Dataverse files
       manually from
         https://dataverse.harvard.edu/dataset.xhtml?persistentId=doi:10.7910/DVN/7RVV9N
       into downloads/ (keeping the filenames), then re-run — every completed
       file is detected and skipped.
HINT
}

# ---------------------------------------------------------------------------
# 1. Harvard Dataverse — Akbari & Reich ancient DNA release
# ---------------------------------------------------------------------------
echo "============================================"
echo "Harvard Dataverse — doi:10.7910/DVN/7RVV9N"
echo "============================================"

# The genotype trio is 28 GB; the .pgen alone is 26.3 GB.
fetch "${DATAVERSE_API}/13415552" \
      "${DOWNLOADS_DIR}/AncientDNA_plus_EUR1KG_AllVariants_NoQC_GRCh37_autosomes.pgen" \
      "c9e587230d9bdc8ace0ca1b043294a7c" "26300030448" "ancient genotypes"
fetch "${DATAVERSE_API}/13415518" \
      "${DOWNLOADS_DIR}/AncientDNA_plus_EUR1KG_AllVariants_NoQC_GRCh37_autosomes.pvar" \
      "766f95a7311f7dee4a47b86f01038ec8" "1700215110" "variant table"
fetch "${DATAVERSE_API}/13415494" \
      "${DOWNLOADS_DIR}/AncientDNA_plus_EUR1KG_AllVariants_NoQC_GRCh37_autosomes.psam" \
      "787717246189699bec4b12a34884992a" "221391" "sample table"
fetch "${DATAVERSE_API}/13415504" \
      "${DOWNLOADS_DIR}/HighQualityVariants.tsv" \
      "2ec2598e2a6ead74ee11050672cda972" "315624578" "high-quality variant list"
fetch "${DATAVERSE_API}/12126280" \
      "${DOWNLOADS_DIR}/Selection_Summary_Statistics_01OCT2025.tsv.gz" \
      "a527fd0b36c741ffe5cc480f1626f666" "674584607" "per-SNP selection statistics"
fetch "${DATAVERSE_API}/13596744" \
      "${DOWNLOADS_DIR}/Ancestry_Composition_3way_qpAdm_Patterson2022.tsv" \
      "e4ef1b6c46aa344cb1804c706aa4127d" "931200" "qpAdm ancestry estimates"
echo ""

# ---------------------------------------------------------------------------
# 2. OSF — ReGPC Big Five GWAS summary statistics (European ancestry)
# ---------------------------------------------------------------------------
echo "============================================"
echo "OSF — osf.io/hgnsm (ReGPC Big Five GWAS)"
echo "============================================"

fetch "https://osf.io/download/5efvw/" \
      "${DOWNLOADS_DIR}/gwas/ReGPC_con_eur.txt.gz" - "500349359" "conscientiousness"
fetch "https://osf.io/download/pfsg2/" \
      "${DOWNLOADS_DIR}/gwas/ReGPC_agr_eur.txt.gz" - "494426857" "agreeableness"
fetch "https://osf.io/download/4z253/" \
      "${DOWNLOADS_DIR}/gwas/ReGPC_neu_eur.txt.gz" - "521668096" "neuroticism"
fetch "https://osf.io/download/jypm5/" \
      "${DOWNLOADS_DIR}/gwas/ReGPC_ext_eur.txt.gz" - "520288792" "extraversion"
fetch "https://osf.io/download/yfzn4/" \
      "${DOWNLOADS_DIR}/gwas/ReGPC_ope_eur.txt.gz" - "493777591" "openness"
echo ""

# ---------------------------------------------------------------------------
# 3. Springer Nature — Supplementary Table 1 (ancient sample dates)
# ---------------------------------------------------------------------------
echo "============================================"
echo "Springer Nature — Supplementary Table 1"
echo "============================================"

fetch "https://static-content.springer.com/esm/art%3A10.1038%2Fs41586-026-10358-1/MediaObjects/41586_2026_10358_MOESM3_ESM.xlsx" \
      "${DOWNLOADS_DIR}/41586_2026_10358_MOESM3_ESM.xlsx" \
      "c0ba5c2a2a6952a61a1ceef2115a2187" "5365772" "sample dates"
echo ""

echo "All inputs present in ${DOWNLOADS_DIR}/"
