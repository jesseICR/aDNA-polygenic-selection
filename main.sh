#!/usr/bin/env bash
#
# main.sh — Ancient DNA Tests of Polygenic Selection
# ==================================================
# Replicates the Akbari et al. (2026) tests of directional polygenic selection
# for any GWAS, using only public data. The worked example is the five ReGPC
# Big Five personality traits.
#
# Usage:
#   bash main.sh
#
# The pipeline will prompt for:
#   - which traits to analyse (all five, or a subset)
#   - the number of sign-flip replicates used to calibrate the test (NFLIP)
#
# Steps:
#   1. Install PLINK 2.0 and set up the Python environment
#   2. Download ancient genotypes, GWAS and sample dates (~29 GB)
#   3. Split the panel, attach dates, and select the analysis variants
#   4. Build the ancient genetic relationship matrix (once, for all traits)
#   5. Per trait: adapt, harmonize, clump, score, and run the selection tests
#   6. Draw the composite figure
#
set -euo pipefail

# ---------------------------------------------------------------------------
# Paths
# ---------------------------------------------------------------------------
PROJECT_DIR="$(cd "$(dirname "$0")" && pwd)"
TOOLS_BIN="${PROJECT_DIR}/tools/bin"

export DOWNLOADS_DIR="${PROJECT_DIR}/downloads"
export WORK_DIR="${PROJECT_DIR}/work"
export OUTPUT_DIR="${PROJECT_DIR}/results"
export PLINK2="${TOOLS_BIN}/plink2"
export PYTHON="${PROJECT_DIR}/tools/venv/bin/python"

export PFILE="${DOWNLOADS_DIR}/AncientDNA_plus_EUR1KG_AllVariants_NoQC_GRCh37_autosomes"
export HQ_VARIANTS="${DOWNLOADS_DIR}/HighQualityVariants.tsv"
export SELECTION_STATS="${DOWNLOADS_DIR}/Selection_Summary_Statistics_01OCT2025.tsv.gz"
export ANCESTRY_TSV="${DOWNLOADS_DIR}/Ancestry_Composition_3way_qpAdm_Patterson2022.tsv"
export STABLE1_XLSX="${DOWNLOADS_DIR}/41586_2026_10358_MOESM3_ESM.xlsx"
export LDSC_DIR="${PROJECT_DIR}/tools/ldsc"
export LD_SCORES="${DOWNLOADS_DIR}/eur_w_ld_chr"
export HAPMAP3_SNPS="${DOWNLOADS_DIR}/w_hm3.snplist"

# ---------------------------------------------------------------------------
# Pipeline constants
# ---------------------------------------------------------------------------
# Clump-and-threshold — Akbari's Fig. 4 polygenic score parameters
export CLUMP_P1=1e-3
export CLUMP_R2=0.05
export CLUMP_KB=500

# Genetic relationship matrix — LD pruning and target SNP count.
# GRM_MAF=0 follows the paper, whose GRM uses "all autosomal SNPs passing quality
# control with MAF>0". An earlier 0.01 here cut the pruned set from ~117,000 to
# ~68,900, against the 112,683 the paper reports.
export GRM_MAF=0
export GRM_PRUNE="1000 1 0.05"
export GRM_SNPS=112683

# Ancestry grouping — minimum qpAdm fraction to call an individual "pure"
export ANCESTRY_PURITY=0.90

# Analysis variant set — 1 restricts to FILTER == PASS (MAF >= 1%). This is a
# deliberate departure: the paper used all 9,739,624, since FILTER is a warning
# flag rather than an exclusion. Set 0 to reproduce the paper's variant set.
export MAF_FILTER=1

# Reporting
export ALPHA=0.05
export PLOT_BP=10000
export SEED=42

# PLINK resources
export PLINK_THREADS="${PLINK_THREADS:-4}"

# The five ReGPC Big Five traits: <tag>:<ReGPC code>
ALL_TRAITS=(
    "conscientiousness:con"
    "agreeableness:agr"
    "neuroticism:neu"
    "extraversion:ext"
    "openness:ope"
)

# ---------------------------------------------------------------------------
# Configuration — interactive or via environment variables
# ---------------------------------------------------------------------------
# Non-interactive mode: set TRAITS and NFLIP as environment variables to skip
# the prompts (useful for Docker / CI).
#   Example: TRAITS=all NFLIP=100 bash main.sh
# ---------------------------------------------------------------------------
# Non-interactive when either knob is preset, or when stdin is not a terminal
# (nohup, cron, CI) -- otherwise `read` hits EOF and set -e kills the run with
# no message at all.
if [[ -n "${TRAITS:-}" || -n "${NFLIP:-}" || ! -t 0 ]]; then
    TRAITS="${TRAITS:-all}"
    NFLIP="${NFLIP:-100}"
    export TRAITS NFLIP
    echo "============================================"
    echo "Pipeline Configuration (from environment)"
    echo "============================================"
    echo "  TRAITS=${TRAITS}"
    echo "  NFLIP=${NFLIP}"
    echo ""
else
    echo "============================================"
    echo "Pipeline Configuration"
    echo "============================================"
    echo ""
    echo "Select traits to analyse:"
    echo ""
    echo "  all    All five Big Five traits (conscientiousness, agreeableness,"
    echo "         neuroticism, extraversion, openness). Roughly 5 minutes of"
    echo "         compute per trait once the data are downloaded."
    echo ""
    echo "  You may also give a comma-separated subset, e.g."
    echo "         conscientiousness,agreeableness"
    echo ""
    read -r -p "Enter traits [default: all]: " TRAITS_INPUT || TRAITS_INPUT=""
    export TRAITS="${TRAITS_INPUT:-all}"
    echo "  -> TRAITS=${TRAITS}"
    echo ""

    echo "Select the number of sign-flip replicates (NFLIP)."
    echo "  These calibrate the inflation factor lambda that corrects the test"
    echo "  statistic. Akbari et al. used 100."
    echo ""
    echo "  100    Faithful to the published analysis. Fast, but lambda is a"
    echo "         noisy Monte-Carlo estimate at this many flips, so the exact"
    echo "         P value moves between seeds."
    echo "  1000   Roughly 10x slower per trait, and a stable P value."
    echo ""
    read -r -p "Enter NFLIP [default: 100]: " NFLIP_INPUT || NFLIP_INPUT=""
    NFLIP_INPUT="${NFLIP_INPUT:-100}"
    if ! [[ "${NFLIP_INPUT}" =~ ^[0-9]+$ ]] || (( NFLIP_INPUT < 1 )); then
        echo "Error: NFLIP must be a positive integer." >&2
        exit 1
    fi
    export NFLIP="${NFLIP_INPUT}"
    echo "  -> NFLIP=${NFLIP}"
    echo ""
fi

# Resolve the trait selection into an array of "<tag>:<code>" entries.
SELECTED=()
if [[ "${TRAITS}" == "all" ]]; then
    SELECTED=("${ALL_TRAITS[@]}")
else
    IFS=',' read -r -a WANTED <<< "${TRAITS}"
    for want in "${WANTED[@]}"; do
        want="$(echo "${want}" | tr -d '[:space:]')"
        found=""
        for entry in "${ALL_TRAITS[@]}"; do
            [[ "${entry%%:*}" == "${want}" ]] && found="${entry}"
        done
        if [[ -z "${found}" ]]; then
            echo "Error: unknown trait '${want}'." >&2
            echo "       Known traits: ${ALL_TRAITS[*]%%:*}" >&2
            exit 1
        fi
        SELECTED+=("${found}")
    done
fi

# ---------------------------------------------------------------------------
# Volume mount support (Docker)
# ---------------------------------------------------------------------------
# When a volume is mounted at pipeline-output/ (the documented Docker usage),
# redirect all generated data directories there via symlinks so that results
# persist after the container exits.
#
#   docker run --rm -v $(pwd)/data:/app/pipeline-output adna-selection
#
PIPELINE_OUTPUT="${PROJECT_DIR}/pipeline-output"
if [[ -d "${PIPELINE_OUTPUT}" ]]; then
    echo "==> Volume detected at ${PIPELINE_OUTPUT} — redirecting output directories"
    for subdir in downloads work results logs; do
        target="${PIPELINE_OUTPUT}/${subdir}"
        link="${PROJECT_DIR}/${subdir}"
        # Docker creates a missing bind-mount directory owned by root, so with
        # --user this is the first thing that fails -- and a bare mkdir error
        # under set -e says nothing about why.
        if ! mkdir -p "${target}" 2>/dev/null; then
            echo "Error: cannot write ${PIPELINE_OUTPUT}" >&2
            echo "       (owned by uid $(stat -c %u "${PIPELINE_OUTPUT}" 2>/dev/null || echo '?'), running as uid $(id -u))." >&2
            echo "       Create the host directory before running, e.g.:" >&2
            echo "         mkdir -p adna-data && docker run --user \$(id -u):\$(id -g) ..." >&2
            exit 1
        fi
        if [[ ! -L "${link}" ]]; then
            # Migrate rather than delete. The image bakes the European LD scores
            # into downloads/, and a native run may already hold ~29 GB there, so
            # an unconditional rm -rf would destroy one or the other. Move across
            # only what the volume does not already have: anything the user put
            # in the volume wins, and nothing of theirs is ever overwritten.
            if [[ -d "${link}" && -n "$(ls -A "${link}" 2>/dev/null)" ]]; then
                moved=0
                while IFS= read -r item; do
                    base="$(basename "${item}")"
                    if [[ ! -e "${target}/${base}" ]]; then
                        mv "${item}" "${target}/" && moved=$((moved + 1))
                    fi
                done < <(find "${link}" -mindepth 1 -maxdepth 1)
                [[ "${moved}" -gt 0 ]] \
                    && echo "  migrated ${moved} item(s) from ${subdir}/ into the volume"
            fi
            rm -rf "${link}"
            ln -s "${target}" "${link}"
        fi
    done
    echo ""
fi

# ---------------------------------------------------------------------------
# Logging — all subsequent output goes to both terminal and log file
# ---------------------------------------------------------------------------
mkdir -p "${PROJECT_DIR}/logs"
LOG_FILE="${PROJECT_DIR}/logs/main_run_$(date +%Y%m%d_%H%M%S).log"
exec > >(tee -a "${LOG_FILE}") 2>&1

echo "============================================"
echo "Pipeline Run — $(date)"
echo "============================================"
echo "  TRAITS=${TRAITS}"
echo "  NFLIP=${NFLIP}, SEED=${SEED}"
echo "  CLUMP_P1=${CLUMP_P1}, CLUMP_R2=${CLUMP_R2}, CLUMP_KB=${CLUMP_KB}"
echo "  GRM_MAF=${GRM_MAF}, GRM_PRUNE=${GRM_PRUNE}, GRM_SNPS=${GRM_SNPS}"
echo "  ANCESTRY_PURITY=${ANCESTRY_PURITY}, ALPHA=${ALPHA}"
echo "  PLINK_THREADS=${PLINK_THREADS}"
echo "  LOG_FILE=${LOG_FILE}"
echo ""

mkdir -p "${WORK_DIR}" "${OUTPUT_DIR}"

# ---------------------------------------------------------------------------
# Step 1 — Install PLINK 2.0, LDSC, and the Python environment
# ---------------------------------------------------------------------------
echo "============================================"
echo "Step 1: Install tools"
echo "============================================"
bash "${PROJECT_DIR}/setup_plink.sh"
bash "${PROJECT_DIR}/setup_python.sh"
bash "${PROJECT_DIR}/setup_ldsc.sh"

"${PLINK2}" --version > /dev/null 2>&1 || { echo "Error: plink2 failed to run" >&2; exit 1; }
"${PYTHON}" -c "import numpy, pandas, scipy, matplotlib" \
    || { echo "Error: Python environment incomplete" >&2; exit 1; }
echo ""

# ---------------------------------------------------------------------------
# Step 2 — Download public inputs
# ---------------------------------------------------------------------------
echo "============================================"
echo "Step 2: Download public inputs (~29 GB)"
echo "============================================"
bash "${PROJECT_DIR}/download_data.sh"
echo ""

# ---------------------------------------------------------------------------
# Step 3 — Split the panel and attach sample dates
# ---------------------------------------------------------------------------
echo "============================================"
echo "Step 3: Split ancient / modern; build the analysis variant set"
echo "============================================"

if [[ -f "${WORK_DIR}/dates.tsv" && -f "${WORK_DIR}/eur1kg.keep" ]]; then
    echo "  [skip] Sample lists and dates already exist in ${WORK_DIR}/"
else
    "${PYTHON}" "${PROJECT_DIR}/prepare_samples.py"
fi
"${PYTHON}" "${PROJECT_DIR}/prepare_variants.py"
echo ""

# ---------------------------------------------------------------------------
# Step 4 — Build the ancient genetic relationship matrix
# ---------------------------------------------------------------------------
echo "============================================"
echo "Step 4: Build the ancient GRM (trait-independent)"
echo "============================================"

if [[ -f "${WORK_DIR}/grm.eigen.npz" ]]; then
    echo "  [skip] GRM already built at ${WORK_DIR}/grm.eigen.npz"
else
    "${PYTHON}" "${PROJECT_DIR}/04_build_grm.py"
fi
echo ""

# ---------------------------------------------------------------------------
# Step 5 — Per-trait selection tests
# ---------------------------------------------------------------------------
echo "============================================"
echo "Step 5: Selection tests (${#SELECTED[@]} trait(s))"
echo "============================================"

TAGS=()
for entry in "${SELECTED[@]}"; do
    tag="${entry%%:*}"
    code="${entry##*:}"
    TAGS+=("${tag}")
    gwas="${DOWNLOADS_DIR}/gwas/ReGPC_${code}_eur.txt.gz"

    echo "--------------------------------------------"
    echo "  ${tag}"
    echo "--------------------------------------------"

    # Stage 05 creates this file and Stage 06 appends r_s to it, so the guard
    # has to test the LAST row written -- otherwise a run killed between the two
    # is skipped forever and silently reports no r_s.
    # <tag>.pgs.tsv is included because Stage 6 reads it for every trait, so
    # reclaiming work/ while keeping results/ must re-run the trait, not crash
    # at the very last step.
    if [[ -f "${OUTPUT_DIR}/${tag}.selection_stats.tsv" \
       && -f "${WORK_DIR}/${tag}.pgs.tsv" ]] \
       && grep -q $'^r_s\t' "${OUTPUT_DIR}/${tag}.selection_stats.tsv"; then
        echo "  [skip] ${tag} already has complete selection statistics"
        echo ""
        continue
    fi

    "${PYTHON}" "${PROJECT_DIR}/00_adapt.py" "${gwas}" "${WORK_DIR}/${tag}.input.tsv"
    "${PYTHON}" "${PROJECT_DIR}/01_harmonize.py" "${WORK_DIR}/${tag}.input.tsv" "${tag}"
    "${PYTHON}" "${PROJECT_DIR}/02_clump.py" "${tag}"
    "${PYTHON}" "${PROJECT_DIR}/03_score_pgs.py" "${tag}"
    "${PYTHON}" "${PROJECT_DIR}/05_lmm.py" "${tag}"
    "${PYTHON}" "${PROJECT_DIR}/06_rs.py" "${tag}" "${WORK_DIR}/${tag}.input.tsv"

    # These three are each several hundred MB per trait and are not needed again.
    rm -f "${WORK_DIR}/${tag}.input.tsv" \
          "${WORK_DIR}/${tag}.harmonized.tsv" \
          "${WORK_DIR}/${tag}.clump_input.tsv"
    echo ""
done

# ---------------------------------------------------------------------------
# Step 6 — Composite figure
# ---------------------------------------------------------------------------
echo "============================================"
echo "Step 6: Draw the composite figure"
echo "============================================"
"${PYTHON}" "${PROJECT_DIR}/07_figure.py" \
    "${OUTPUT_DIR}/selection_composite.png" "${TAGS[@]}"
echo ""

# ---------------------------------------------------------------------------
# Summary
# ---------------------------------------------------------------------------
echo "============================================"
echo "Results"
echo "============================================"
printf '%-22s %10s %12s %10s\n' trait gamma P_gamma r_s
for tag in "${TAGS[@]}"; do
    f="${OUTPUT_DIR}/${tag}.selection_stats.tsv"
    [[ -f "${f}" ]] && awk -F'\t' -v n="${tag}" '
        NR==1{for(i=1;i<=NF;i++) col[$i]=i; next}
        $1=="gamma"{g=$(col["estimate"]); p=$(col["p_corrected"])}
        $1=="r_s"{r=$(col["estimate"])}
        END{if (r=="") r="n/a"; printf "%-22s %10.3f %12.3g %10s\n", n, g, p, r}' "${f}"
done
echo ""
echo "  Figure:  ${OUTPUT_DIR}/selection_composite.png"
echo "  Stats:   ${OUTPUT_DIR}/<trait>.selection_stats.tsv"
echo "  Log:     ${LOG_FILE}"
echo "============================================"
