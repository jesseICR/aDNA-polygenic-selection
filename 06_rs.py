"""STAGE 6 — r_s: the genetic correlation between GWAS effect and selection.

The third test fails differently from the first two. gamma and gamma_sign ask
whether the polygenic score of ancient individuals moved through time. r_s asks a
question that never looks at an individual: across the genome, do the alleles a
GWAS says increase a trait tend to be the same alleles that were selected for?

It is a cross-trait LDSC genetic correlation between

    the GWAS       beta per SNP, and
    selection      s   per SNP  (Akbari's published per-SNP selection coefficient)

so nothing Stages 2-5 do can reach it: no clumping, no LD reference for scoring,
no modern standardization, no GRM. It is NOT, however, independent evidence --
it shares the GWAS effect sizes with gamma, and Akbari estimated s in the same
15,836 ancient individuals the mixed model uses. It is an independent statistic
on overlapping data.

(This stage does read the Stage 0 output rather than the untouched download, but
munge_sumstats restricts to HapMap3 and applies its own sample-size filter, so
Stage 0's filter makes no material difference to r_s.)

Two deliberate departures from LDSC's defaults, both needed for this comparison:

  * `--chisq-max 100000`. In LDSC's rg path no chi-square filter is applied
    unless --chisq-max is given, so this is a deliberately non-binding ceiling
    rather than a relaxation: it documents that the strongly selected loci, which
    ARE the signal here, are kept. (The max(0.001*N, 80) rule often quoted for
    this flag lives in estimate_h2, not in the rg path.)
  * A widened median guard in munge_sumstats.py (applied by setup_ldsc.sh). s is
    skewed genome-wide, which trips a heuristic meant to catch mislabelled
    columns. r_s is a correlation, so a constant offset is irrelevant.

The selection statistic is munged once and cached, then reused by every trait.

ORIENTATION. s is signed with respect to the ALT allele, so A1 = ALT and
A2 = REF. This is the orientation that reproduces the published r_s (e.g. skin
pigmentation ~ -0.16 against Akbari's -0.17); orienting to the derived allele
instead attenuates r_s to roughly zero.

Usage:  06_rs.py <tag> <adapted_gwas.tsv>
Appends r_s to $OUTPUT_DIR/<tag>.selection_stats.tsv
"""
import math
import os
import re
import subprocess
import sys
from pathlib import Path

import pandas as pd

WORK = Path(os.environ["WORK_DIR"])
OUT = Path(os.environ["OUTPUT_DIR"])
PYTHON = os.environ.get("PYTHON", sys.executable)
LDSC_DIR = Path(os.environ["LDSC_DIR"])
LD_SCORES = Path(os.environ["LD_SCORES"])
HAPMAP3 = Path(os.environ["HAPMAP3_SNPS"])
SELECTION_STATS = Path(os.environ["SELECTION_STATS"])

# Number of ancient individuals the selection statistics were estimated from.
N_ANCIENT = int(os.environ.get("N_ANCIENT", 15836))
CHISQ_MAX = os.environ.get("CHISQ_MAX", "100000")


def log(m):
    print(f"[06] {m}", flush=True)


def munge(infile, out_prefix, signed):
    cmd = [PYTHON, str(LDSC_DIR / "munge_sumstats.py"),
           "--sumstats", str(infile),
           "--snp", "SNP", "--a1", "A1", "--a2", "A2",
           "--signed-sumstats", signed,
           "--N-col", "N",
           "--merge-alleles", str(HAPMAP3),
           "--out", str(out_prefix)]
    r = subprocess.run(cmd, capture_output=True, text=True)
    if not Path(str(out_prefix) + ".sumstats.gz").exists():
        log("munge_sumstats failed:")
        log((r.stdout or "")[-2000:])
        log((r.stderr or "")[-1000:])
        sys.exit(1)
    return Path(str(out_prefix) + ".sumstats.gz")


def selection_sumstats():
    """Munge Akbari's per-SNP selection coefficients once; reuse for every trait."""
    cached = WORK / "selection_s.sumstats.gz"
    if cached.exists():
        log("selection statistic already munged; reusing")
        return cached

    log("munging the per-SNP selection statistic (once) ...")
    rows = pd.read_csv(SELECTION_STATS, sep="\t", comment="#",
                       usecols=["REF", "ALT", "RSID", "S", "SE", "P_X"])
    rows = rows[rows["RSID"].astype(str).str.startswith("rs")]
    rows = rows.dropna(subset=["S", "SE"])
    rows = rows[rows["SE"] > 0]
    df = pd.DataFrame({
        "SNP": rows["RSID"].values,
        "A1": rows["ALT"].astype(str).str.upper().values,   # s is signed to ALT
        "A2": rows["REF"].astype(str).str.upper().values,
        "Z": (rows["S"] / rows["SE"]).values,
        "P": rows["P_X"].values,
        "N": N_ANCIENT,
    })
    tmp = WORK / "_selection_s.tsv"
    df.to_csv(tmp, sep="\t", index=False)
    log(f"{len(df):,} variants with a selection coefficient")
    # Munge to a scratch prefix and rename, so a killed run cannot leave a
    # truncated cache that every later trait then reuses.
    staged = munge(tmp, WORK / "_selection_s_staging", "Z,0")
    tmp.unlink(missing_ok=True)
    os.replace(staged, cached)
    return cached


def parse_rg(log_text):
    """Pull rg, se, z, p out of LDSC's 'Summary of Genetic Correlation' table."""
    for line in log_text.splitlines():
        parts = line.split()
        if (len(parts) >= 6
                and parts[0].endswith(".sumstats.gz")
                and parts[1].endswith(".sumstats.gz")):
            try:
                return (float(parts[2]), float(parts[3]),
                        float(parts[4]), float(parts[5]))
            except ValueError:
                continue
    return (float("nan"),) * 4


def main():
    tag, gwas_path = sys.argv[1], sys.argv[2]
    selection = selection_sumstats()

    g = pd.read_csv(gwas_path, sep="\t").rename(columns={"ID": "SNP"})
    trait_in = WORK / f"_{tag}_trait.tsv"
    g[["SNP", "A1", "A2", "BETA", "P", "N"]].to_csv(trait_in, sep="\t", index=False)
    trait = munge(trait_in, WORK / f"{tag}_trait", "BETA,0")
    trait_in.unlink(missing_ok=True)

    out_prefix = WORK / f"{tag}.rg"
    ld = str(LD_SCORES) + "/"
    r = subprocess.run(
        [PYTHON, str(LDSC_DIR / "ldsc.py"), "--rg", f"{selection},{trait}",
         "--ref-ld-chr", ld, "--w-ld-chr", ld,
         "--chisq-max", CHISQ_MAX, "--out", str(out_prefix)],
        capture_output=True, text=True)

    log_path = Path(str(out_prefix) + ".log")
    if not log_path.exists():
        log("ldsc.py --rg failed:")
        log((r.stdout or "")[-2000:])
        log((r.stderr or "")[-1000:])
        sys.exit(1)

    rg, se, z, p = parse_rg(log_path.read_text())
    if math.isnan(rg):
        log("ERROR: LDSC produced no genetic-correlation estimate.")
        log(f"       See {log_path} for its own diagnostics.")
        sys.exit(1)
    log(f"r_s = {rg:+.4f}  se={se:.4f}  Z={z:+.3f}  P={p:.3e}")

    # Idempotent: replace any existing r_s row.
    stats_path = OUT / f"{tag}.selection_stats.tsv"
    df = pd.read_csv(stats_path, sep="\t")
    df = df[df["statistic"] != "r_s"]
    # r_s has no sign-flip calibration; its P is LDSC's own, which is already
    # the convention the paper reports.
    df = pd.concat([df, pd.DataFrame([{
        "statistic": "r_s", "estimate": rg, "se": se,
        "z": z, "p": p, "lambda": float("nan"),
        "se_corrected": se, "z_corrected": z, "p_corrected": p,
    }])], ignore_index=True)
    tmp_stats = stats_path.with_suffix(".tsv.tmp")
    df.to_csv(tmp_stats, sep="\t", index=False)
    os.replace(tmp_stats, stats_path)
    log(f"appended r_s to {stats_path.name}")


if __name__ == "__main__":
    main()
