"""STAGE 0 — Adapt any GWAS summary statistics file to the pipeline's format.

The rest of the pipeline expects a tab-separated file with these columns:

    ID   CHR   POS   A1   A2   BETA   SE   P   N

where ID is the rsID, CHR/POS are GRCh37 (hg19) coordinates, and A1 is the
effect allele that BETA refers to.

Column names are auto-detected, so most public summary statistics work
unchanged. The ReGPC Big Five files used as this repo's worked example
(SNP CHR POS A1 A2 MAF INFO BETA SE P N) are already in this shape.

If your GWAS reports an odds ratio instead of a beta, set --or-to-beta to
log-transform it. If it has no per-SNP sample size, pass --n <N>.

Usage:  00_adapt.py <input.txt[.gz]> <output.tsv> [--or-to-beta] [--n <N>]
"""
import argparse
import gzip
import os
import sys
from pathlib import Path

import pandas as pd
import numpy as np

# Accepted spellings for each required column, lowercased. First match wins.
ALIASES = {
    "ID":   ["snp", "rsid", "rs_id", "id", "variant_id", "marker", "markername", "snpid"],
    "CHR":  ["chr", "chrom", "chromosome", "#chrom", "hg19chr"],
    "POS":  ["pos", "bp", "position", "base_pair_location", "bp_hg19", "pos_hg19"],
    "A1":   ["a1", "effect_allele", "allele1", "ea", "tested_allele", "alt"],
    "A2":   ["a2", "other_allele", "allele2", "nea", "non_effect_allele", "ref"],
    "BETA": ["beta", "b", "effect", "effect_size", "log_odds"],
    "SE":   ["se", "standard_error", "stderr", "se_beta"],
    "P":    ["p", "pval", "p_value", "pvalue", "p_bolt_lmm", "p-value"],
    "N":    ["n", "obs_ct", "n_complete_samples", "samplesize", "n_total", "neff"],
}
OR_ALIASES = ["or", "odds_ratio", "oddsratio"]


def log(m):
    print(f"[00] {m}", flush=True)


def pick(cols_lower, wanted):
    for alias in ALIASES[wanted]:
        if alias in cols_lower:
            return cols_lower[alias]
    return None


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("infile")
    ap.add_argument("outfile")
    ap.add_argument("--or-to-beta", action="store_true",
                    help="input reports an odds ratio; store log(OR) as BETA")
    ap.add_argument("--n", type=float, default=None,
                    help="fixed sample size, if the file has no N column")
    ap.add_argument("--min-n-frac", type=float,
                    default=float(os.environ.get("MIN_N_FRAC", 0.67)),
                    help="drop SNPs whose N is below this fraction of the 90th "
                         "percentile of N (LDSC's default rule; 0 disables)")
    args = ap.parse_args()

    src = Path(args.infile)
    log(f"reading {src.name}")
    # Sniff the delimiter from the header, then use the fast C parser for the
    # full read -- these files run to hundreds of millions of rows.
    opener = gzip.open if src.suffix == ".gz" else open
    with opener(src, "rt") as fh:
        header = fh.readline().rstrip("\n")
    sep = max(["\t", ",", " ", ";"], key=header.count)
    log(f"delimiter: {sep!r}")
    df = pd.read_csv(src, sep=sep, nrows=5)
    cols_lower = {c.strip().lower(): c for c in df.columns}

    mapping, missing = {}, []
    for want in ("ID", "CHR", "POS", "A1", "A2", "SE", "P"):
        got = pick(cols_lower, want)
        (mapping.setdefault(want, got) if got else missing.append(want))

    # BETA may arrive as an odds ratio
    beta_col = pick(cols_lower, "BETA")
    or_col = next((cols_lower[a] for a in OR_ALIASES if a in cols_lower), None)
    if beta_col:
        mapping["BETA"] = beta_col
    elif or_col:
        mapping["BETA"] = or_col
        args.or_to_beta = True
        log(f"no BETA column; using log({or_col}) as the effect size")
    else:
        missing.append("BETA")

    n_col = pick(cols_lower, "N")
    if n_col:
        mapping["N"] = n_col
    elif args.n is None:
        missing.append("N (pass --n <N> if the file has no per-SNP sample size)")

    if missing:
        log(f"ERROR: could not find column(s): {', '.join(missing)}")
        log(f"       columns present: {', '.join(df.columns)}")
        sys.exit(1)

    usecols = list(dict.fromkeys(mapping.values()))
    log(f"column map: {', '.join(f'{k}<-{v}' for k, v in mapping.items())}")

    out = pd.read_csv(src, sep=sep, usecols=usecols, low_memory=False)
    out = out.rename(columns={v: k for k, v in mapping.items()})
    if args.n is not None and "N" not in out.columns:
        out["N"] = args.n

    if args.or_to_beta:
        out["BETA"] = np.log(pd.to_numeric(out["BETA"], errors="coerce"))

    out["CHR"] = (out["CHR"].astype(str).str.strip()
                  .str.replace(r"^chr", "", regex=True, case=False))
    out["A1"] = out["A1"].astype(str).str.upper().str.strip()
    out["A2"] = out["A2"].astype(str).str.upper().str.strip()
    for c in ("POS", "BETA", "SE", "P", "N"):
        out[c] = pd.to_numeric(out[c], errors="coerce")

    before = len(out)
    out = out.dropna(subset=["ID", "CHR", "POS", "A1", "A2", "BETA", "SE", "P", "N"])
    out = out[(out["SE"] > 0) & (out["P"] > 0) & (out["P"] <= 1)]
    out = out[out["CHR"].isin([str(i) for i in range(1, 23)])]   # autosomes only
    out["POS"] = out["POS"].astype("int64")

    # ---- per-SNP sample size -------------------------------------------------
    # In a meta-analysis, N varies enormously across SNPs: one measured in every
    # contributing cohort sits near the maximum, while one genotyped by only a
    # couple of studies can be an order of magnitude lower. Those low-N SNPs have
    # inflated effect estimates (larger |beta| at the same P), and because a
    # clump-and-threshold score weights by beta, a handful of them can dominate
    # the score and wash out real signal.
    #
    # We apply LDSC munge_sumstats' default rule -- keep N >= 2/3 of the 90th
    # percentile -- so the polygenic score (Stages 2-5) and the LDSC genetic
    # correlation (Stage 6) are built from the same set of SNPs.
    if args.min_n_frac > 0 and len(out):
        n_cutoff = args.min_n_frac * out["N"].quantile(0.9)
        n_before = len(out)
        out = out[out["N"] >= n_cutoff]
        log(f"per-SNP sample size: keeping N >= {n_cutoff:,.0f} "
            f"({n_before - len(out):,} of {n_before:,} SNPs dropped)")

    Path(args.outfile).parent.mkdir(parents=True, exist_ok=True)
    out[["ID", "CHR", "POS", "A1", "A2", "BETA", "SE", "P", "N"]].to_csv(
        args.outfile, sep="\t", index=False)
    log(f"WROTE {args.outfile}: {len(out):,} autosomal SNPs "
        f"({before - len(out):,} dropped as malformed/non-autosomal)")


if __name__ == "__main__":
    main()
