"""STAGE 3 — Score the polygenic score in both halves of the panel and standardize.

    PGS_i = sum_j w_j * (dosage of the effect allele at lead SNP j)

computed with `plink2 --score ... cols=scoresums`. Ancient and modern individuals
live in the same .pgen and are scored with the *same* weight file, so the two sets
of scores are on an identical scale by construction.

The ancient scores are then centred and scaled by the mean and SD of the score in
the 503 modern 1000 Genomes Europeans:

    z_i = (PGS_i - mean_modern) / sd_modern

which is what puts gamma in "modern SD units per 10,000 years" in Stage 5. Note
this is a linear rescale of the outcome, so it fixes gamma's units only -- the Z
statistic and P value of the selection test are invariant to it.

Usage:  03_score_pgs.py <tag>
Reads : $WORK_DIR/<tag>.score.{beta,sign}, ancient.keep, eur1kg.keep
Writes: <tag>.pgs.tsv       IID  pgs_beta  pgs_sign   (ancient, standardized)
        <tag>.pgs_meta.tsv  the modern mean/SD used, per weighting
"""
import os
import re
import subprocess
import sys
from pathlib import Path

import pandas as pd

WORK = Path(os.environ["WORK_DIR"])
PFILE = Path(os.environ["PFILE"])
PLINK2 = os.environ["PLINK2"]
THREADS = os.environ.get("PLINK_THREADS", "4")


def log(m):
    print(f"[03] {m}", flush=True)


def score(scorefile, keep, out):
    r = subprocess.run(
        [PLINK2, "--pfile", str(PFILE), "--keep", str(keep),
         "--score", str(scorefile), "1", "2", "3", "header", "cols=scoresums",
         "--threads", THREADS, "--out", str(out)],
        capture_output=True, text=True)
    sscore = Path(str(out) + ".sscore")
    if not sscore.exists():
        log("plink2 --score failed:")
        log(r.stderr[-2000:] or r.stdout[-2000:])
        sys.exit(1)

    # plink2 only errors when EVERY weight mismatches; a few bad allele codes are
    # skipped with a warning. That would silently score the PGS on a different SNP
    # set from the one Stage 5 uses for its sign-flip calibration, so insist that
    # every weight was used.
    n_want = sum(1 for _ in open(scorefile)) - 1
    m = re.search(r"--score: (\d+) variants processed", r.stdout or "")
    n_used = int(m.group(1)) if m else -1
    if n_used != n_want:
        log(f"ERROR: plink2 scored {n_used} of {n_want} weights from "
            f"{Path(scorefile).name} (mismatching allele code?)")
        log((r.stdout or "")[-1500:])
        sys.exit(1)
    s = pd.read_csv(sscore, sep="\t")
    id_col = "IID" if "IID" in s.columns else s.columns[0]
    sum_col = [c for c in s.columns if c.endswith("_SUM")][-1]
    s = s[[id_col, sum_col]].rename(columns={id_col: "IID", sum_col: "score"})
    for suffix in (".sscore", ".log"):
        Path(str(out) + suffix).unlink(missing_ok=True)
    return s


def main():
    tag = sys.argv[1]
    ancient_keep, modern_keep = WORK / "ancient.keep", WORK / "eur1kg.keep"

    standardized, meta = {}, []
    for weighting in ("beta", "sign"):
        sf = WORK / f"{tag}.score.{weighting}"
        anc = score(sf, ancient_keep, WORK / f"_{tag}.anc.{weighting}")
        mod = score(sf, modern_keep, WORK / f"_{tag}.mod.{weighting}")

        mu, sd = mod["score"].mean(), mod["score"].std(ddof=0)
        if not sd > 0:
            log(f"ERROR: modern reference SD is {sd} for the {weighting} weighting")
            sys.exit(1)
        anc["z"] = (anc["score"] - mu) / sd
        standardized[weighting] = anc.set_index("IID")["z"]
        meta.append(dict(weighting=weighting, modern_n=len(mod),
                         modern_mean=mu, modern_sd=sd, ancient_n=len(anc)))
        log(f"{weighting}: modern (n={len(mod)}) mean={mu:.4f} sd={sd:.4f}; "
            f"{len(anc):,} ancient individuals scored")

    out = pd.DataFrame({"pgs_beta": standardized["beta"],
                        "pgs_sign": standardized["sign"]}).reset_index()
    out.to_csv(WORK / f"{tag}.pgs.tsv", sep="\t", index=False)
    pd.DataFrame(meta).to_csv(WORK / f"{tag}.pgs_meta.tsv", sep="\t", index=False)
    log(f"WROTE {tag}.pgs.tsv ({len(out):,} ancient individuals)")


if __name__ == "__main__":
    main()
