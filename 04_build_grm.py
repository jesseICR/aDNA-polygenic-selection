"""STAGE 4 — Build the ancient genetic relationship matrix (once, for all traits).

The selection test regresses polygenic score on sample date. Ancient West Eurasia
is heavily structured in *both* -- hunter-gatherer, farmer and steppe ancestries
enter at different times -- so an uncorrected regression would report ancestry
differences as selection. Akbari controls for this with a linear mixed model whose
random effect has covariance proportional to a GRM built from LD-pruned SNPs.

Recipe, following the paper: restrict to the analysis variant set, LD-prune with
`--indep-pairwise 1000 1 0.05`, then take up to 112,683 independent SNPs and
compute the relatedness matrix over the ancient individuals only.

GRM_MAF defaults to 0 because the paper's GRM uses "all autosomal SNPs passing
quality control with MAF>0", and the prune then lands near their published
112,683. This stage deliberately reads grm_variants.txt (the full high-quality
set) rather than the possibly MAF-filtered analysis_variants.txt: narrowing the
GRM to common variants cuts the pruned set to roughly 69,200 and systematically
shrinks every trait's test statistic, while buying nothing -- the score is where
rare-variant noise matters, not the structure correction.

This stage is trait-independent, so it runs once and every trait reuses its
eigendecomposition. It is also the most expensive stage: the GRM is a dense
15,836 x 15,836 matrix (~2 GB in float64) and eigendecomposing it needs several GB
of working memory.

Usage:  04_build_grm.py
Reads : $PFILE, $WORK_DIR/ancient.keep, $HQ_VARIANTS
Writes: $WORK_DIR/grm.eigen.npz   (w = eigenvalues, U = eigenvectors, iid = order)
"""
import os
import subprocess
import sys
from pathlib import Path

import numpy as np
import pandas as pd

WORK = Path(os.environ["WORK_DIR"])
PFILE = Path(os.environ["PFILE"])
PLINK2 = os.environ["PLINK2"]
THREADS = os.environ.get("PLINK_THREADS", "4")

N_GRM = int(os.environ.get("GRM_SNPS", 112683))
GRM_MAF = os.environ.get("GRM_MAF", "0")
# plink2 treats --maf 0 as "keep everything", but passing the flag at all still
# excludes monomorphic sites; omit it entirely to mean MAF > 0 as the paper does.
MAF_FLAG = [] if float(GRM_MAF) <= 0 else ["--maf", GRM_MAF]
PRUNE = os.environ.get("GRM_PRUNE", "1000 1 0.05").split()
SEED = int(os.environ.get("SEED", 42))


def log(m):
    print(f"[04] {m}", flush=True)


def run(cmd):
    r = subprocess.run(cmd, capture_output=True, text=True)
    if r.returncode != 0:
        log("plink2 failed:")
        log(r.stderr[-2000:] or r.stdout[-2000:])
        sys.exit(1)
    return r


def main():
    keep = WORK / "ancient.keep"
    out = WORK / "grm.eigen.npz"
    if out.exists():
        log(f"[skip] {out.name} already exists")
        return

    # Prune within the same analysis variant set the polygenic scores use.
    # (Every cached artifact below is written to a temp path and renamed, so a
    # run killed mid-write leaves nothing for the next run's guard to accept.)
    hq_ids = WORK / "grm_variants.txt"
    log(f"GRM variant set: {sum(1 for _ in open(hq_ids)):,}")

    # The pruned list depends on the MAF floor, the pruning parameters and the
    # variant set. Stamp the settings that produced it, so changing any of them
    # re-prunes instead of silently reusing a list built under different rules --
    # which is exactly what "delete grm.eigen.npz to rebuild" would otherwise hit.
    prune = WORK / "grm.prune"
    stamp = WORK / "grm.prune.setting"
    want = f"GRM_MAF={GRM_MAF}|GRM_PRUNE={' '.join(PRUNE)}|VARIANTS={hq_ids.name}"
    cached = (Path(str(prune) + ".prune.in").exists()
              and stamp.exists() and stamp.read_text().strip() == want)
    if not cached:
        log(f"LD-pruning (--indep-pairwise {' '.join(PRUNE)}"
            + (f", MAF >= {GRM_MAF}" if MAF_FLAG else ", no MAF floor") + ") ...")
        run([PLINK2, "--pfile", str(PFILE), "--keep", str(keep), "--autosome",
             "--extract", str(hq_ids), *MAF_FLAG,
             "--indep-pairwise", *PRUNE,
             "--threads", THREADS, "--out", str(prune)])
        stamp.write_text(want + "\n")
    else:
        log(f"[skip] reusing the cached prune for {want}")
    pruned = pd.read_csv(str(prune) + ".prune.in", header=None)[0]
    log(f"independent high-quality SNPs: {len(pruned):,}")

    if len(pruned) > N_GRM:
        snps = pruned.sample(n=N_GRM, random_state=SEED)
        log(f"subsampling to {N_GRM:,} SNPs to match the published GRM size")
    else:
        snps = pruned
        log(f"using all {len(snps):,} (fewer than the published {N_GRM:,})")
    grm_snps = WORK / "grm_snps.txt"
    snps.to_csv(grm_snps, index=False, header=False)

    grm = WORK / "grm"
    log("computing the relationship matrix (dense; this is the slow step)...")
    run([PLINK2, "--pfile", str(PFILE), "--keep", str(keep), *MAF_FLAG,
         "--extract", str(grm_snps), "--make-rel", "square", "bin",
         "--threads", THREADS, "--out", str(grm)])

    iid = [l.split()[-1] for l in open(str(grm) + ".rel.id") if not l.startswith("#")]
    n = len(iid)
    # plink2 writes float64 for 'bin' and float32 for 'bin4'; infer from file size
    # rather than trusting the flag, so either is read correctly.
    nbytes = Path(str(grm) + ".rel.bin").stat().st_size
    dtype = {8: np.float64, 4: np.float32}.get(nbytes // (n * n))
    if dtype is None:
        log(f"ERROR: {nbytes:,} bytes is not a whole multiple of {n}x{n}")
        sys.exit(1)
    K = np.fromfile(str(grm) + ".rel.bin", dtype=dtype).astype(np.float64).reshape(n, n)

    log(f"GRM {n}x{n} built from {len(snps):,} SNPs; eigendecomposing...")
    w, U = np.linalg.eigh(K)
    # The temp name must itself end in .npz: np.savez silently appends the
    # extension otherwise, and the rename below would then miss the file.
    tmp = out.with_suffix(".tmp.npz")
    np.savez(tmp, w=w, U=U, iid=np.array(iid))
    os.replace(tmp, out)
    log(f"WROTE grm.eigen.npz  n={n}  eigenvalues [{w[0]:.3f}, {w[-1]:.3f}]")

    Path(str(grm) + ".rel.bin").unlink(missing_ok=True)


if __name__ == "__main__":
    main()
