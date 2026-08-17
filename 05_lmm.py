"""STAGE 5 — The selection test: gamma and gamma_sign from a linear mixed model.

Model (Akbari et al. 2026, eq. 6):

    y = a + t * gamma + g + e,     g ~ N(0, s2g * K),   e ~ N(0, s2e * I)

with y the standardized polygenic score, t = date_bp / -10000 (so a positive gamma
means the score *increased* towards the present), and K the ancient GRM from
Stage 4. Fitted by the EMMA method -- eigendecompose K once, profile the REML
likelihood over delta = s2e/s2g, then solve the fixed effects by GLS. This is the
same model GEMMA fits, just specialised to a single random effect.

    gamma       PGS weighted by the GWAS beta      -- responds to effect sizes
    gamma_sign  PGS weighted by sign(beta) only    -- robust to a few large betas

INFLATION CORRECTION. A polygenic score is a sum over thousands of correlated SNPs,
so its sampling variance is larger than the LMM's residual assumption implies, and
the naive Z is anti-conservative. Akbari calibrates it empirically: randomly flip
the sign of every SNP weight, recompute the score, and refit. Under the null of no
directional selection those flipped scores should give Z ~ N(0,1); the observed
spread gives an inflation factor

    lambda = median(Z_null^2) / 0.4549      (0.4549 = the median of a chi-square_1)

clamped to [1, 3.16], and the reported statistic is Z / sqrt(lambda).

WHICH NUMBERS ARE COMPARABLE TO THE PAPER. The paper folds the inflation
correction into the STANDARD ERROR rather than into Z -- algebraically the same
thing, but easy to misread. In Supplementary Table 5 gamma_z is exactly
gamma/gamma_se, so gamma_se is the ADJUSTED error and gamma_p the ADJUSTED P.
Confirmed numerically: across the paper's own Fig. 4 traits our se*sqrt(lambda)
has median 0.1231 against STable5's 0.1239, while our raw se is 35% smaller.

This stage therefore writes both, and they can differ by orders of magnitude:

    z, p                                              raw Wald test
    lambda, se_corrected, z_corrected, p_corrected    the paper's convention

Report `estimate +/- se_corrected (p_corrected)` to compare with the paper. Those
three are mutually consistent: estimate/se_corrected == z_corrected. Pairing the
raw se with the corrected P -- an easy slip -- prints an error bar that
contradicts its own P value by orders of magnitude. Set P_CONVENTION=raw for the
uncorrected test instead.

  NOTE ON NFLIP: lambda is a Monte-Carlo estimate. At the published NFLIP=100 it is
  noisy enough to move P by more than an order of magnitude between seeds, and it
  frequently saturates the 3.16 clamp. The default here is the published 100; set
  NFLIP=1000 or more if you intend to quote a corrected P value.

Usage:  05_lmm.py <tag>
Writes: $OUTPUT_DIR/<tag>.selection_stats.tsv   (gamma, gamma_sign; r_s appended in Stage 6)
"""
import json
import os
import subprocess
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.optimize import minimize_scalar
from scipy.stats import norm

WORK = Path(os.environ["WORK_DIR"])
OUT = Path(os.environ["OUTPUT_DIR"])
PFILE = Path(os.environ["PFILE"])
PLINK2 = os.environ["PLINK2"]
THREADS = os.environ.get("PLINK_THREADS", "4")

NFLIP = int(os.environ.get("NFLIP", 100))
LAMBDA_MAX = float(os.environ.get("LAMBDA_MAX", 3.16))
SEED = int(os.environ.get("SEED", 42))
CHI2_1_MEDIAN = 0.4549

rng = np.random.default_rng(SEED)


def log(m):
    print(f"[05] {m}", flush=True)


def fit_lmm(y, UtX, w, U):
    """EMMA profile-REML fit. Returns (beta, se, z) for the 2nd fixed effect (date)."""
    n, p = UtX.shape
    Uty = U.T @ y

    def neg_reml(log_delta):
        D = w + np.exp(log_delta)
        XtDX = (UtX.T / D) @ UtX
        b = np.linalg.solve(XtDX, (UtX.T / D) @ Uty)
        rss = float(np.sum((Uty - UtX @ b) ** 2 / D))
        _, logdet = np.linalg.slogdet(XtDX)
        return 0.5 * ((n - p) * np.log(rss / (n - p)) + np.sum(np.log(D)) + logdet + (n - p))

    r = minimize_scalar(neg_reml, bounds=(-8, 10), method="bounded")
    D = w + np.exp(r.x)
    XtDX = (UtX.T / D) @ UtX
    XtDX_inv = np.linalg.inv(XtDX)
    b = XtDX_inv @ ((UtX.T / D) @ Uty)
    s2 = float(np.sum((Uty - UtX @ b) ** 2 / D) / (n - p))
    se = float(np.sqrt(s2 * XtDX_inv[1, 1]))
    return float(b[1]), se, float(b[1] / se)


def load_genotypes(lead, iid, tag):
    """Ancient dosages at the lead SNPs, aligned to A1, in the GRM's sample order."""
    ids = WORK / f"_{tag}.lead.ids"
    pd.Series(lead["variant_id"]).to_csv(ids, index=False, header=False)
    out = WORK / f"_{tag}.G"
    r = subprocess.run(
        [PLINK2, "--pfile", str(PFILE), "--keep", str(WORK / "ancient.keep"),
         "--extract", str(ids), "--export", "A", "--threads", THREADS, "--out", str(out)],
        capture_output=True, text=True)
    raw_path = Path(str(out) + ".raw")
    if not raw_path.exists():
        log("plink2 --export A failed:")
        log(r.stderr[-2000:] or r.stdout[-2000:])
        sys.exit(1)

    raw = pd.read_csv(raw_path, sep="\t").set_index("IID")
    skip = {"FID", "PAT", "MAT", "SEX", "PHENOTYPE"}
    # .raw column names are "<variant id>_<counted allele>"
    by_id = {}
    for c in raw.columns:
        if c in skip:
            continue
        vid, allele = c.rsplit("_", 1)
        by_id[vid] = (c, allele)

    a1 = dict(zip(lead["variant_id"], lead["A1"]))
    ordered = raw.reindex(iid)
    # reindex inserts an all-NaN row for any individual missing from the export,
    # and the mean-imputation below would turn that into a fabricated "average"
    # genome that still carries a real date and enters the model at full weight.
    missing = int(ordered.isna().all(axis=1).sum())
    if missing:
        log(f"ERROR: {missing:,} individuals in the GRM are absent from the "
            f"genotype export; refusing to impute them wholesale")
        sys.exit(1)
    G = np.empty((len(iid), len(lead)), dtype=np.float64)
    for j, vid in enumerate(lead["variant_id"].values):
        col, counted = by_id[vid]
        g = ordered[col].to_numpy(dtype=np.float64)
        if counted != a1[vid]:          # plink counted the other allele
            g = 2.0 - g
        g = np.where(np.isnan(g), np.nanmean(g), g)
        G[:, j] = g - g.mean()
    for p in (raw_path, Path(str(out) + ".log"), ids):
        p.unlink(missing_ok=True)
    return G


def main():
    tag = sys.argv[1]
    OUT.mkdir(parents=True, exist_ok=True)

    eig = np.load(WORK / "grm.eigen.npz", allow_pickle=True)
    w = np.maximum(eig["w"].astype(np.float64), 0.0)
    U = eig["U"]
    iid = [str(i) for i in eig["iid"]]

    dates = pd.read_csv(WORK / "dates.tsv", sep="\t").set_index("IID")["t"]
    pgs = pd.read_csv(WORK / f"{tag}.pgs.tsv", sep="\t").set_index("IID")
    lead = pd.read_csv(WORK / f"{tag}.leadsnps.tsv", sep="\t")

    # Restrict to individuals that have a GRM row, a date and a score.
    usable = [i for i in iid if i in dates.index and i in pgs.index]
    if len(usable) < len(iid):
        idx = [iid.index(i) for i in usable]
        w_full, U_full = eig["w"].astype(np.float64), eig["U"]
        K = (U_full * w_full) @ U_full.T
        K = K[np.ix_(idx, idx)]
        w, U = np.linalg.eigh(K)
        w = np.maximum(w, 0.0)
        iid = usable
        log(f"restricted GRM to {len(iid):,} individuals with a date and a score")

    n = len(iid)
    t = dates.reindex(iid).to_numpy(float)
    X = np.column_stack([np.ones(n), t])
    UtX = U.T @ X
    log(f"LMM on n={n:,} ancient individuals, {len(lead):,} score SNPs")

    res = {}
    for name, col in (("gamma", "pgs_beta"), ("gamma_sign", "pgs_sign")):
        y = pgs[col].reindex(iid).to_numpy(float)
        est, se, z = fit_lmm(y, UtX, w, U)
        res[name] = dict(estimate=est, se=se, z=z,
                         p=float(2 * norm.sf(abs(z))))
        log(f"{name}: {est:+.4f} (se {se:.4f}, Z {z:.3f}, raw P {res[name]['p']:.3e})")

    log(f"calibrating inflation with {NFLIP} sign-flips...")
    G = load_genotypes(lead, iid, tag)
    beta = lead["BETA"].to_numpy(float)
    for name, weights in (("gamma", beta), ("gamma_sign", np.sign(beta))):
        z_null = []
        for _ in range(NFLIP):
            flip = rng.choice([-1.0, 1.0], size=len(weights))
            z_null.append(fit_lmm(G @ (flip * weights), UtX, w, U)[2])
        lam = float(np.median(np.array(z_null) ** 2) / CHI2_1_MEDIAN)
        lam_clamped = min(max(lam, 1.0), LAMBDA_MAX)
        z_corr = res[name]["z"] / np.sqrt(lam_clamped)
        res[name].update(lambda_raw=lam, lambda_used=lam_clamped, z_corrected=z_corr,
                         se_corrected=res[name]["se"] * np.sqrt(lam_clamped),
                         p_corrected=float(2 * norm.sf(abs(z_corr))))
        note = " (clamped)" if abs(lam - lam_clamped) > 1e-9 else ""
        log(f"{name}: raw P={res[name]['p']:.3e} | lambda={lam:.3f}{note} -> "
            f"Z_corr={z_corr:+.3f}, corrected P={res[name]['p_corrected']:.3e}")

    json.dump(res, open(WORK / f"{tag}.lmm.json", "w"), indent=2)
    pd.DataFrame([
        dict(statistic=k, estimate=v["estimate"], se=v["se"],
             z=v["z"], p=v["p"],
             **{"lambda": v["lambda_used"]},
             se_corrected=v["se_corrected"],
             z_corrected=v["z_corrected"], p_corrected=v["p_corrected"])
        for k, v in res.items()
    ]).to_csv(OUT / f"{tag}.selection_stats.tsv", sep="\t", index=False)
    log(f"WROTE {tag}.selection_stats.tsv")


if __name__ == "__main__":
    main()
