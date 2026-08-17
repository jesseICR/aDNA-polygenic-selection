"""STAGE 2 — Clump and threshold, then build the PLINK --score weight files.

Akbari's polygenic scores come from a TWO-STEP clumping procedure, and both steps
matter. From the Methods:

    "Initially, we clumped SNPs with PLINK using a P-value <10-3, r2<0.05, and a
     500 kb window. Then, we selected the SNP with the smallest P-value as the
     index SNP, removed SNPs with D' > 0.2 within 500 kb, and repeated until no
     SNP remained. Consequently, all remaining SNPs had P<0.001, and if two SNPs
     were within 500 kb, their r2 < 0.05 and D' < 0.2."

Step 1 is plink2 --clump. Step 2 is the recursive D' prune implemented below; it
is not cosmetic, removing 20-40% of the step-1 leads for these traits. r2 and D'
measure different things: two variants can be almost uncorrelated (low r2, so
step 1 keeps both) while still being in complete linkage (D' = 1) because one
allele combination never occurs. Those are the same haplotype signal counted
twice, which is what step 2 removes.

LD is measured in the 503 modern 1000 Genomes Europeans that ship inside the same
.pgen as the ancient individuals, so no external LD panel is needed. (503 unrelated
EUR is also the size of the LD reference conventionally used for European GWAS.)

The extended MHC is then dropped: its LD structure is long-range and atypical, so a
single clump there can otherwise dominate a score.

Two weightings are written, matching the two LMM statistics computed in Stage 5:
  beta  -- the GWAS effect size          -> gamma
  sign  -- sign(beta), magnitude discarded -> gamma_sign

Usage:  02_clump.py <tag>
Reads : $WORK_DIR/<tag>.harmonized.tsv, <tag>.clump_input.tsv, eur1kg.keep
Writes: <tag>.leadsnps.tsv, <tag>.score.beta, <tag>.score.sign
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

CLUMP_P1 = float(os.environ.get("CLUMP_P1", 1e-3))
CLUMP_R2 = float(os.environ.get("CLUMP_R2", 0.05))
CLUMP_KB = int(os.environ.get("CLUMP_KB", 500))
# Step 2 of the paper's procedure. Set CLUMP_DPRIME=0 to skip it and keep the
# one-step score.
CLUMP_DPRIME = float(os.environ.get("CLUMP_DPRIME", 0.2))

# Extended MHC, GRCh37 coordinates.
XMHC_CHROM, XMHC_START, XMHC_END = "6", 25_000_000, 34_000_000


def log(m):
    print(f"[02] {m}", flush=True)


def dprime_prune(lead, tag):
    """Step 2: repeatedly take the smallest-P SNP and drop everything within
    CLUMP_KB of it with |D'| above the threshold, until nothing is left to drop."""
    ids = WORK / f"_{tag}.dp.ids"
    pd.Series(lead["variant_id"]).to_csv(ids, index=False, header=False)
    out = WORK / f"_{tag}.dp"
    r = subprocess.run(
        [PLINK2, "--pfile", str(PFILE), "--keep", str(WORK / "eur1kg.keep"),
         "--extract", str(ids), "--r2-phased", "cols=+dprimeabs",
         "--ld-window-kb", str(CLUMP_KB),
         # r2 has already been capped at CLUMP_R2 by step 1; this step is about
         # D', so do not let the default r2 floor hide any pair.
         "--ld-window-r2", "0",
         "--ld-window", "99999",
         "--threads", THREADS, "--out", str(out)],
        capture_output=True, text=True)
    vcor = Path(str(out) + ".vcor")
    if not vcor.exists():
        log("plink2 --r2-phased produced no .vcor; skipping the D' step:")
        log((r.stderr or r.stdout)[-800:])
        ids.unlink(missing_ok=True)
        return lead

    ld = pd.read_csv(vcor, sep=r"\s+")
    id_a = [c for c in ld.columns if c.upper().endswith("ID_A")][0]
    id_b = [c for c in ld.columns if c.upper().endswith("ID_B")][0]
    dp = [c for c in ld.columns if "DPRIME" in c.upper()][0]
    ld = ld[ld[dp].abs() > CLUMP_DPRIME]
    log(f"pairs within {CLUMP_KB} kb with |D'| > {CLUMP_DPRIME}: {len(ld):,}")

    neighbours = {}
    for a, b in zip(ld[id_a], ld[id_b]):
        neighbours.setdefault(a, set()).add(b)
        neighbours.setdefault(b, set()).add(a)

    keep, dropped = [], set()
    for vid in lead.sort_values("P")["variant_id"]:      # smallest P first
        if vid in dropped:
            continue
        keep.append(vid)
        dropped |= neighbours.get(vid, set())

    for f in (vcor, ids, Path(str(out) + ".log")):
        f.unlink(missing_ok=True)
    return lead[lead["variant_id"].isin(set(keep))].copy()


def main():
    tag = sys.argv[1]
    harm = pd.read_csv(WORK / f"{tag}.harmonized.tsv", sep="\t", dtype={"CHR": str})

    out = WORK / f"{tag}.clump"
    cmd = [PLINK2, "--pfile", str(PFILE),
           "--keep", str(WORK / "eur1kg.keep"),
           "--clump", str(WORK / f"{tag}.clump_input.tsv"),
           "--clump-id-field", "ID", "--clump-p-field", "P",
           "--clump-p1", str(CLUMP_P1),
           "--clump-r2", str(CLUMP_R2),
           "--clump-kb", str(CLUMP_KB),
           "--threads", THREADS, "--out", str(out)]
    r = subprocess.run(cmd, capture_output=True, text=True)
    clumps = Path(str(out) + ".clumps")
    if not clumps.exists():
        log("plink2 --clump produced no .clumps file:")
        log(r.stderr[-2000:] or r.stdout[-2000:])
        sys.exit(1)

    lead_ids = set(pd.read_csv(clumps, sep=r"\s+")["ID"])
    log(f"clump lead SNPs (p1={CLUMP_P1}, r2={CLUMP_R2}, kb={CLUMP_KB}): {len(lead_ids):,}")

    lead = harm[harm["variant_id"].isin(lead_ids)].copy()
    in_mhc = ((lead["CHR"] == XMHC_CHROM)
              & lead["POS"].between(XMHC_START, XMHC_END))
    log(f"dropping {int(in_mhc.sum()):,} lead SNPs in the extended MHC")
    lead = lead[~in_mhc].copy()
    if lead.empty:
        log("ERROR: no lead SNPs survived. Is the GWAS underpowered at p1?")
        sys.exit(1)

    if CLUMP_DPRIME > 0:
        before = len(lead)
        lead = dprime_prune(lead, tag)
        log(f"D' step: {before:,} -> {len(lead):,} lead SNPs "
            f"({before - len(lead):,} removed, {1 - len(lead)/max(before,1):.1%})")

    lead["sign_beta"] = np.sign(lead["BETA"])
    log(f"final C+T score SNPs: {len(lead):,}")

    lead.to_csv(WORK / f"{tag}.leadsnps.tsv", sep="\t", index=False)
    # plink2 --score input: variant id, effect allele, weight
    lead[["variant_id", "A1", "BETA"]].to_csv(
        WORK / f"{tag}.score.beta", sep="\t", index=False)
    lead[["variant_id", "A1", "sign_beta"]].to_csv(
        WORK / f"{tag}.score.sign", sep="\t", index=False)
    log("WROTE score weight files (beta and sign)")

    for suffix in (".clumps", ".log"):
        Path(str(out) + suffix).unlink(missing_ok=True)


if __name__ == "__main__":
    main()
