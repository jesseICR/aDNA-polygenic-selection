"""STAGE 1 — Harmonize the GWAS against Akbari's high-quality ancient variant set.

Everything in this pipeline lives in GRCh37 (hg19): the Akbari release is GRCh37,
and the ReGPC Big Five summary statistics are too, so no liftover is needed and no
external reference panel has to be intersected.

Akbari's PLINK2 release names every variant CHROM_POS_REF_ALT. We rebuild that ID
from the GWAS's own chromosome, position and allele pair, trying BOTH allele
orders, and keep the SNPs whose ID appears in the analysis variant set built by
prepare_variants.py -- by default Akbari's FILTER == PASS variants, i.e. those
that passed imputation QC and also have MAF >= 1%. Because that set is a strict
subset of the released genotypes, membership in it also guarantees the variant is
present in the .pgen, so no genotype scan is required.

Strand-ambiguous SNPs (A/T, C/G) are dropped: their strand cannot be resolved from
alleles alone, and a silent flip would reverse the sign of the effect.

THE EFFECT ALLELE. Everything downstream -- the sign of gamma, the sign of r_s, the
direction reported in the figure -- rests on A1 being the allele BETA refers to.
`plink2 --score` keys on the allele column rather than on the release's REF/ALT
order, so the A1 carried through from the GWAS is what defines the direction, and a
GWAS that labels its columns the other way round would invert every result without
producing any error. For the worked example this is documented upstream: the ReGPC
readme states "A1: Effect allele", "A2: Noneffect allele", "BETA: linear effect of
A1", and "SNP: rsid (GRCh37/HG19)". Check the equivalent for your own GWAS before
trusting a sign. (Note that for ReGPC every A1 happens to equal the release's REF,
so the second allele order below never actually fires for these files.)

Usage:  01_harmonize.py <adapted_gwas.tsv> <tag>
Writes (into $WORK_DIR):
  <tag>.harmonized.tsv    ID CHR POS A1 A2 BETA SE P N variant_id
  <tag>.clump_input.tsv   ID P     (variant_id + P, for --clump in Stage 2)
"""
import os
import sys
from pathlib import Path

import pandas as pd

WORK = Path(os.environ["WORK_DIR"])
ANALYSIS_VARIANTS = WORK / "analysis_variants.txt"

AMBIGUOUS = {frozenset("AT"), frozenset("CG")}


def log(m):
    print(f"[01] {m}", flush=True)


def main():
    gwas_path, tag = sys.argv[1], sys.argv[2]
    WORK.mkdir(parents=True, exist_ok=True)

    g = pd.read_csv(gwas_path, sep="\t", dtype={"CHR": str})
    log(f"input GWAS SNPs: {len(g):,}")

    keep = [frozenset((a, b)) not in AMBIGUOUS for a, b in zip(g["A1"], g["A2"])]
    g = g[keep]
    log(f"after dropping strand-ambiguous (A/T, C/G): {len(g):,}")

    # The analysis variant set from prepare_variants.py: Akbari's QC-passed
    # variants, by default restricted to FILTER == PASS (MAF >= 1%).
    hq = set(l.strip() for l in open(ANALYSIS_VARIANTS) if l.strip())
    log(f"analysis variant set: {len(hq):,}")

    # Build the release's CHROM_POS_REF_ALT id in both allele orders and keep
    # whichever one the release actually stores.
    chrom, pos = g["CHR"].values, g["POS"].values
    a1, a2 = g["A1"].values, g["A2"].values
    id_12 = [f"{c}_{p}_{x}_{y}" for c, p, x, y in zip(chrom, pos, a1, a2)]
    id_21 = [f"{c}_{p}_{y}_{x}" for c, p, x, y in zip(chrom, pos, a1, a2)]
    g["variant_id"] = [i if i in hq else (j if j in hq else None)
                       for i, j in zip(id_12, id_21)]
    matched = int(g["variant_id"].notna().sum())
    rate = matched / max(len(g), 1)
    g = g[g["variant_id"].notna()].copy()
    log(f"after intersecting the analysis variant set: {len(g):,}")
    if g.empty:
        log("ERROR: none of your SNPs matched Akbari's variant set.")
        log("       The usual cause is a coordinate build mismatch -- this")
        log("       pipeline needs GRCh37 (hg19); lift over GRCh38 input first.")
        log("       Also check that CHR is '1'..'22' and alleles are ACGT.")
        sys.exit(1)
    if rate < 0.10:
        log(f"WARNING: only {rate:.1%} of SNPs matched. Expect ~60-70% for a")
        log("         GRCh37 genome-wide GWAS. Check the coordinate build.")

    # A GWAS can list the same variant twice (multi-allelic spillover); --clump and
    # --score both need unique ids, so keep the most significant record per variant.
    before = len(g)
    g = g.sort_values("P").drop_duplicates("variant_id", keep="first")
    if before != len(g):
        log(f"dropped {before - len(g):,} duplicate variant ids (kept lowest P)")

    cols = ["ID", "CHR", "POS", "A1", "A2", "BETA", "SE", "P", "N", "variant_id"]
    g[cols].to_csv(WORK / f"{tag}.harmonized.tsv", sep="\t", index=False)
    g[["variant_id", "P"]].rename(columns={"variant_id": "ID"}).to_csv(
        WORK / f"{tag}.clump_input.tsv", sep="\t", index=False)
    log(f"WROTE {tag}.harmonized.tsv ({len(g):,} SNPs)")


if __name__ == "__main__":
    main()
