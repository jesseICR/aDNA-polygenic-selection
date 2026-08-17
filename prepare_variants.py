"""STAGE B — Derive the analysis variant set from Akbari's release.

Two variant lists ship with the release, and the difference between them is an
allele-frequency threshold, not a quality tier:

  HighQualityVariants.tsv            9,739,624   every variant that passed
                                                 imputation QC
  ...of which FILTER == PASS         8,804,884   the above, and MAF >= 1%
  ...FILTER == "WARNING:MAF<0.01"      934,740   the above, but MAF < 1%

The FILTER column lives in the selection summary statistics rather than in
HighQualityVariants.tsv, so this stage joins the two and writes the id list the
rest of the pipeline extracts against.

DEFAULT IS FILTER == PASS, AND THIS IS A DELIBERATE DEPARTURE FROM THE PAPER.
Be clear about which is which:

  * The paper used all 9,739,624. FILTER is a warning flag, not an exclusion --
    the file's own header defines it as "Status, warning, and error messages
    associated with the variant", the WARNING rows still carry complete
    S/SE/P_X/POSTERIOR/FDR, and the Dataverse readme states that all 9,739,624
    "passed quality control and were used in Akbari et al. (2026)". Their QC
    frequency criterion was MAF > 0.002 in 1000 Genomes, not 1%.

  * We default to PASS anyway, because rare variants are where ancient-DNA
    imputation is least reliable and a beta-weighted polygenic score is exactly
    where a handful of noisy large effects do the most damage.

Set MAF_FILTER=0 to reproduce the paper's variant set instead. The choice also
changes the GRM: pruning within PASS yields ~67,700 independent SNPs against
~117,000 across the full set.

TWO LISTS ARE WRITTEN, because the two uses pull in opposite directions:

  analysis_variants.txt   the scores (Stages 1-3). Honours MAF_FILTER. A
                          beta-weighted polygenic score is where a few noisy
                          rare variants do the most damage, so trimming helps.

  grm_variants.txt        the relationship matrix (Stage 4). ALWAYS the full
                          9,739,624. The GRM only has to capture relatedness and
                          population structure, where more markers is strictly
                          better and rare variants are especially informative
                          about fine-scale structure. It is also what recovers
                          the paper's ~112,683 pruned SNPs: pruning within the
                          MAF >= 1% subset instead yields only ~69,200.

Set GRM_VARIANT_SET=analysis to point the GRM at the filtered list as well.

Usage:  prepare_variants.py
Writes: $WORK_DIR/analysis_variants.txt, $WORK_DIR/grm_variants.txt
"""
import gzip
import os
import sys
from pathlib import Path

WORK = Path(os.environ["WORK_DIR"])
HQ_VARIANTS = Path(os.environ["HQ_VARIANTS"])
SELECTION_STATS = Path(os.environ["SELECTION_STATS"])
MAF_FILTER = os.environ.get("MAF_FILTER", "1") not in ("0", "false", "no")


def log(m):
    print(f"[B] {m}", flush=True)


def hq_ids():
    """Every id in HighQualityVariants.tsv."""
    with open(HQ_VARIANTS) as fh:
        col = fh.readline().rstrip("\n").split("\t").index("ID")
        return [line.split("\t")[col].strip() for line in fh]


def write_list(path, ids):
    tmp = path.with_suffix(".tmp")
    tmp.write_text("\n".join(ids) + "\n")
    os.replace(tmp, path)


def build_analysis_set():
    out = WORK / "analysis_variants.txt"
    stamp = WORK / "analysis_variants.setting"
    want = f"MAF_FILTER={int(MAF_FILTER)}"
    # Record which setting produced the cached list, so flipping MAF_FILTER
    # rebuilds it rather than silently reusing the other one.
    if out.exists() and stamp.exists() and stamp.read_text().strip() == want:
        log(f"[skip] {out.name} already exists for {want} "
            f"({sum(1 for _ in open(out)):,} variants)")
        return

    if not MAF_FILTER:
        log("MAF_FILTER=0 — using every high-quality variant")
        ids = []
        with open(HQ_VARIANTS) as fh:
            header = fh.readline().rstrip("\n").split("\t")
            col = header.index("ID")
            ids = [line.split("\t")[col] for line in fh]
        kept, total = len(ids), len(ids)
    else:
        log("selecting FILTER == PASS (MAF >= 1%) from the selection statistics ...")
        ids, total = [], 0
        with gzip.open(SELECTION_STATS, "rt") as fh:
            header = None
            for line in fh:
                if line.startswith("##"):
                    continue
                fields = line.rstrip("\n").split("\t")
                if header is None:
                    header = fields
                    try:
                        i_id = header.index("ID")
                        i_filter = header.index("FILTER")
                    except ValueError:
                        log("ERROR: the selection statistics have no ID/FILTER column")
                        sys.exit(1)
                    continue
                total += 1
                if fields[i_filter] == "PASS":
                    ids.append(fields[i_id])
        kept = len(ids)

    if not kept:
        log("ERROR: no variants selected")
        sys.exit(1)

    write_list(out, ids)
    stamp.write_text(want + "\n")
    log(f"WROTE analysis_variants.txt: {kept:,} of {total:,} variants "
        f"({kept / total:.1%})")


def build_grm_set():
    """The GRM's own list, guarded separately from the analysis set: the two are
    built from different rules and a cached copy of one says nothing about the
    other."""
    grm_out = WORK / "grm_variants.txt"
    use_analysis = os.environ.get("GRM_VARIANT_SET", "all") == "analysis"
    if use_analysis:
        ids = [l.strip() for l in open(WORK / "analysis_variants.txt") if l.strip()]
        note = "same as the analysis set"
    else:
        ids = hq_ids()
        note = "all high-quality variants"
    if grm_out.exists() and sum(1 for _ in open(grm_out)) == len(ids):
        log(f"[skip] grm_variants.txt already exists ({len(ids):,} variants)")
        return
    write_list(grm_out, ids)
    log(f"WROTE grm_variants.txt: {len(ids):,} variants ({note})")


def main():
    WORK.mkdir(parents=True, exist_ok=True)
    build_analysis_set()
    build_grm_set()


if __name__ == "__main__":
    main()
