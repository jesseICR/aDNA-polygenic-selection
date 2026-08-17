"""STAGE A — Split the released panel into its ancient and modern halves, and
attach a date to every ancient individual.

The Akbari PLINK2 release bundles two very different sample sets in one .pgen:

  * 15,836 ancient individuals   -- the time series the selection tests are run on
  *    503 modern 1000 Genomes Europeans -- 1KG sample ids, of the form HG#### / NA####

Those 503 do double duty later: they are the LD reference for clumping (Stage 2)
and the modern reference whose PGS mean/SD standardizes the ancient scores
(Stage 3). Keeping them inside the same file is what lets this pipeline run
without any external reference panel.

Dates come from Supplementary Table 1 of the paper ("Date mean in BP"), which is
distributed as a public supplementary spreadsheet. t = date_bp / -10000 puts the
LMM slope in units of "per 10,000 years, forward in time", matching Akbari.

Usage:  prepare_samples.py
Writes (into $WORK_DIR):
  ancient.keep   one ancient IID per line
  eur1kg.keep    one modern 1KG-EUR IID per line
  dates.tsv      IID  date_bp  t
"""
import os
import re
import sys
from pathlib import Path

import pandas as pd

WORK = Path(os.environ["WORK_DIR"])
PFILE = Path(os.environ["PFILE"])
STABLE1 = Path(os.environ["STABLE1_XLSX"])

# 1000 Genomes sample ids are HG#### or NA####; every ancient id looks different.
MODERN_ID = re.compile(r"^(HG|NA)[0-9]")
DATE_SHEET_HINT = "STable1"
# The published header is "Date mean in BP in years before 1950 CE"; match on the
# stable prefix so a cosmetic rewording of the suffix does not break the pipeline.
DATE_COLUMN = "date mean in bp"


def log(m):
    print(f"[A] {m}", flush=True)


def load_dates():
    """Read 'Date mean in BP' per individual out of Supplementary Table 1."""
    xl = pd.ExcelFile(STABLE1)
    sheet = next((s for s in xl.sheet_names if DATE_SHEET_HINT in s), xl.sheet_names[0])
    # Row 1 is a merged banner title; the real header sits on row 2.
    df = pd.read_excel(xl, sheet, header=1)
    id_col = df.columns[0]
    date_col = next((c for c in df.columns
                     if str(c).strip().lower().startswith(DATE_COLUMN)), None)
    if date_col is None:
        log(f"ERROR: no '{DATE_COLUMN}' column in sheet {sheet!r}")
        log(f"       columns: {list(df.columns)[:20]}")
        sys.exit(1)
    log(f"dates from sheet {sheet!r}, column {date_col!r}")
    out = df[[id_col, date_col]].copy()
    out.columns = ["IID", "date_bp"]
    out["IID"] = out["IID"].astype(str).str.strip()
    out["date_bp"] = pd.to_numeric(out["date_bp"], errors="coerce")
    return out.dropna(subset=["date_bp"]).drop_duplicates("IID")


def main():
    WORK.mkdir(parents=True, exist_ok=True)

    psam = pd.read_csv(str(PFILE) + ".psam", sep="\t")
    ids = psam[psam.columns[0]].astype(str).str.lstrip("#")
    modern = ids[ids.str.match(MODERN_ID)]
    ancient = ids[~ids.str.match(MODERN_ID)]
    log(f"panel: {len(ancient):,} ancient + {len(modern):,} modern 1KG-EUR individuals")

    ancient.to_frame("IID").to_csv(WORK / "ancient.keep", sep="\t",
                                   index=False, header=False)
    modern.to_frame("IID").to_csv(WORK / "eur1kg.keep", sep="\t",
                                  index=False, header=False)

    dates = load_dates()
    dd = pd.DataFrame({"IID": ancient.values})
    dd = dd.merge(dates, on="IID", how="left").dropna(subset=["date_bp"])
    dd["t"] = dd["date_bp"].astype(float) / -10000.0
    dd.to_csv(WORK / "dates.tsv", sep="\t", index=False)

    missing = len(ancient) - len(dd)
    log(f"WROTE dates.tsv for {len(dd):,} ancient individuals"
        + (f" ({missing:,} had no date and are excluded)" if missing else ""))


if __name__ == "__main__":
    main()
