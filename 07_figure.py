"""STAGE 7 — The composite figure: one polygenic-score trajectory panel per trait,
above a caption that states the verdict.

Each panel shows, for one trait:
  * black line   mean polygenic score through time, Gaussian-kernel smoothed
                 (grey band = 95% CI of that mean)
  * red line     the LMM fit whose slope is gamma, i.e. the selection test itself
  * three points mean PGS in the three ancestries that make up West Eurasia --
                 Western hunter-gatherers, early European farmers, steppe
                 pastoralists -- placed at their mean date, with 95% CIs.
                 These are the ancestry structure the LMM has to correct for.

Panels are grouped by verdict: traits with significant directional selection on the
top row, the rest beneath, so the layout itself carries the result. The three
statistics are printed above each panel, which is why there is no summary table --
it would only restate them.

Usage:  07_figure.py <out.png> <tag> [<tag> ...]
Reads : $OUTPUT_DIR/<tag>.selection_stats.tsv, $WORK_DIR/<tag>.pgs.tsv,
        $WORK_DIR/dates.tsv, $ANCESTRY_TSV
"""
import math
import os
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.gridspec import GridSpec
from matplotlib.ticker import FuncFormatter

WORK = Path(os.environ["WORK_DIR"])
OUT = Path(os.environ["OUTPUT_DIR"])
ANCESTRY = Path(os.environ["ANCESTRY_TSV"])

# Which P value to report. The paper folds the sign-flip inflation correction into
# its standard error, so its published P is the CORRECTED one -- verified against
# Supplementary Table 5, where our se*sqrt(lambda) matches its gamma_se to 0.6%
# while our raw se is 35% smaller. "corrected" is therefore the comparable
# convention and the default; "raw" reports the uncorrected Wald test.
P_CONVENTION = os.environ.get("P_CONVENTION", "corrected")
P_COL = "p" if P_CONVENTION == "raw" else "p_corrected"
SE_COL = "se" if P_CONVENTION == "raw" else "se_corrected"
# Significance threshold. "bonferroni" corrects for the number of TRAITS tested
# here, mirroring the paper (0.05/563 for its 563 GWAS) rather than importing its
# threshold wholesale. It deliberately does not also divide by the three tests:
# they are used as a conjunction -- a trait counts only if all three pass -- and
# they are strongly correlated with each other, so correcting across them too
# would be conservative twice over.
ALPHA_MODE = os.environ.get("ALPHA_MODE", "bonferroni")
ALPHA_RAW = float(os.environ.get("ALPHA", 0.05))
PURITY = float(os.environ.get("ANCESTRY_PURITY", 0.90))
MAX_BP = int(os.environ.get("MAX_BP", 14000))
PLOT_BP = int(os.environ.get("PLOT_BP", 10000))
BANDWIDTH = float(os.environ.get("SMOOTH_BW", 600))

GROUPS = {"WHG": ("Western hunter-gatherers", "WHG", "#2E8B57"),
          "EEF": ("early European farmers", "EEF", "#E8820E"),
          "STEPPE": ("steppe pastoralists", "STEPPE", "#CE7EA0")}

# The trait name is set at the axis-label size and unbolded; the three statistics
# above each panel are the thing worth reading, so they are the larger element.
FS_AXLAB, FS_TICK = 13.5, 12
FS_NAME = FS_AXLAB
FS_STAT = 14.4
FS_CAP, FS_TITLE = 16, 21

# Arial where it exists; Liberation Sans and Nimbus Sans are metric-compatible
# clones, so the figure is identical on a machine without Arial installed.
SANS = ["Arial", "Helvetica", "Liberation Sans", "Nimbus Sans", "DejaVu Sans"]
plt.rcParams.update({
    "font.family": "sans-serif", "font.sans-serif": SANS,
    "mathtext.fontset": "custom",
    "mathtext.rm": "sans", "mathtext.it": "sans:italic", "mathtext.bf": "sans:bold",
    "mathtext.cal": "sans", "mathtext.sf": "sans", "mathtext.tt": "monospace",
    "axes.linewidth": 0.9, "xtick.labelsize": FS_TICK, "ytick.labelsize": FS_TICK,
    "axes.labelsize": FS_AXLAB,
})
SYM = {"gamma": r"\gamma", "gamma_sign": r"\gamma_{\mathrm{sign}}", "r_s": r"r_{s}"}

# Baseline of the first statistic, and the uniform line step used for the title
# and all three statistics, in axes fractions.
STAT_TOP, STAT_STEP = 1.205, 0.093

MARGIN_L, MARGIN_R = 0.070, 0.958
WSPACE = 0.235
PAN_TOP, PAN_H = 0.878, 0.150
V_GAP = 0.78 * PAN_H


def log(m):
    print(f"[07] {m}", flush=True)


def gauss_smooth(x, y, grid, bw, min_n=30):
    """Kernel-weighted mean of y over x, with a normal-approximation CI."""
    mean = np.full(len(grid), np.nan)
    lo, hi = mean.copy(), mean.copy()
    for i, g in enumerate(grid):
        d = x - g
        if int((np.abs(d) < 2 * bw).sum()) < min_n:
            continue
        wts = np.exp(-0.5 * (d / bw) ** 2)
        sw = wts.sum()
        mu = float(np.sum(wts * y) / sw)
        n_eff = sw ** 2 / np.sum(wts ** 2)
        var = float(np.sum(wts * (y - mu) ** 2) / sw)
        se = math.sqrt(var / max(n_eff, 1.0))
        mean[i], lo[i], hi[i] = mu, mu - 1.96 * se, mu + 1.96 * se
    return mean, lo, hi


def longest_run(mask):
    """Longest contiguous True run — keeps the smoothed line from jumping gaps."""
    best_start = best_end = start = run = best = 0
    for i, v in enumerate(list(mask) + [False]):
        if v:
            if run == 0:
                start = i
            run += 1
        else:
            if run > best:
                best, best_start, best_end = run, start, i
            run = 0
    return slice(best_start, best_end)


def fmt_p(p):
    # P can be NaN (LDSC printed NA, or lambda came back NaN) or underflow to
    # exactly 0. Neither should crash the last stage after all the compute.
    if not (p > 0):
        return "n/a" if not (p == 0) else r"<10^{-300}"
    if p >= 0.0095:
        return f"{p:.2g}"
    e = int(math.floor(math.log10(p)))
    return rf"{p / 10 ** e:.1f}\times10^{{{e}}}"


def read_stats(tag):
    d = pd.read_csv(OUT / f"{tag}.selection_stats.tsv", sep="\t").set_index("statistic")
    # Present the chosen convention under a single name, so every downstream
    # read of "p" means the same thing.
    if P_COL in d.columns:
        d["p"] = d[P_COL]
    # Keep the printed error bar consistent with the P value beside it.
    if SE_COL in d.columns:
        d["se"] = d[SE_COL]
    return d


def pretty(tag):
    return tag.replace("_", " ").strip().title()


def _join(names):
    """'a', 'a and b', 'a, b and c'."""
    if len(names) == 1:
        return names[0]
    return ", ".join(names[:-1]) + " and " + names[-1]


def draw_panel(ax, tag, title, ancestry):
    pgs = pd.read_csv(WORK / f"{tag}.pgs.tsv", sep="\t").set_index("IID")["pgs_beta"]
    dates = pd.read_csv(WORK / "dates.tsv", sep="\t").set_index("IID")["date_bp"]
    df = pd.concat([pgs, dates], axis=1).dropna()
    df = df[df["date_bp"].between(0, MAX_BP)]
    x = df["date_bp"].to_numpy(float)
    y = df["pgs_beta"].to_numpy(float)

    grid = np.linspace(max(x.min(), 100), min(x.max(), MAX_BP - 1000), 240)
    mu, lo, hi = gauss_smooth(x, y, grid, bw=BANDWIDTH)
    seg = longest_run(~np.isnan(mu))
    ax.fill_between(grid[seg], lo[seg], hi[seg], color="0.88", alpha=0.75, lw=0, zorder=1)
    ax.plot(grid[seg], mu[seg], color="black", lw=1.44, zorder=3)

    # The LMM fit: slope gamma per 10,000 years, drawn through the sample means.
    stats = read_stats(tag)
    gamma = float(stats.loc["gamma", "estimate"])
    span = np.array([grid.min(), grid.max()])
    ax.plot(span, y.mean() - (gamma / 10000.0) * (span - x.mean()),
            color="#D62728", lw=1.4, zorder=4)

    for col, (_, _, colour) in GROUPS.items():
        ids = ancestry.index[ancestry[col] > PURITY]
        sub = df[df.index.isin(ids)]
        if len(sub) < 3:
            continue
        ci = 1.96 * sub["pgs_beta"].std(ddof=1) / math.sqrt(len(sub))
        # Bar and marker are drawn separately so the bar sits *behind* an opaque
        # dot: the whisker is then visible only above and below the marker,
        # never crossing it. Doing this in one errorbar() call cannot work --
        # alpha would apply to the marker too and let the line show through.
        mx, my = sub["date_bp"].mean(), sub["pgs_beta"].mean()
        ax.errorbar(mx, my, yerr=ci, fmt="none", ecolor=colour,
                    elinewidth=1.6, alpha=0.8, capsize=0, zorder=5)
        # alpha=1 explicitly: the marker must be fully opaque to occlude the bar.
        ax.plot(mx, my, "o", color=colour, ms=10, mec="k", mew=1.2,
                alpha=1.0, zorder=6)

    ax.set_xlim(PLOT_BP + 300, -250)
    ax.set_xticks(list(range(PLOT_BP, -1, -2000)))
    ax.xaxis.set_major_formatter(FuncFormatter(lambda v, _: f"{int(v):,}"))
    ax.tick_params(direction="out", length=4, width=0.9)
    ax.spines[["top", "right"]].set_visible(False)
    ax.set_xlabel("Time before present (years)")
    ax.set_ylabel("Polygenic score")

    # Title and the three statistics are set on one evenly spaced ladder: the
    # title is simply the topmost line, one STAT_STEP above the first statistic.
    ax.text(0.5, STAT_TOP + STAT_STEP, title, transform=ax.transAxes,
            ha="center", va="bottom", fontsize=FS_NAME)
    for k, stat in enumerate(("gamma", "gamma_sign", "r_s")):
        if stat not in stats.index:
            continue
        est = float(stats.loc[stat, "estimate"])
        se = stats.loc[stat, "se"] if "se" in stats.columns else np.nan
        se_txt = "" if pd.isna(se) else rf" \pm {float(se):.2f}"
        p = float(stats.loc[stat, "p"])
        ax.text(0.5, STAT_TOP - STAT_STEP * k,
                rf"${SYM[stat]} = {est:+.2f}{se_txt}\ \ (P = {fmt_p(p)})$",
                transform=ax.transAxes, ha="center", va="bottom", fontsize=FS_STAT)


ALPHA = ALPHA_RAW   # replaced in main() once the trait count is known


def verdict_for(stats):
    """Summarise the three tests. 'All 3 agree' requires all three to be
    significant AND gamma and r_s to point the same way -- a significant r_s of
    the opposite sign is evidence against a coherent signal, not for one."""
    g = float(stats.loc["gamma", "estimate"])
    gp = float(stats.loc["gamma", "p"])
    gsp = float(stats.loc["gamma_sign", "p"])
    has_rs = "r_s" in stats.index
    rs = float(stats.loc["r_s", "estimate"]) if has_rs else np.nan
    rsp = float(stats.loc["r_s", "p"]) if has_rs else np.nan
    arrow = r"$\uparrow$" if g > 0 else r"$\downarrow$"

    if gp >= ALPHA:
        return "No signal", "#F6F6F4", False
    lmm = (r"$\gamma$, $\gamma_{\mathrm{sign}}$" if gsp < ALPHA
           else r"$\gamma$ only, $\gamma_{\mathrm{sign}}$ n.s.")
    if has_rs and rsp < ALPHA:
        if np.sign(rs) == np.sign(g):
            return (f"Significant {arrow} selection — all 3 tests agree"
                    if gsp < ALPHA else
                    f"Significant {arrow} selection ({lmm}); $r_{{s}}$ agrees"), "#E9F3EC", True
        return (f"Significant {arrow} ({lmm}); $r_{{s}}$ significant but "
                f"OPPOSITE in sign"), "#FDF3E7", True
    return f"Significant {arrow} selection ({lmm}); $r_{{s}}$ n.s.", "#E9F3EC", True


def wrap(fig, text, fontsize, target_frac):
    fig.canvas.draw()
    renderer = fig.canvas.get_renderer()
    target = target_frac * fig.bbox.width
    lines, cur = [], ""
    for word in text.split(" "):
        trial = word if not cur else f"{cur} {word}"
        probe = fig.text(0, 0, trial, fontsize=fontsize)
        width = probe.get_window_extent(renderer).width
        probe.remove()
        if cur and width > target:
            lines.append(cur)
            cur = word
        else:
            cur = trial
    if cur:
        lines.append(cur)
    return lines


def main():
    out_png = Path(sys.argv[1])
    tags = sys.argv[2:]
    if not tags:
        log("ERROR: no trait tags given")
        sys.exit(1)

    global ALPHA
    if ALPHA_MODE == "bonferroni":
        ALPHA = ALPHA_RAW / len(tags)
    log(f"reporting {P_CONVENTION} P values; significance threshold "
        f"{ALPHA:.3g} ({ALPHA_MODE})")

    ancestry = pd.read_csv(ANCESTRY, sep="\t")
    id_col = ancestry.columns[0]
    ancestry = ancestry.rename(columns={id_col: "IID"}).set_index("IID")

    # Group by verdict, then order by significance within each group.
    entries = []
    for tag in tags:
        s = read_stats(tag)
        text, colour, sig = verdict_for(s)
        entries.append(dict(tag=tag, title=pretty(tag), stats=s,
                            verdict=text, colour=colour, sig=sig,
                            p=float(s.loc["gamma", "p"])))
    entries.sort(key=lambda e: (not e["sig"], e["p"]))
    sig_group = [e for e in entries if e["sig"]]
    null_group = [e for e in entries if not e["sig"]]

    # Lay each verdict group out as its own block of centred rows, at most 3
    # panels wide. Rows within a block are balanced rather than greedily filled,
    # so four traits go 2+2 instead of leaving an orphan at 3+1.
    rows = []
    for group in (sig_group, null_group):
        if not group:
            continue
        n_group_rows = math.ceil(len(group) / 3)
        per_row = math.ceil(len(group) / n_group_rows)
        for i in range(0, len(group), per_row):
            rows.append(group[i:i + per_row])
    n_rows = len(rows)

    # Panels are drawn at a constant physical height, so the figure grows with the
    # number of rows. Overshooting is safe -- trailing whitespace is cropped at the
    # end -- whereas undershooting pushes the caption off the bottom of the canvas.
    fig_h = 5.6 + 4.1 * n_rows
    fig = plt.figure(figsize=(16.8, fig_h))
    fig.suptitle("Tests of Polygenic Selection in Western Eurasia",
                 fontsize=FS_TITLE, fontweight="bold", y=1 - 0.55 / fig_h)

    span = MARGIN_R - MARGIN_L
    pan_w = span / (3 + 2 * WSPACE)          # one panel, on a 3-across pitch
    top = PAN_TOP
    pan_h = PAN_H * (15.6 / fig_h)           # keep panels a constant physical height
    gap = 0.78 * pan_h
    for row in rows:
        k = len(row)
        width = pan_w * (k + (k - 1) * WSPACE)
        left = MARGIN_L + (span - width) / 2
        gs = GridSpec(1, k, figure=fig, wspace=WSPACE,
                      left=left, right=left + width, top=top, bottom=top - pan_h)
        for i, e in enumerate(row):
            draw_panel(fig.add_subplot(gs[0, i]), e["tag"], e["title"], ancestry)
        top -= pan_h + gap
    panels_bottom = top + gap

    # No verdict table: it only restated the three statistics already printed
    # above each panel. The conclusion goes in the caption instead.
    def _verdict_sentence():
        allthree = [e["title"] for e in entries
                    if all(float(e["stats"].loc[s, "p"]) < ALPHA
                           for s in ("gamma", "gamma_sign", "r_s")
                           if s in e["stats"].index)
                    and e["sig"]]
        some = [e["title"] for e in entries if e["sig"] and e["title"] not in allthree]
        bits = []
        if allthree:
            verb = "is" if len(allthree) == 1 else "are"
            bits.append(f"All three tests agree for {_join(allthree)}, which {verb} "
                        f"therefore the only trait" + ("" if len(allthree) == 1 else "s")
                        + " showing directional selection here.")
        if some:
            bits.append(f"{_join(some)} reach{'es' if len(some) == 1 else ''} "
                        r"significance on $\gamma$ but not on all three tests.")
        if not allthree and not some:
            bits.append("No trait reaches significance on any of the three tests.")
        return " ".join(bits)

    caption = (
        r"Tests of polygenic selection — $\gamma$, $\gamma_{\mathrm{sign}}$ and $r_{s}$ — "
        r"following Akbari et al. (2026), applied to " + f"{len(entries)} " +
        r"traits. The mean polygenic score of West Eurasian individuals over " +
        f"{PLOT_BP:,}" + r" years is the solid black line (95% CI in grey); the red line "
        r"is the linear mixed-model regression (slope $\gamma$), adjusted for population "
        r"structure. Circles are the mean score in Western hunter–gatherers (green), "
        r"early European farmers (orange) and steppe pastoralists (pink), plotted at "
        r"their mean date; error bars are 95% CIs. " + _verdict_sentence() +
        rf" All $P$ values are two-sided and evaluated against a Bonferroni-corrected "
        rf"threshold of $P < {fmt_p(ALPHA)}$."
    )
    line_h = 0.0197 * (15.6 / fig_h)
    y = panels_bottom - 0.075
    for ln in wrap(fig, caption, FS_CAP, span - 0.006):
        fig.text(MARGIN_L, y, ln, ha="left", va="top", fontsize=FS_CAP)
        y -= line_h
    y -= 0.004
    for src in (SOURCE_GWAS, SOURCE_ADNA):
        for ln in wrap(fig, src, FS_CAP - 1.5, span - 0.030):
            fig.text(MARGIN_L, y, ln, ha="left", va="top", fontsize=FS_CAP - 1.5,
                     color="#333333", style="italic")
            y -= line_h * 0.92

    out_png.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(out_png, dpi=170, facecolor="white")

    # Trim the unused whitespace the dynamic layout leaves at the bottom.
    from PIL import Image
    im = Image.open(out_png)
    arr = np.asarray(im.convert("L"))
    last = int(np.where((arr < 250).any(axis=1))[0].max())
    pad = int(round(0.045 * arr.shape[0]))
    im.crop((0, 0, im.width, min(im.height, last + 1 + pad))).save(out_png)
    log(f"WROTE {out_png}")


SOURCE_GWAS = os.environ.get(
    "CITE_GWAS",
    "GWAS summary statistics: Schwaba T., Clapp Sullivan M.L., Akingbuwa W.A. et al. "
    "(2025), PMC12139836.    Data archive: osf.io/hgnsm")
SOURCE_ADNA = (
    "Ancient DNA and per-SNP selection coefficients: Akbari A., Reich D. Ancient DNA "
    "reveals pervasive directional selection across West Eurasia. Harvard Dataverse "
    "(2024), doi:10.7910/DVN/7RVV9N")

if __name__ == "__main__":
    main()
