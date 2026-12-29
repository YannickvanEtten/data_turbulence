"""
quantile/note_seasonal.py -- the seasonal section of the quantile note (local).

From cat_outputs/quantile/box_share_ensemble_audit.npz (job 1275459):
  * per calendar month and year: the mean of pi_t; trend and relative change per
    month (as eq. 5-6), OLS Fieller 95 % intervals (as Prosser and the first note);
  * per season (Prosser's convention, as full_trend_check.py: DJF(Y) = Jan + Feb +
    Dec of the SAME year Y) and year: the mean of pi_t and its quantiles within the
    season; trend and relative change.

    python quantile/note_seasonal.py [--period extended]   (extended: outputs get _1979-2025;
                                                            decades = first/last ten years of the data)
Output (cat_outputs/quantile/note/):
    fig_note_seasonal_cycle_moderate.pdf/.png   panel a: cycle, first vs last decade;
                                                panel b: change per calendar month
    note_seasonal_numbers.txt                   every number for the text
"""
from __future__ import annotations

import argparse
import importlib.util
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt                                  # noqa: E402
import numpy as np                                               # noqa: E402

HERE = Path(__file__).resolve().parent
spec = importlib.util.spec_from_file_location("qd", HERE / "quantile_deciles.py")
qd = importlib.util.module_from_spec(spec)
spec.loader.exec_module(qd)
sys.path.insert(0, str(HERE))
from pw_fieller import trend                                     # noqa: E402

WIDTH = 140 / 25.4
MONTHS = ["J", "F", "M", "A", "M", "J", "J", "A", "S", "O", "N", "D"]
SEASONS = {"DJF": (12, 1, 2), "MAM": (3, 4, 5), "JJA": (6, 7, 8), "SON": (9, 10, 11)}
PROSSER_MOG = {"DJF": 37, "MAM": 57, "JJA": 31, "SON": 31}      # Table 1, MOG (RESULT_full_trend_42yr.md)
NAMES = {"light": "LOG", "light_to_moderate": "LMOG", "moderate": "MOG",
         "moderate_to_severe": "MSOG", "severe": "SOG"}
plt.rcParams.update({"font.size": 7.5, "axes.titlesize": 8, "axes.labelsize": 7.5,
                     "xtick.labelsize": 7, "ytick.labelsize": 7,
                     "axes.edgecolor": qd.INK2, "xtick.color": qd.INK2, "ytick.color": qd.INK2,
                     "axes.labelcolor": qd.INK2, "font.family": "DejaVu Sans", "pdf.fonttype": 42})


def tidy(ax):
    ax.grid(axis="y", color=qd.GRID, lw=0.6)
    ax.set_axisbelow(True)
    for sp in ("top", "right"):
        ax.spines[sp].set_visible(False)


def main() -> int:
    ap = argparse.ArgumentParser()
    qd.add_period_arg(ap)
    args = ap.parse_args()
    z, P = qd.load(args.period)
    suf = P.suffix
    EARLY, LATE = P.windows(10)          # (1979, 1988), (2011, 2020) for the replication period
    t = z["time"].astype("datetime64[ns]")
    yr = t.astype("datetime64[Y]").astype(int) + 1970
    mo = t.astype("datetime64[M]").astype(int) % 12 + 1
    years = np.unique(yr)
    x = years.astype(float)
    sevs = [str(s) for s in z["severities"]]
    out = qd.OUT_ROOT / "note"
    out.mkdir(exist_ok=True)
    L = [f"period {P.label} ({P.n} years), decades {EARLY} and {LATE}"] if suf else []

    # ------------------------------------------------ per calendar month
    month_fits, cyc = {}, {}
    for s in sevs:
        pi = z["pi"][sevs.index(s)]
        M = np.array([[pi[(yr == y) & (mo == m)].mean() for m in range(1, 13)] for y in years])
        month_fits[s] = [trend(x, M[:, m], pw=False) for m in range(12)]
        e = M[(years >= EARLY[0]) & (years <= EARLY[1])].mean(0)
        l = M[(years >= LATE[0]) & (years <= LATE[1])].mean(0)
        cyc[s] = (e, l)
        L.append(f"{NAMES[s]} per month, Delta (OLS Fieller):")
        for m, f in enumerate(month_fits[s]):
            L.append(f"   {m+1:2d}  {e[m]*100:.3f} -> {l[m]*100:.3f} % (decade means)  "
                     f"Delta {f['delta']:+.1%} [{f['lo_ols']:+.1%}, {f['hi_ols']:+.1%}]  t {f['t_ols']:.2f}")
        L.append(f"   calmest/busiest decade-mean month: {e.min()/e.max():.2f} -> {l.min()/l.max():.2f}; "
                 f"calmest month {e.argmin()+1} -> {l.argmin()+1}, busiest {e.argmax()+1} -> {l.argmax()+1}")

    # ------------------------------------------------ per season (Prosser's convention)
    TH = [0.1, 0.5, 0.9]
    for s in sevs:
        pi = z["pi"][sevs.index(s)]
        L.append(f"{NAMES[s]} per season (DJF = Jan+Feb+Dec of the same year):")
        for name, ms in SEASONS.items():
            sel = np.isin(mo, ms)
            m = np.array([pi[sel & (yr == y)].mean() for y in years])
            q = np.array([np.quantile(pi[sel & (yr == y)], TH, method="hazen") for y in years])
            fm = trend(x, m, pw=False)
            fq = [trend(x, q[:, k], pw=False) for k in range(len(TH))]
            r10 = trend(x, np.log(q[:, 0] / m), pw=False)
            extra = f"  Prosser {PROSSER_MOG[name]:+d}%" if s == "moderate" else ""
            L.append(f"   {name}: mean {fm['delta']:+.1%} [{fm['lo_ols']:+.1%}, {fm['hi_ols']:+.1%}]{extra} | "
                     + "  ".join(f"q{th:g} {f['delta']:+.0%}" for th, f in zip(TH, fq))
                     + f" | t(log q0.1/mean) {r10['t_ols']:+.1f}")
    (out / f"note_seasonal_numbers{suf}.txt").write_text("\n".join(L) + "\n")
    print("\n".join(L))

    # ------------------------------------------------ figure (MOG)
    s = "moderate"
    e, l = cyc[s]
    fits = month_fits[s]
    pi = z["pi"][sevs.index(s)]
    ann = trend(x, np.array([pi[yr == y].mean() for y in years]), pw=False)
    mm = np.arange(1, 13)
    fig, (a1, a2) = plt.subplots(1, 2, figsize=(WIDTH, 0.42 * WIDTH))
    a1.plot(mm, e * 100, "-o", color=qd.INK2, lw=1.6, ms=3.2, mec="white", mew=0.5)
    a1.plot(mm, l * 100, "-o", color=qd.C_DEC, lw=1.6, ms=3.2, mec="white", mew=0.5)
    a1.text(4.5, e[3:5].mean() * 100 - 0.08, f"{EARLY[0]}–{EARLY[1]}", ha="center", va="top",
            color=qd.INK2, fontsize=7)
    a1.text(9, l[8] * 100 + 0.1, f"{LATE[0]}–{LATE[1]}", ha="right", va="bottom",
            color=qd.C_DEC, fontsize=7)
    a1.set_ylim(bottom=0)
    a1.set_ylabel("share of box (%)")
    a1.set_title("a  Seasonal cycle", loc="left", color=qd.INK)

    d = np.array([f["delta"] for f in fits]) * 100
    lo = np.array([f["lo_ols"] for f in fits]) * 100
    hi = np.array([f["hi_ols"] for f in fits]) * 100
    a2.axhspan(ann["lo_ols"] * 100, ann["hi_ols"] * 100, color=qd.C_MEAN, alpha=0.13, lw=0, zorder=1)
    a2.axhline(ann["delta"] * 100, color=qd.C_MEAN, lw=1.6, zorder=2)
    a2.axhline(0, color=qd.INK2, lw=0.6, zorder=2)
    a2.vlines(mm, lo, hi, color=qd.C_DEC, lw=1.0, alpha=0.55, zorder=3)
    a2.plot(mm, d, "o", ms=3.6, color=qd.C_DEC, mec="white", mew=0.5, zorder=4)
    a2.text(12.6, ann["delta"] * 100, "year", va="center", ha="left", fontsize=7, color=qd.INK,
            clip_on=False)
    a2.set_ylabel(f"change {P.label} (%)")
    a2.set_title("b  Change per calendar month", loc="left", color=qd.INK)
    for ax in (a1, a2):
        ax.set_xticks(mm, MONTHS)
        ax.set_xlim(0.5, 12.5)
        tidy(ax)
    fig.tight_layout(pad=0.4, w_pad=1.6)
    for ext in ("pdf", "png"):
        fig.savefig(out / f"fig_note_seasonal_cycle_moderate{suf}.{ext}", dpi=300 if ext == "png" else None)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
