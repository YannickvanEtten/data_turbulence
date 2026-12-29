"""How much of the severity gradient would a uniform rise of the values produce?

Per diagnostic (annual, box): fitted 1979 and 2020 percentile curves q(theta)
from linear trends of each percentile (box_value_quantiles_audit.csv).
Observed: fitted 1979->2020 change of the exceedance share at each threshold
(box_value_exceedance_audit.csv; = the archived trend series).
Counterfactual: the 1979 distribution with every value multiplied by one
factor lambda (and, separately, shifted by one constant delta), chosen so the
LIGHT exceedance changes exactly as observed. The implied change at the other
four thresholds is the 'mechanical' gradient.

    python quantile/gradient_mechanical.py [--period extended]
--period extended reads box_value_*_audit_1979-2025.csv and writes
gradient_mechanical_1979-2025.csv; the fitted end points are then 1979 and 2025
(columns e79_*, e25_*). Default: 1979-2020, file names as before (e79_*, e20_*).
"""
import argparse
import sys
from pathlib import Path

import numpy as np, pandas as pd
from scipy.optimize import brentq

REPO = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO))
import analysis_period                                   # noqa: E402

_ap = argparse.ArgumentParser()
analysis_period.add_args(_ap)
P = analysis_period.resolve(_ap.parse_args())
QDIR = REPO / "cat_outputs" / "quantile"
Q = pd.read_csv(QDIR / f"box_value_quantiles_audit{P.suffix}.csv")
E = pd.read_csv(QDIR / f"box_value_exceedance_audit{P.suffix}.csv")
Q, E = Q[Q.period == "annual"], E[E.period == "annual"]
SEV = ["light", "light_to_moderate", "moderate", "moderate_to_severe", "severe"]
years = np.arange(P.start, P.end + 1); x = years.astype(float)
E0, E1 = f"e{str(P.start)[2:]}", f"e{str(P.end)[2:]}"     # 'e79', 'e20' (or 'e25')
print(f"period {P.label} ({P.n} years)")

def fit_ends(y):
    b, a = np.polyfit(x, y, 1)
    return a + b * P.start, a + b * P.end

def exceed_from_curve(c, th, q):
    """Exceedance 1-G(c) from a percentile curve, interpolating log(1-theta) in q
    (exact at the grid points; exponential-tail interpolation between them)."""
    if c <= q[0]:
        return np.nan                      # below the grid: not needed (thresholds sit at theta>0.9)
    if c >= q[-1]:
        return (1 - th[-1]) * np.exp(-(c - q[-1]) / max(q[-1] - q[-2], 1e-300) * np.log((1 - th[-2]) / (1 - th[-1])))
    return float(np.exp(np.interp(c, q, np.log(1 - th))))

def solve(f, a, b):
    try:
        return brentq(f, a, b)
    except ValueError:
        return np.nan

rows = []
for d, g in Q.groupby("diagnostic"):
    th = np.sort(g.theta.unique())
    piv = g.pivot(index="year", columns="theta", values="value").loc[years, th].values
    q79, q20 = np.array([fit_ends(piv[:, m]) for m in range(th.size)]).T
    q79 = np.maximum.accumulate(q79)                       # guard against tiny crossings
    e = E[E.diagnostic == d]
    thr = {s: e[e.severity == s].threshold.iloc[0] for s in SEV}
    obs = {}
    for s in SEV:
        ser = e[e.severity == s].set_index("year").loc[years, "exceedance"].values
        f0, f1 = fit_ends(ser); obs[s] = (f0, f1, f1 / f0 - 1)
    # interpolation check: 1979 curve should reproduce the fitted 1979 exceedance
    base = {s: exceed_from_curve(thr[s], th, q79) for s in SEV}
    # counterfactuals calibrated on the light change
    target = obs["light"][2]
    out = dict(diagnostic=d)
    for kind in ("scale",):
        if kind == "scale":
            if q79.min() < 0 or thr["light"] <= 0:
                continue
            f = lambda lam: exceed_from_curve(thr["light"], th, q79 * lam) / base["light"] - 1 - target
            par = solve(f, 0.8, 1.25)
            cf = {s: (exceed_from_curve(thr[s], th, q79 * par) / base[s] - 1) if par == par else np.nan for s in SEV}
        else:
            span = q79[-1] - q79[0]
            f = lambda dl: exceed_from_curve(thr["light"], th, q79 + dl) / base["light"] - 1 - target
            par = solve(f, -0.2 * span, 0.2 * span)
            cf = {s: (exceed_from_curve(thr[s], th, q79 + par) / base[s] - 1) if par == par else np.nan for s in SEV}
        for s in SEV:
            out[f"{kind}_{s}"] = cf[s]
    for s in SEV:
        out[f"obs_{s}"] = obs[s][2]
        out[f"base_err_{s}"] = base[s] / obs[s][0] - 1
        out[f"{E0}_{s}"] = obs[s][0]; out[f"{E1}_{s}"] = obs[s][1]
    rows.append(out)
R = pd.DataFrame(rows).set_index("diagnostic")
R.to_csv(QDIR / f"gradient_mechanical{P.suffix}.csv")

VALID_TOL = 0.05
R["grid_ok"] = R.filter(like="base_err").abs().max(axis=1) <= VALID_TOL
R["scale_ok"] = R["grid_ok"] & R["scale_light"].notna()
R.to_csv(QDIR / f"gradient_mechanical{P.suffix}.csv")
bad = R.index[~R.scale_ok].tolist()
print(f"excluded ({len(bad)}): {bad}  -- thresholds beyond the stored percentile grid, or signed values")

def share(r):
    o = r["obs_severe"] - r["obs_light"]
    return (r["scale_severe"] - r["obs_light"]) / o if abs(o) > 0.02 else np.nan
print(f"\n{'diagnostic':<22}{'observed L..S':>32}  {'uniform scaling L..S':>32}  share of gap")
for d, r in R[R.scale_ok].iterrows():
    o = " ".join(f"{r['obs_'+s]:+5.0%}" for s in SEV)
    c = " ".join(f"{r['scale_'+s]:+5.0%}" for s in SEV)
    print(f"{d:<22}{o:>32}  {c:>32}  {share(r):6.2f}")

V = R[R.scale_ok]
obs_e = [V[f"{E1}_{s}"].mean() / V[f"{E0}_{s}"].mean() - 1 for s in SEV]
cf_e = [(V[f"{E0}_{s}"] * (1 + V[f"scale_{s}"])).mean() / V[f"{E0}_{s}"].mean() - 1 for s in SEV]
print(f"\nENSEMBLE over the {len(V)} valid diagnostics (mean of exceedance shares)")
print("   observed       : " + " ".join(f"{v:+6.1%}" for v in obs_e))
print("   uniform scaling: " + " ".join(f"{v:+6.1%}" for v in cf_e))
print(f"   -> uniform scaling explains {(cf_e[-1]-cf_e[0])/(obs_e[-1]-obs_e[0]):.0%} of the light-to-severe gap "
      f"({cf_e[-1]-cf_e[0]:+.1%} of {obs_e[-1]-obs_e[0]:+.1%})")
sh = V.apply(share, axis=1).dropna()
print(f"   per diagnostic: median share {sh.median():.2f}, range {sh.min():.2f}-{sh.max():.2f}")
