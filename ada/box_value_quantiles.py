#!/usr/bin/env python
"""
ada/box_value_quantiles.py
==========================
(BOX-VALUE-Q-2026-12-10)
Object B of PLAN_quantile_trends.md: the distribution of the diagnostic VALUES
themselves over Prosser's box, per year and per season, for each of the 21.

Prosser's severity gradient (+17 % light ... +57 % severe) can arise
mechanically: if every value of a diagnostic rises a little, the share above
a high threshold rises by a larger percentage than the share above a low one,
because the tail is thin. Whether that is the whole story depends on whether
the upper percentiles of the diagnostic rise faster than the lower ones. This
reduction produces those percentiles; the analysis is done locally.

Per diagnostic i, period p (annual, DJF, MAM, JJA, SON) and year tau:
    q_{i,p,tau}(theta)   cos(phi)-weighted Hazen percentile of d_{i,s,t} over
                         all box cells s and 3-hourly steps t in the period,
                         with the project's own estimator
                         (calib_weighted_percentile.weighted_percentile, the
                         one the thresholds were calibrated with);
    e_{i,p,tau,k}        the cos(phi)-weighted share of (s, t) with
                         d >= c_{i,k}, for the five severities.
Seasons follow full_trend_check.py (Prosser): DJF(Y) = Jan + Feb + Dec of the
SAME calendar year Y.

BUILT-IN CHECK (merge step): the annual e_{i,annual,tau,k} must reproduce
cat_outputs/final/per_diagnostic_annual_<sev>_audit_series.csv to 1e-8 for all
21 diagnostics, 5 severities and every year of the period. Exit 4 otherwise.

TWO MODES
    --year Y     one year (one array task): writes <store-dir>/box_value_q_Y.npz
                 atomically; skips if that file exists with the same config.
    --merge      after all years of the period exist: writes the repo CSVs and
                 runs the check.

PERIOD (analysis_period.py): default --period replication = 1979-2020, file
names unchanged. --period extended = 1979-2025: the merged CSVs get the suffix
_1979-2025 (box_value_quantiles_audit_1979-2025.csv, ...), and the check reads
the archived series of the same period. Per-year files box_value_q_<year>.npz
do not depend on the period and are shared, so extending only computes the
new years. jobs/32 maps array task i to year START_YEAR + i.
"""
from __future__ import annotations

import argparse
import csv
import importlib.util
import json
import os
import socket
import sys
import time
from pathlib import Path

import numpy as np

VERSION = "BOX-VALUE-Q-2026-12-10"
REPO = Path(__file__).resolve().parents[1]
BASE = Path("/scistor/SBE-EDS-ClimateKoopman/yen230")
sys.path.insert(0, str(REPO))

import analysis_period                                   # noqa: E402
import calibration                                       # noqa: E402
from calib_weighted_percentile import weighted_percentile  # noqa: E402


def _load(name: str, path: Path):
    spec = importlib.util.spec_from_file_location(name, path)
    module = importlib.util.module_from_spec(spec)
    sys.modules[name] = module
    spec.loader.exec_module(module)
    return module


bss = _load("box_share_series", REPO / "ada" / "box_share_series.py")   # shared helpers

SEVERITIES = bss.SEVERITIES
PERIODS = {"annual": tuple(range(1, 13)), "djf": (12, 1, 2), "mam": (3, 4, 5),
           "jja": (6, 7, 8), "son": (9, 10, 11)}
THETAS = np.array([0.5, 0.75, 0.9, 0.925, 0.95, 0.96, 0.97, 0.98, 0.985, 0.99,
                   0.9925, 0.995, 0.9965, 0.998, 0.999, 0.9995])
TOL = 1e-8


def one_year(ftc, base: Path, subdir: str, year: int, names: list[str],
             thresholds: dict) -> dict:
    ds = ftc.subset_box(ftc.load_year(base, year, subdir), **ftc.PROSSER_BOX)
    ds = ds[names].transpose("time", "latitude", "longitude")
    w_lat = np.asarray(ftc.lat_weights_for(ds).values, dtype=np.float64)
    months = ds["time"].dt.month.values
    n_t = ds.sizes["time"]
    if n_t != ftc.season_days(year, "annual") * 8:
        print(f"   !! {year}: {n_t} timesteps, expected {ftc.season_days(year, 'annual') * 8}")

    nd, npd, nq, ns = len(names), len(PERIODS), THETAS.size, len(SEVERITIES)
    q = np.full((nd, npd, nq), np.nan)
    num = np.zeros((nd, npd, ns))
    den = np.zeros((nd, npd))
    n_steps = np.array([np.isin(months, m).sum() for m in PERIODS.values()])
    for i, n in enumerate(names):
        arr = np.asarray(ds[n].values, dtype=np.float32)          # (T, Y, X), one at a time
        for j, mset in enumerate(PERIODS.values()):
            sub = arr[np.isin(months, mset)]
            w = np.broadcast_to(w_lat[None, :, None], sub.shape)
            q[i, j] = weighted_percentile(sub.ravel(), w.ravel(), THETAS * 100.0)
            ok = np.isfinite(sub)
            den[i, j] = ok.sum(axis=(0, 2), dtype=np.int64) @ w_lat
            for k, s in enumerate(SEVERITIES):
                num[i, j, k] = (sub >= thresholds[n][s]).sum(axis=(0, 2), dtype=np.int64) @ w_lat
            del sub, w, ok
        del arr
    return dict(q=q, num=num, den=den, n_steps=n_steps)


def main() -> int:
    ap = argparse.ArgumentParser(description="Object B: box percentiles of each diagnostic.")
    mode = ap.add_mutually_exclusive_group(required=True)
    mode.add_argument("--year", type=int)
    mode.add_argument("--merge", action="store_true")
    ap.add_argument("--base", default=str(BASE))
    ap.add_argument("--derived-subdir", default="derived/north_atlantic_audit")
    ap.add_argument("--thresholds", default="calibration/thresholds_2026-09-11.json")
    analysis_period.add_args(ap)
    ap.add_argument("--store-dir", default=None)
    ap.add_argument("--outdir", default=str(REPO / "cat_outputs" / "quantile"))
    ap.add_argument("--final-dir", default=str(REPO / "cat_outputs" / "final"))
    args = ap.parse_args()

    base = Path(args.base)
    ftc = _load("full_trend_check", REPO / "ada" / "full_trend_check.py")
    tpath = Path(args.thresholds)
    if not tpath.is_absolute():
        tpath = base / tpath
    thresholds, signs, prov = calibration.load_thresholds(tpath)
    names = list(thresholds)
    P = analysis_period.resolve(args)
    base_tag = "_audit" if "audit" in args.derived_subdir else ""
    tag = base_tag + P.suffix          # period-specific merged outputs
    # per-year files do not depend on the period -> shared store dir
    store_dir = Path(args.store_dir) if args.store_dir else base / "derived" / f"box_value_q{base_tag}"
    years = P.years
    if args.year and args.year not in years:
        print(f"!! --year {args.year} is outside the period {P.label}. Refusing.")
        return 2

    print(f">>> {VERSION}   {'year ' + str(args.year) if args.year else 'merge'}")
    print(f">>> host {socket.gethostname()}  pid {os.getpid()}  {time.strftime('%Y-%m-%dT%H:%M:%S')}")
    print(f">>> series {base / args.derived_subdir}")
    print(f">>> thresholds {tpath}")
    print(f">>> per-year {store_dir}")
    print(f">>> period {P.name} {years[0]}-{years[-1]} (n={len(years)}), output tag {tag!r}")

    # ---- pairing guard (same three conditions as box_share_series.py)
    cal_dir = str(prov.get("derived_subdir", prov.get("period", "")))
    if len(names) != 21 or "derived/" not in cal_dir:
        print("!! thresholds file is not a 21-diagnostic file with derived provenance. Refusing.")
        return 2
    if ("audit" in args.derived_subdir) != ("audit" in cal_dir):
        print(f"!! CONVENTION MISMATCH: {args.derived_subdir!r} vs {cal_dir!r}. Refusing.")
        return 2
    if any(signs[n] != "+" for n in names):
        print("!! a threshold sign is not '+'; this reduction assumes d >= c. Refusing.")
        return 2
    first = base / args.derived_subdir / f"diagnostics_na_{years[0]}-01.zarr" / ".zattrs"
    try:
        fixes = json.loads(first.read_text()).get("audit_fixes", "baseline")
    except OSError as exc:
        print(f"!! cannot read {first}: {exc}")
        return 2
    if ("audit" in args.derived_subdir) != (fixes != "baseline"):
        print("!! directory name and the stores' audit_fixes disagree. Refusing.")
        return 2
    print(f"    pairing OK (audit_fixes={fixes!r})")

    meta = dict(version=VERSION, series=str(base / args.derived_subdir),
                thresholds=str(tpath), thresholds_sha256=bss.sha256(tpath), names=names,
                severities=SEVERITIES, periods=list(PERIODS), thetas=THETAS.tolist(),
                box=str(ftc.PROSSER_BOX), estimator="calib_weighted_percentile (Hazen, cos phi)")
    store_dir.mkdir(parents=True, exist_ok=True)

    # =================================================================== year
    if args.year:
        path = store_dir / f"box_value_q_{args.year}.npz"
        if path.exists():
            try:
                bss.load_year_file(path, meta)
            except (RuntimeError, ValueError, OSError, KeyError) as exc:
                print(f"!! {exc}")
                return 2
            print(f"   {args.year} already done ({path.name}), nothing to do")
            return 0
        t0 = time.time()
        y = one_year(ftc, base, args.derived_subdir, args.year, names, thresholds)
        bss.save_atomic(path, meta=np.array(json.dumps(meta)), **y)
        bad = int((~np.isfinite(y["q"])).sum())
        mono = bool(np.all(np.diff(y["q"], axis=-1) >= 0))
        print(f"   {args.year} done in {time.time() - t0:.0f} s   steps per period "
              f"{dict(zip(PERIODS, y['n_steps'].tolist()))}   non-finite q {bad}   "
              f"percentiles increasing {mono}   peak RSS {bss.peak_rss_gb():.1f} GB")
        return 0 if bad == 0 and mono else 3

    # ================================================================== merge
    missing = [yy for yy in years if not (store_dir / f"box_value_q_{yy}.npz").exists()]
    if missing:
        print(f"!! {len(missing)} years missing: {missing}. Resubmit the array; finished years skip.")
        return 3
    data = {}
    for yy in years:
        try:
            data[yy] = bss.load_year_file(store_dir / f"box_value_q_{yy}.npz", meta)
        except (RuntimeError, ValueError, OSError, KeyError) as exc:
            print(f"!! {exc}")
            return 2

    outdir = Path(args.outdir)
    outdir.mkdir(parents=True, exist_ok=True)
    qcsv = outdir / f"box_value_quantiles{tag}.csv"
    ecsv = outdir / f"box_value_exceedance{tag}.csv"
    with qcsv.open("w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["diagnostic", "period", "year", "theta", "value"])
        for i, n in enumerate(names):
            for j, p in enumerate(PERIODS):
                for yy in years:
                    for m, th in enumerate(THETAS):
                        w.writerow([n, p, yy, f"{th:g}", repr(float(data[yy]["q"][i, j, m]))])
    with ecsv.open("w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["diagnostic", "period", "year", "severity", "exceedance", "threshold"])
        for i, n in enumerate(names):
            for j, p in enumerate(PERIODS):
                for yy in years:
                    for k, s in enumerate(SEVERITIES):
                        e = data[yy]["num"][i, j, k] / data[yy]["den"][i, j]
                        w.writerow([n, p, yy, s, repr(float(e)), repr(float(thresholds[n][s]))])
    print(f"   -> {qcsv} ({qcsv.stat().st_size / 1e6:.1f} MB)")
    print(f"   -> {ecsv} ({ecsv.stat().st_size / 1e6:.1f} MB)")

    print(f"\nCHECK — annual exceedance vs the archived annual series (tolerance {TOL:g})")
    rows, missing_sev = [], []
    for k, s in enumerate(SEVERITIES):
        arch = bss.read_archived(Path(args.final_dir), s, tag)
        if not arch or any(yy not in arch for yy in years):
            missing_sev.append(s)
            continue
        for i, n in enumerate(names):
            d = max(abs(data[yy]["num"][i, 0, k] / data[yy]["den"][i, 0] - arch[yy][n]) for yy in years)
            rows.append([s, n, f"{d:.3e}", "ok" if d <= TOL else "FAIL"])
        print(f"   {s:<20} failures {sum(r[-1] == 'FAIL' for r in rows if r[0] == s)} of 21")
    chk = outdir / f"box_value_check{tag}.csv"
    with chk.open("w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["severity", "diagnostic", "max_abs_diff", "verdict"])
        w.writerows(rows)
    passed = not missing_sev and all(r[-1] == "ok" for r in rows)
    print("   PASS: same data, weights and thresholds as the trend series" if passed else
          f"   !! CHECK FAILED (archived series missing or incomplete for {missing_sev}; "
          f"run ada/per_diagnostic_all_severities.py with the same --period first)")

    print(f"\nQUICK LOOK — annual, fitted {years[0]}->{years[-1]} change of the box percentiles "
          "(preliminary, plain OLS; analysis is local)")
    x = np.asarray(years, float)
    idx = [int(np.argmin(np.abs(THETAS - t))) for t in (0.5, 0.9, 0.97, 0.99, 0.9965, 0.999)]
    print(f"   {'diagnostic':<22}" + "".join(f"{THETAS[m]:>9g}" for m in idx))
    for i, n in enumerate(names):
        cells = []
        for m in idx:
            series = np.array([data[yy]["q"][i, 0, m] for yy in years])
            f = ftc.ols(x, series)
            y0, y1 = f["intercept"] + f["slope"] * x[0], f["intercept"] + f["slope"] * x[-1]
            cells.append(f"{(y1 - y0) / abs(y0):+9.1%}" if y0 != 0 else f"{'n/a':>9}")
        print(f"   {n:<22}" + "".join(cells))
    return 0 if passed else 4


if __name__ == "__main__":
    raise SystemExit(main())
