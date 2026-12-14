"""PSPL fits (with/without annual parallax) of a search candidate to Gaia G + ASAS-SN V/g.

Usage: python src/candidate_fit.py <gaia_source_id> <asassn_v3_id> <ra> <dec> <t0_guess> <tE_guess>
Each band has its own baseline mb and source fraction fs (ASAS-SN's 8" pixels blend more light).
Writes data/followup/cand/<sid>_fit.png and _fit.json.
"""
from __future__ import annotations

import json
import sys
from pathlib import Path

import astropy.units as u
import numpy as np
import pandas as pd
from astropy.coordinates import get_body_barycentric
from astropy.time import Time
from scipy.optimize import least_squares

ROOT = Path(__file__).parent.parent
OUT = ROOT / "data" / "followup" / "cand"
OFF = 2455197.5
FSMAX = float(__import__("os").environ.get("FSMAX", "1.5"))


def sun_offset(bjd, ra, dec, t0par):
    a, d = np.radians(ra), np.radians(dec)
    n_hat = np.array([np.cos(d) * np.cos(a), np.cos(d) * np.sin(a), np.sin(d)])
    e_hat = np.array([-np.sin(a), np.cos(a), 0.0])
    nn = np.cross(n_hat, e_hat)

    def proj(t):
        tt = Time(t, format="jd", scale="tdb")
        s = (get_body_barycentric("sun", tt).xyz.to(u.AU).value
             - get_body_barycentric("earth", tt).xyz.to(u.AU).value).T
        return np.stack([s @ nn, s @ e_hat], axis=-1)

    s = proj(np.atleast_1d(bjd))
    s0 = proj(np.array([t0par]))[0]
    v = (proj(np.array([t0par + 1]))[0] - proj(np.array([t0par - 1]))[0]) / 2
    return s - s0 - np.outer(np.atleast_1d(bjd) - t0par, v)


def magn(p, t, ds):
    t0, u0, tE, pn, pe = p[:5]
    tau = (t - t0) / tE + pn * ds[:, 0] + pe * ds[:, 1]
    beta = u0 + pn * ds[:, 1] - pe * ds[:, 0]
    uu = np.hypot(tau, beta)
    return (uu**2 + 2) / (uu * np.sqrt(uu**2 + 4))


def load(sid, aid, ra, dec, t0par):
    g = pd.read_parquet(ROOT / "data" / "lc" / f"{sid}.parquet")
    g = g[np.isfinite(g.g_mag)]
    data = [("Gaia G", g.g_obs_time.values + OFF, g.g_mag.values,
             np.hypot(1.0857 * g.g_flux_error.values / g.g_flux.values, 0.005))]
    if aid == 0:  # Gaia only (too faint for ASAS-SN)
        return [(nm, t, m, e, sun_offset(t, ra, dec, t0par)) for nm, t, m, e in data]
    a = pd.read_csv(OUT / f"asassn_{aid}.csv", comment="#")
    a = a[(a.detected == 1) & ((a.quality & 0x0613) == 0) & (a.mag_err < float(__import__("os").environ.get("ASN_MAXERR", "0.1")))]
    for band in ("V", "g"):
        b = a[a.band == band].sort_values("bjd")
        if len(b) > 30:
            # 1-day bins: ASAS-SN takes several dithered frames per night
            k = np.floor(b.bjd.values)
            d = b.assign(k=k).groupby("k")
            n = d.mag.count().values
            e = np.hypot(np.maximum(d.mag.std().fillna(0.05).values, d.mag_err.median().values) / np.sqrt(n), 0.015)
            data.append((f"ASAS-SN {band}", d.bjd.mean().values, d.mag.median().values, e))
    return [(nm, t, m, e, sun_offset(t, ra, dec, t0par)) for nm, t, m, e in data]


def resid(p, data):
    r = []
    for i, (_, t, m, e, ds) in enumerate(data):
        mb, fs = p[5 + 2 * i], p[6 + 2 * i]
        r.append((m - (mb - 2.5 * np.log10(fs * magn(p, t, ds) + 1 - fs))) / e)
    return np.concatenate(r)


def fit(data, p0, parallax, t0g, tEg):
    nb = len(data)
    lo = np.r_[t0g - 300, -3, 5, -3, -3, [8, 0.005] * nb]
    hi = np.r_[t0g + 300, 3, 3000, 3, 3, [20, FSMAX] * nb]
    p0 = np.clip(p0, lo + 1e-6, hi - 1e-6)
    if not parallax:
        idx = np.r_[0, 1, 2, 5:5 + 2 * nb]
        f = lambda q: resid(np.r_[q[:3], 0, 0, q[3:]], data)  # noqa: E731
        r = least_squares(f, p0[idx], bounds=(lo[idx], hi[idx]), x_scale="jac")
        return np.r_[r.x[:3], 0, 0, r.x[3:]], float(np.sum(r.fun**2))
    r = least_squares(lambda q: resid(q, data), p0, bounds=(lo, hi), x_scale="jac")
    return r.x, float(np.sum(r.fun**2))


def main(sid, aid, ra, dec, t0g, tEg):
    data = load(sid, aid, ra, dec, t0g)
    nb = len(data)
    base = [np.median(m) for _, _, m, _, _ in data]
    best = {}
    for par in (False, True):
        res = []
        for u0 in (0.1, 0.5, 1.0, -0.1, -0.5, -1.0):
            for tEs in (0.5, 1, 2):
                for pn, pe in ([(0, 0)] if not par else [(0.1, 0.1), (-0.1, 0.1), (0.1, -0.1), (-0.1, -0.1), (0.4, 0), (0, 0.4), (-0.4, 0), (0, -0.4)]):
                    p0 = np.r_[t0g, u0, tEg * tEs, pn, pe, np.ravel([[b, 0.3] for b in base])]
                    try:
                        res.append(fit(data, p0, par, t0g, tEg))
                    except Exception:
                        pass
            if not par:
                pass
        res.sort(key=lambda x: x[1])
        best[par] = res[0]
        if par:  # report both u0 signs
            for sgn in (1, -1):
                rr = [x for x in res if np.sign(x[0][1]) == sgn]
                if rr:
                    p, c = rr[0]
                    print(f"  parallax u0{'+' if sgn > 0 else '-'}: chi2 {c:.1f} t0 {p[0] - 2450000:.1f} u0 {p[1]:.3f} tE {p[2]:.1f} "
                          f"piEN {p[3]:.3f} piEE {p[4]:.3f} |piE| {np.hypot(p[3], p[4]):.3f}")
    n = sum(len(d[1]) for d in data)
    out = {"sid": sid, "n": n}
    for par, (p, c) in best.items():
        key = "parallax" if par else "standard"
        out[key] = dict(chi2=c, t0=p[0], u0=p[1], tE=p[2], piEN=p[3], piEE=p[4],
                        bands={data[i][0]: dict(mb=p[5 + 2 * i], fs=p[6 + 2 * i]) for i in range(nb)})
        print(f"{key}: chi2 {c:.1f} / {n} pts  t0 {p[0] - 2450000:.1f} u0 {p[1]:.3f} tE {p[2]:.1f} piE ({p[3]:.3f}, {p[4]:.3f})  "
              + "  ".join(f"{data[i][0]} fs {p[6 + 2 * i]:.3f}" for i in range(nb)))
        # chi2 per band and in the event window vs outside
        r = resid(p, data)
        k = 0
        for nm, t, m, e, ds in data:
            rr = r[k:k + len(t)]; k += len(t)
            w = np.abs(t - p[0]) < 2 * p[2]
            print(f"    {nm}: chi2/n all {np.mean(rr**2):.2f}  in-event {np.mean(rr[w]**2):.2f} ({w.sum()})  outside {np.mean(rr[~w]**2):.2f}")
    print(f"dchi2 (standard - parallax) = {best[False][1] - best[True][1]:.1f}")
    (OUT / f"{sid}_fit.json").write_text(json.dumps(out, indent=1))

    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    p, _ = best[True]
    p0_, _ = best[False]
    fig, axs = plt.subplots(nb, 1, figsize=(12, 3.2 * max(nb, 2)), sharex=True, squeeze=False)
    axs = axs[:, 0]
    tt = np.linspace(p[0] - 4 * p[2], p[0] + 4 * p[2], 3000)
    dst = sun_offset(tt, ra, dec, t0g)
    for i, (nm, t, m, e, ds) in enumerate(data):
        ax = axs[i]
        w = np.abs(t - p[0]) < 4 * p[2]
        ax.errorbar(t[w] - 2450000, m[w], e[w], fmt=".", ms=3, c="k", alpha=0.5, elinewidth=0.5)
        for q, col, lab in ((p0_, "C0", "no parallax"), (p, "C3", "with parallax")):
            ax.plot(tt - 2450000, q[5 + 2 * i] - 2.5 * np.log10(q[6 + 2 * i] * magn(q, tt, dst) + 1 - q[6 + 2 * i]), c=col, lw=1.3, label=lab)
        ax.invert_yaxis(); ax.set_ylabel(nm)
    axs[0].legend(); axs[0].set_title(f"Gaia DR4 {sid}: PSPL fits")
    axs[-1].set_xlabel("BJD - 2450000")
    fig.tight_layout(); fig.savefig(OUT / f"{sid}_fit.png", dpi=80)


if __name__ == "__main__":
    a = sys.argv[1:]
    main(int(a[0]), int(a[1]), float(a[2]), float(a[3]), float(a[4]), float(a[5]))
