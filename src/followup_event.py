"""Follow-up of candidate Gaia DR4 170329679884731008 (2017 brightening):
combine Gaia DR4 epoch photometry with ASAS-SN Sky Patrol V3, fit a
point-source point-lens (Paczynski) model with blending, test symmetry,
and look for other events over the full baseline.

ASAS-SN data: https://asassn-v3.ifa.hawaii.edu/v3/r/db0f41e10a70de2f/stars/1222334/lc?format=csv
"""
from __future__ import annotations

from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
from scipy.optimize import least_squares  # noqa: E402

ROOT = Path(__file__).parent.parent
SID = 170329679884731008
OUT = ROOT / "data" / "followup"


def load():
    a = pd.read_csv(OUT / "asassn_1222334_red.csv", comment="#")
    # recommended stellar mask from ASAS-SN docs is 0x0613; keep bit 2 (GOODIMG pending) here
    a = a[(a.detected == 1) & ((a.quality & 0x0613) == 0) & (a.mag_err < 0.1)]
    g = pd.read_parquet(ROOT / "data" / "lc" / f"{SID}.parquet")
    g["bjd"] = g.g_obs_time + 2455197.5
    return a, g


def pacz(p, t):
    """Magnitudes for a blended PSPL: p = (t0, u0, tE, m_base, fs)."""
    t0, u0, tE, mb, fs = p
    u = np.sqrt(u0**2 + ((t - t0) / tE) ** 2)
    A = (u**2 + 2) / (u * np.sqrt(u**2 + 4))
    return mb - 2.5 * np.log10(fs * A + (1 - fs))


def fit(t, m, e, p0):
    r = least_squares(lambda p: (pacz(p, t) - m) / e, p0,
                      bounds=([t[0], 1e-4, 1, 10, 0.01], [t[-1], 3, 500, 17, 1]))
    chi2 = np.sum(r.fun**2)
    return r.x, chi2, len(t) - len(p0)


def main():
    a, g = load()
    V = a[a.band == "V"].sort_values("bjd")
    win = V[(V.bjd > 2457700) & (V.bjd < 2458300)]
    # error floor: ASAS-SN errors are underestimated at the few-% level
    e = np.hypot(win.mag_err.values, 0.02)
    p, chi2, dof = fit(win.bjd.values, win.mag.values, e, [2458013, 0.1, 40, 14.45, 1])
    t0, u0, tE, mb, fs = p
    Amax = (u0**2 + 2) / (u0 * np.sqrt(u0**2 + 4))
    print(f"PSPL fit (V, 2457700-2458300): t0={t0:.2f}  u0={u0:.3f}  tE={tE:.1f} d  "
          f"m_base={mb:.3f}  fs={fs:.2f}  Amax={Amax:.1f}  chi2/dof={chi2:.0f}/{dof} = {chi2/dof:.2f}")

    res = win.mag.values - pacz(p, win.bjd.values)
    pre, post = win.bjd.values < t0, win.bjd.values >= t0
    near = np.abs(win.bjd.values - t0) < 2 * tE
    print(f"residual rms near peak (|t-t0|<2tE): pre {res[pre & near].std():.3f}, post {res[post & near].std():.3f}; "
          f"mean pre {res[pre & near].mean():+.3f}, post {res[post & near].mean():+.3f}")

    # symmetry test: mirror the curve around the peak and compare
    tt, mm = win.bjd.values, win.mag.values
    tpk = tt[np.argmin(mm)]
    for dt in (10, 20, 30, 40, 60):
        b = mm[np.abs(tt - (tpk - dt)) < 3]
        c = mm[np.abs(tt - (tpk + dt)) < 3]
        if len(b) and len(c):
            print(f"  peak{-dt:+d} d: {b.mean():.2f}   peak+{dt} d: {c.mean():.2f}   diff {c.mean() - b.mean():+.2f}")

    # other events over the whole baseline (outside +-150 d of this one)
    base = V[np.abs(V.bjd - t0) > 150]
    med = base.mag.median()
    bright = base[base.mag < med - 0.3]
    gq = a[a.band == "g"]
    print(f"V baseline median {med:.2f} (n={len(base)}); epochs >0.3 mag brighter elsewhere: {len(bright)}")
    print(f"g band: n={len(gq)}, {gq.bjd.min():.0f}-{gq.bjd.max():.0f}, median {gq.mag.median():.2f}, "
          f"5-95% {gq.mag.quantile(.05):.2f}-{gq.mag.quantile(.95):.2f}")
    gb = g[np.abs(g.bjd - t0) > 150]
    print(f"Gaia G outside event: median {gb.g_mag.median():.3f}, std {gb.g_mag.std():.3f}, n={len(gb)}")

    # colour during event from Gaia BP/RP
    gg = g.assign(col=g.bp_mag - g.rp_mag)
    ev = gg[np.abs(gg.bjd - t0) < 1.5 * tE]
    print("Gaia epochs during event (bjd, G, BP-RP):")
    print(ev[["bjd", "g_mag", "col"]].round(3).to_string(index=False))
    print(f"BP-RP outside event: {gg[np.abs(gg.bjd - t0) > 150].col.median():.3f}")

    fig, ax = plt.subplots(2, 1, figsize=(13, 9))
    ax[0].plot(V.bjd - 2450000, V.mag, ".", c="C2", ms=2, label="ASAS-SN V")
    ax[0].plot(gq.bjd - 2450000, gq.mag, ".", c="C4", ms=2, alpha=.5, label="ASAS-SN g")
    ax[0].plot(g.bjd - 2450000, g.g_mag, "k.", ms=4, label="Gaia G")
    ax[0].invert_yaxis(); ax[0].legend(); ax[0].set(xlabel="BJD-2450000", ylabel="mag",
                                                    title=f"Gaia DR4 {SID} – full baseline")
    ax[1].errorbar(win.bjd - 2450000, win.mag, e, fmt=".", c="C2", ms=3, label="ASAS-SN V")
    ev2 = g[(g.bjd > 2457700) & (g.bjd < 2458300)]
    ax[1].plot(ev2.bjd - 2450000, ev2.g_mag, "ks", ms=5, label="Gaia G (not fitted)")
    tm = np.linspace(win.bjd.min(), win.bjd.max(), 2000)
    ax[1].plot(tm - 2450000, pacz(p, tm), "r-", label=f"PSPL fit tE={tE:.0f} d, u0={u0:.2f}, fs={fs:.2f}")
    ax[1].invert_yaxis(); ax[1].legend(); ax[1].set(xlabel="BJD-2450000", ylabel="mag", title="2017 event")
    fig.tight_layout(); fig.savefig(OUT / f"{SID}_event.png", dpi=90)


if __name__ == "__main__":
    main()
