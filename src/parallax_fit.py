"""Point-source point-lens fit with annual microlens parallax (geocentric
formalism, Gould 2004) for the 2017 event on Gaia DR4 170329679884731008.

Data: ASAS-SN V (ground) + Gaia G (L2; ~0.01 AU from Earth, treated as Earth).
Each dataset has its own baseline magnitude and source-flux fraction.
"""
from __future__ import annotations

from pathlib import Path

import astropy.units as u
import numpy as np
import pandas as pd
from astropy.coordinates import SkyCoord, get_body_barycentric
from astropy.time import Time
from scipy.optimize import least_squares

ROOT = Path(__file__).parent.parent
SID = 170329679884731008
OUT = ROOT / "data" / "followup"
RA, DEC = 60.107379, 32.590948
T0PAR = 2458012.0


def sky_basis(ra, dec):
    a, d = np.radians(ra), np.radians(dec)
    n_hat = np.array([np.cos(d) * np.cos(a), np.cos(d) * np.sin(a), np.sin(d)])  # to target
    e_hat = np.array([-np.sin(a), np.cos(a), 0.0])
    nn = np.cross(n_hat, e_hat)  # north
    return e_hat, nn


def sun_offset(bjd):
    """Projected Sun position as seen from Earth (AU, north/east), minus its
    linear expansion at T0PAR (geocentric frame)."""
    e_hat, n_hat = sky_basis(RA, DEC)

    def proj(t):
        tt = Time(t, format="jd", scale="tdb")
        sun = get_body_barycentric("sun", tt).xyz.to(u.AU).value
        earth = get_body_barycentric("earth", tt).xyz.to(u.AU).value
        s = (sun - earth).T  # Earth->Sun
        return np.stack([s @ n_hat, s @ e_hat], axis=-1)

    s = proj(np.atleast_1d(bjd))
    s0 = proj(np.array([T0PAR]))[0]
    ds = (proj(np.array([T0PAR + 1]))[0] - proj(np.array([T0PAR - 1]))[0]) / 2
    return s - s0 - np.outer(np.atleast_1d(bjd) - T0PAR, ds)  # (n, 2) north, east


def magnification(p, t, dsn):
    t0, u0, tE, piEN, piEE = p[:5]
    tau = (t - t0) / tE
    dtau = piEN * dsn[:, 0] + piEE * dsn[:, 1]
    dbeta = -piEN * dsn[:, 1] + piEE * dsn[:, 0]
    uu = np.hypot(tau + dtau, u0 + dbeta)
    return (uu**2 + 2) / (uu * np.sqrt(uu**2 + 4))


def model(p, data):
    out = []
    for i, (t, m, e, ds) in enumerate(data):
        mb, fs = p[5 + 2 * i], p[6 + 2 * i]
        A = magnification(p, t, ds)
        out.append(mb - 2.5 * np.log10(fs * A + 1 - fs))
    return out


def resid(p, data):
    return np.concatenate([(mm - m) / e for mm, (t, m, e, ds) in zip(model(p, data), data)])


def load():
    a = pd.read_csv(OUT / "asassn_1222334_red.csv", comment="#")
    a = a[(a.band == "V") & (a.detected == 1) & ((a.quality & 0x0613) == 0) & (a.mag_err < 0.1)]
    a = a[(a.bjd > 2457700) & (a.bjd < 2458300)].sort_values("bjd")
    g = pd.read_parquet(ROOT / "data" / "lc" / f"{SID}.parquet")
    g["bjd"] = g.g_obs_time + 2455197.5
    g = g[np.isfinite(g.g_mag)].sort_values("bjd")
    gerr = np.hypot(1.0857 * g.g_flux_error / g.g_flux, 0.005)
    data = []
    for t, m, e in [(a.bjd.values, a.mag.values, np.hypot(a.mag_err.values, 0.02)),
                    (g.bjd.values, g.g_mag.values, gerr.values)]:
        data.append((t, m, e, sun_offset(t)))
    return data


def fit(data, p0, parallax=True):
    lo = [2457950, -3, 1, -5, -5, 10, 0.01, 10, 0.01]
    hi = [2458070, 3, 500, 5, 5, 17, 1.0, 17, 1.0]
    if not parallax:
        f = lambda q: resid(np.r_[q[:3], 0, 0, q[3:]], data)  # noqa: E731
        r = least_squares(f, np.r_[p0[:3], p0[5:]], bounds=(lo[:3] + lo[5:], hi[:3] + hi[5:]))
        return np.r_[r.x[:3], 0, 0, r.x[3:]], np.sum(r.fun**2)
    r = least_squares(lambda q: resid(q, data), p0, bounds=(lo, hi))
    return r.x, np.sum(r.fun**2)


def main():
    data = load()
    n = sum(len(d[0]) for d in data)
    base = [2458012, 0.13, 50, 0, 0, 14.46, 0.97, 14.03, 0.97]
    p_std, c_std = fit(data, base, parallax=False)
    print(f"N={n}. Standard PSPL: chi2={c_std:.1f}  t0={p_std[0]:.2f} u0={p_std[1]:.3f} tE={p_std[2]:.1f} "
          f"fs_V={p_std[6]:.2f} fs_G={p_std[8]:.2f}")
    best = None
    for u0s in (+1, -1):
        for pin, pie in [(0.3, 0), (-0.3, 0), (0, 0.3), (0, -0.3), (0.5, 0.5), (-0.5, -0.5)]:
            p0 = list(p_std); p0[1] = u0s * abs(p_std[1]); p0[3], p0[4] = pin, pie
            p, c = fit(data, p0)
            if best is None or c < best[1]:
                best = (p, c)
            print(f"  start u0{'+' if u0s > 0 else '-'} piE0=({pin:+.1f},{pie:+.1f}) -> chi2={c:.1f} "
                  f"u0={p[1]:+.3f} tE={p[2]:.1f} piE=({p[3]:+.3f},{p[4]:+.3f})")
    p, c = best
    piE = np.hypot(p[3], p[4])
    print(f"BEST parallax: chi2={c:.1f} (delta chi2 = {c_std - c:.1f} for 2 extra params)")
    print(f"  t0={p[0]:.2f} u0={p[1]:+.3f} tE={p[2]:.1f} d  piE_N={p[3]:+.3f} piE_E={p[4]:+.3f} |piE|={piE:.3f}")
    print(f"  V: base {p[5]:.3f} fs {p[6]:.2f};  G: base {p[7]:.3f} fs {p[8]:.2f}")
    # rough lens mass vs. unknown thetaE: M = thetaE / (kappa * piE), kappa = 8.144 mas/Msun
    for thE in (0.3, 0.5, 1.0, 2.0):
        M = thE / (8.144 * piE)
        pirel = thE * piE
        dl = 1 / (pirel + 1 / 3.2)
        print(f"  if thetaE={thE} mas: M={M:.2f} Msun, D_L={dl:.2f} kpc")
    np.save(OUT / "parallax_best.npy", p)

    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    fig, ax = plt.subplots(2, 1, figsize=(12, 8), sharex=True, gridspec_kw={"height_ratios": [3, 1]})
    tm = np.linspace(2457900, 2458150, 1500)
    dsm = sun_offset(tm)
    for i, (lab, c_) in enumerate([("ASAS-SN V", "C2"), ("Gaia G", "k")]):
        t, m, e, ds = data[i]
        w = (t > 2457900) & (t < 2458150)
        off = p[5] - p[5 + 2 * i]
        ax[0].errorbar(t[w] - 2450000, m[w] + off, e[w], fmt=".", c=c_, label=f"{lab} (shifted to V base)")
        mm_p = model(p, data)[i]; mm_s = model(p_std, data)[i]
        ax[1].plot(t[w] - 2450000, (m - mm_p)[w], ".", c=c_)
    for pp, ls, lab in [(p_std, "--", "standard"), (p, "-", "with parallax")]:
        A = magnification(pp, tm, dsm)
        ax[0].plot(tm - 2450000, pp[5] - 2.5 * np.log10(pp[6] * A + 1 - pp[6]), ls, c="r", label=lab)
    ax[0].invert_yaxis(); ax[0].legend(); ax[0].set(ylabel="mag", title=f"Gaia DR4 {SID}: PSPL ± parallax")
    ax[1].axhline(0, c="r"); ax[1].set(xlabel="BJD-2450000", ylabel="resid (parallax)")
    fig.tight_layout(); fig.savefig(OUT / f"{SID}_parallax.png", dpi=90)


if __name__ == "__main__":
    main()
