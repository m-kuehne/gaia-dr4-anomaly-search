"""Astrometric microlensing test for Gaia DR4 170329679884731008.

Model for each along-scan (AL) CCD centroid w (mas, relative to ra0/dec0):
    w = da* sin(psi) + dd cos(psi) + plx * f_AL + dt (pmra* sin psi + pmdec cos psi)
        + thetaE * [u_E sin(psi) + u_N cos(psi)] / (u^2 + 2)
The lens-source separation vector u(t) (units of thetaE, N/E components) comes
from the photometric PSPL+parallax solution (src/parallax_fit.py), so its
direction is fixed by piE; only thetaE is free (dark-lens approximation; fs~1).
Both signs of u0 are tried.
"""
from __future__ import annotations

import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).parent))
import parallax_fit as pf  # noqa: E402

ROOT = Path(__file__).parent.parent
OUT = ROOT / "data" / "followup"
T_REF = 2457936.0  # ~J2017.5; offsets are free so the choice only affects correlations
FLOOR = 0.10  # mas per CCD added in quadrature (calibration/attitude noise)


def load_ccd():
    d = pd.read_pickle(OUT / "epoch_astrometry.pkl")
    rows = []
    for _, r in d.iterrows():
        al = np.asarray(r.centroid_pos_al, float)
        if not np.isfinite(al).any():
            continue
        e = np.asarray(r.centroid_pos_error_al, float)
        use = np.asarray(r.used_by_agis_al, float) == 1
        t = np.asarray(r.obs_time_tcb, float) / 86400e9 + 2455197.5
        psi = np.radians(np.asarray(r.scan_pos_angle, float))
        for k in np.where(use & np.isfinite(al))[0]:
            rows.append(dict(transit=r.transit_id, t=t[k], w=al[k], e=np.hypot(e[k], FLOOR),
                             psi=psi[k], f=r.parallax_factor_al))
    return pd.DataFrame(rows)


def u_vec(p, t, u0_sign):
    """Lens-source separation (N, E) in thetaE units from the photometric solution."""
    t0, u0, tE, piEN, piEE = p[:5]
    u0 = u0_sign * abs(u0)
    ds = pf.sun_offset(t)
    tau = (t - t0) / tE + piEN * ds[:, 0] + piEE * ds[:, 1]
    piE = np.hypot(piEN, piEE)
    e_mu = np.array([piEN, piEE]) / piE  # relative proper motion direction (N, E)
    e_perp = np.array([-e_mu[1], e_mu[0]])
    # Perpendicular offset must be the projection of piE*ds onto e_perp (Gould 2004:
    # beta = u0 + piE x ds). The earlier "- piEN*dsE + piEE*dsN" mirrored the trajectory
    # about the motion axis (found by independent review 2026-12-13; thetaE 0.683 -> ~0.66).
    beta = u0 + piEN * ds[:, 1] - piEE * ds[:, 0]
    # The vector (tau, beta) is the lens position relative to the source along the lens-source
    # relative proper motion. The centroid shift follows the source image relative to the lens,
    # so the sign is reversed (derived from the definition, not chosen from the sign of thetaE).
    return -(np.outer(tau, e_mu) + np.outer(beta, e_perp))  # (n, 2) N, E


def design(df, shift=None):
    s, c = np.sin(df.psi.values), np.cos(df.psi.values)
    dt = (df.t.values - T_REF) / 365.25
    cols = [s, c, df.f.values, dt * s, dt * c]
    if shift is not None:
        cols.append(shift[:, 1] * s + shift[:, 0] * c)
    return np.vstack(cols).T


def wls(X, y, e):
    W = 1 / e
    beta, *_ = np.linalg.lstsq(X * W[:, None], y * W, rcond=None)
    r = (y - X @ beta) / e
    cov = np.linalg.inv((X * W[:, None] ** 2).T @ X)
    return beta, np.sum(r**2), cov


def main():
    df = load_ccd()
    p = np.load(OUT / "parallax_best.npy")
    y, e = df.w.values, df.e.values
    b0, c0, cov0 = wls(design(df), y, e)
    print(f"{len(df)} CCD obs in {df.transit.nunique()} transits; per-CCD floor {FLOOR} mas")
    print(f"5-par: chi2={c0:.1f} dof={len(df) - 5}  plx={b0[2]:.3f}±{np.sqrt(cov0[2, 2]):.3f} mas  "
          f"pmra={b0[3]:.3f} pmdec={b0[4]:.3f} mas/yr")
    res = {}
    for sgn in (+1, -1):
        uv = u_vec(p, df.t.values, sgn)
        uu = np.hypot(uv[:, 0], uv[:, 1])
        shift = uv / (uu**2 + 2)[:, None]
        b, c, cov = wls(design(df, shift), y, e)
        res[sgn] = (b, c, cov, shift)
        print(f"u0{'+' if sgn > 0 else '-'}: chi2={c:.1f} (dchi2={c0 - c:.1f})  thetaE={b[5]:.3f}±{np.sqrt(cov[5, 5]):.3f} mas  "
              f"plx={b[2]:.3f}")
    sgn = min(res, key=lambda k: res[k][1])
    b, c, cov, shift = res[sgn]
    thE, sthE = b[5], np.sqrt(cov[5, 5])
    piE = np.hypot(p[3], p[4])
    if thE > 0:
        M = thE / (8.144 * piE)
        pirel = thE * piE
        pis = b[2]  # source parallax (mas) from the astrometric fit
        print(f"=> thetaE={thE:.3f}±{sthE:.3f} mas ({thE / sthE:.1f} sigma), piE={piE:.3f}: "
              f"M_L={M:.3f} Msun, pi_rel={pirel:.3f} mas, pi_L={pirel + pis:.3f} mas -> D_L={1 / (pirel + pis):.2f} kpc")

    # per-transit residuals vs. time for the plot (5-par model, shift model overlaid)
    df["r5"] = y - design(df) @ b0
    df["model_shift"] = thE * (shift[:, 1] * np.sin(df.psi) + shift[:, 0] * np.cos(df.psi))
    df["r_full"] = y - design(df, shift) @ b
    tr = df.groupby("transit").agg(t=("t", "mean"), r5=("r5", "mean"), rf=("r_full", "mean"),
                                   ms=("model_shift", "mean"), n=("w", "size"), e=("e", lambda x: 1 / np.sqrt(np.sum(1 / x**2))))
    tr = tr.sort_values("t")
    print(tr.assign(t=tr.t - 2450000).round(3).to_string(index=False))

    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    fig, ax = plt.subplots(2, 1, figsize=(12, 8), sharex=True)
    ax[0].errorbar(tr.t - 2450000, tr.r5, tr.e, fmt="o", c="k", label="AL residual, 5-param fit (per transit)")
    ax[0].plot(tr.t - 2450000, tr.ms, "rs", mfc="none", label=f"lensing shift model, thetaE={thE:.2f} mas")
    ax[0].axvspan(p[0] - p[2] - 2450000, p[0] + p[2] - 2450000, color="orange", alpha=.15, label="t0 ± tE")
    ax[0].axhline(0, c="0.5"); ax[0].legend(); ax[0].set(ylabel="mas")
    ax[1].errorbar(tr.t - 2450000, tr.rf, tr.e, fmt="o", c="C0"); ax[1].axhline(0, c="0.5")
    ax[1].set(xlabel="BJD-2450000", ylabel="residual after full fit [mas]")
    fig.tight_layout(); fig.savefig(OUT / "170329679884731008_astrometry.png", dpi=90)


if __name__ == "__main__":
    main()
