"""Xallarap test: can orbital motion of the (red-giant) source mimic the annual-parallax signal?

Photometric model: the Earth-orbit term piE.ds(t) is replaced by a circular source orbit
    d(t) = (cos phi, sin phi cos i),  phi = 2 pi (t - t0par)/P + phi0
(rotated into N/E with node fixed at 0: only the angle relative to xi_E matters), minus its value
and derivative at t0par, scaled by the xallarap vector xi_E = (xi_N, xi_E). Free: xi_N, xi_E, phi0,
cos i at each fixed period P on a grid, plus t0, u0, tE and fluxes. 5 orbit dof vs 2 for parallax.

Physical checks for each best solution:
1. Kepler: the source semi-major axis a_s = |xi_E| * thetaE * D_S (AU) needs a companion of mass M2
   with a_s = a M2/(M1+M2), a^3 = (M1+M2) P^2  (M1 = 1.2 Msun red giant, R ~ 11.6 Rsun = 0.054 AU).
2. Gaia astrometry: the source photocentre would wobble with amplitude a_s/D_S = |xi_E| thetaE (mas)
   on the same orbit. The transit-level AL data (calibrated noise) test that wobble directly.
"""
from __future__ import annotations

import sys
from pathlib import Path

import numpy as np
from scipy.optimize import brentq, least_squares

sys.path.insert(0, str(Path(__file__).parent))
import joint_fit as jf  # noqa: E402
import parallax_fit as pf  # noqa: E402
from status import Job, log  # noqa: E402

OUT = pf.OUT
T0PAR = pf.T0PAR
THETA_E, D_S, M1 = 0.655, 1 / 0.279, 1.2


def orbit(t, P, phi0, cosi, detrend=True):
    phi = 2 * np.pi * (t - T0PAR) / P + phi0
    d = np.stack([np.cos(phi), np.sin(phi) * cosi], -1)  # (N, E), node at 0
    if detrend:
        ph0 = phi0
        d0 = np.array([np.cos(ph0), np.sin(ph0) * cosi])
        v0 = 2 * np.pi / P * np.array([-np.sin(ph0), np.cos(ph0) * cosi])
        d = d - d0 - np.outer(t - T0PAR, v0)
    return d


def resid(q, data, P):
    t0, u0, tE, xn, xe, phi0, cosi = q[:7]
    r = []
    for i, (t, m, e, _) in enumerate(data):
        mb, fs = q[7 + 2 * i], q[8 + 2 * i]
        d = orbit(t, P, phi0, cosi)
        tau = (t - t0) / tE + xn * d[:, 0] + xe * d[:, 1]
        beta = u0 + xn * d[:, 1] - xe * d[:, 0]
        A = jf.magn(np.hypot(tau, beta))
        r.append((m - (mb - 2.5 * np.log10(fs * A + 1 - fs))) / e)
    return np.concatenate(r)


def fit_P(data, P, p_ph, rng):
    lo = [2457980, -1.5, 5, -20, -20, -4 * np.pi, -1, 13, 0.05, 13, 0.05]
    hi = [2458040, 1.5, 300, 20, 20, 4 * np.pi, 1, 16, 1.2, 16, 1.2]
    best = None
    for k in range(24):
        q0 = np.r_[p_ph[0], (1 if k % 2 else -1) * abs(p_ph[1]), p_ph[2], rng.normal(0, 0.6, 2),
                   rng.uniform(-np.pi, np.pi), rng.uniform(-1, 1), p_ph[5:9]]
        q0 = np.clip(q0, np.array(lo) + 1e-6, np.array(hi) - 1e-6)
        try:
            r = least_squares(resid, q0, args=(data, P), bounds=(lo, hi), x_scale="jac", max_nfev=400)
        except Exception:  # noqa: BLE001
            continue
        c = float(r.fun @ r.fun)
        if best is None or c < best[1]:
            best = (r.x, c)
    return best


def companion_mass(a_s, P_yr):
    f = lambda m2: a_s - (M1 + m2) ** (1 / 3) * P_yr ** (2 / 3) * m2 / (M1 + m2)  # noqa: E731
    try:
        return brentq(f, 1e-4, 1e4)
    except ValueError:
        return np.inf


def astro_wobble_dchi2(J, q, P):
    """chi2 change of the transit-level astrometry when the predicted source wobble is added
    (lens shift kept free, both wobble signs tried; positive = data disfavour the wobble)."""
    t = J.tr.t.values
    d = orbit(t, P, q[5], q[6], detrend=False)
    xi = np.array([q[3], q[4]])
    # source displacement in units of thetaE: same orbit, amplitude |xi|, rotated so that its
    # projection onto the lensing frame reproduces (xi.d, xi x d)
    amp = THETA_E * np.hypot(*xi)
    ang = np.arctan2(xi[1], xi[0])
    rot = np.array([[np.cos(ang), -np.sin(ang)], [np.sin(ang), np.cos(ang)]])
    w_ne = amp * d @ rot.T  # (N, E) mas
    w_al = w_ne[:, 1] * J.s + w_ne[:, 0] * J.c
    base = J.yw - THETA_E * (J.P @ (J.Linv @ J.shift_al(J.p_ref)))
    c0 = float(base @ base)
    out = []
    for sgn in (+1, -1):
        r = base - sgn * (J.P @ (J.Linv @ w_al))
        out.append(float(r @ r) - c0)
    return min(out), amp


def main():
    data = pf.load()
    p_ph = np.load(OUT / "parallax_best.npy")
    rng = np.random.default_rng(3)
    c_par = float(np.sum(pf.resid(p_ph, data) ** 2))
    q_std, c_std = pf.fit(data, p_ph, parallax=False)
    log("xallarap", f"reference: standard PSPL chi2 {c_std:.1f}, annual parallax chi2 {c_par:.1f} (2 extra dof)")
    J = jf.Joint()
    J.p_ref = np.r_[p_ph[0], -p_ph[1], p_ph[2:9], THETA_E]
    periods = np.unique(np.r_[np.geomspace(10, 3000, 46), 365.25])
    job = Job("xallarap", len(periods), "free-period source-orbit fits (24 starts per period)")
    rows = []
    for k, P in enumerate(periods):
        q, c = fit_P(data, P, p_ph, rng)
        xi = np.hypot(q[3], q[4])
        a_s = xi * THETA_E * D_S
        m2 = companion_mass(a_s, P / 365.25)
        a_tot = (M1 + m2) ** (1 / 3) * (P / 365.25) ** (2 / 3) if np.isfinite(m2) else np.nan
        dchi_ast, wob = astro_wobble_dchi2(J, q, P)
        rows.append(dict(P=P, chi2=c, dchi2_vs_parallax=c - c_par, xi=xi, a_s_AU=a_s, M2=m2, a_AU=a_tot,
                         wobble_mas=wob, astro_dchi2_wobble=dchi_ast))
        log("xallarap", f"P={P:7.1f} d chi2={c:6.1f} (vs parallax {c - c_par:+6.1f}) |xi|={xi:.3f} a_s={a_s:.2f} AU "
                        f"M2={m2:.2f} Msun wobble={wob:.3f} mas astro dchi2={dchi_ast:+.1f}")
        job.update(k + 1, best_chi2=f"{min(r['chi2'] for r in rows):.1f}")
    import pandas as pd
    df = pd.DataFrame(rows)
    df.to_csv(OUT / "xallarap_scan.csv", index=False)
    b = df.loc[df.chi2.idxmin()]
    job.finish(f"best P={b.P:.0f} d chi2={b.chi2:.1f} (parallax {c_par:.1f}); results data/followup/xallarap_scan.csv")

    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    fig, ax = plt.subplots(2, 1, figsize=(10, 7), sharex=True)
    ax[0].semilogx(df.P, df.chi2, "o-"); ax[0].axhline(c_par, c="r", label="annual parallax (2 params)")
    ax[0].axhline(c_std, c="0.5", ls="--", label="no parallax/xallarap"); ax[0].axvline(365.25, c="r", ls=":")
    ax[0].set(ylabel="photometric chi2", title="xallarap (5 orbit params) vs period"); ax[0].legend()
    ax[1].semilogx(df.P, df.astro_dchi2_wobble, "o-", c="C1")
    ax[1].axhline(0, c="k", lw=.5)
    ax[1].set(xlabel="source orbital period [d]", ylabel="astrometric dchi2 from predicted source wobble")
    fig.tight_layout(); fig.savefig(OUT / "170329679884731008_xallarap.png", dpi=90)


if __name__ == "__main__":
    main()
