"""Joint photometric + astrometric microlensing fit (MCMC) for Gaia DR4 170329679884731008.

Data
- Photometry: ASAS-SN V + Gaia G (as in parallax_fit.load), PSPL + annual parallax (geocentric, t0par 2458012).
- Astrometry: Gaia DR4 epoch astrometry, transit level (CCDs combined), with the noise model calibrated
  on 3,489 neighbours (comparison_astrometry.py): s_ex = 0.023 mas independent + s_day = 0.006 mas
  shared within a day.

Model parameters: t0, u0, tE, piE_N, piE_E, mb_V, fs_V, mb_G, fs_G, thetaE.
The 5 astrometric parameters (position, parallax, proper motion) enter linearly with a design matrix
that does not depend on the lens parameters, so they are marginalised exactly (projected out).
Trajectory convention (Gould 2004): tau = (t-t0)/tE + piE.ds, beta = u0 + piE x ds.
The centroid shift (dark lens) is thetaE * u / (u^2 + 2) along the source-minus-lens vector.
Both u0 signs are sampled separately.
"""
from __future__ import annotations

import sys
from pathlib import Path

import emcee
import numpy as np
from scipy.optimize import least_squares

sys.path.insert(0, str(Path(__file__).parent))
import astrometry_fit as af  # noqa: E402
import comparison_astrometry as ca  # noqa: E402
import parallax_fit as pf  # noqa: E402
from status import Job, log  # noqa: E402

OUT = pf.OUT
KAPPA = 8.144
S_EX, S_DAY = 0.023, 0.006
PLX_S, PLX_S_ERR = 0.279, np.hypot(0.015, 0.010)  # catalogue + zero-point allowance
NAMES = ["t0", "u0", "tE", "piEN", "piEE", "mb_V", "fs_V", "mb_G", "fs_G", "thetaE"]
LO = np.array([2457980, -1.5, 5, -3, -3, 13, 0.05, 13, 0.05, 0.0])
HI = np.array([2458040, 1.5, 300, 3, 3, 16, 1.2, 16, 1.2, 5.0])


def traj(p, t, ds):
    t0, u0, tE, pn, pe = p[:5]
    tau = (t - t0) / tE + pn * ds[:, 0] + pe * ds[:, 1]
    beta = u0 + pn * ds[:, 1] - pe * ds[:, 0]
    return tau, beta


def magn(u):
    return (u**2 + 2) / (u * np.sqrt(u**2 + 4))


class Joint:
    def __init__(self):
        self.phot = pf.load()
        raw = ca.fetch_neighbourhood()
        tr = ca.transits(raw[raw.source_id == ca.TARGET])
        self.tr = tr
        self.ds_ast = pf.sun_offset(tr.t.values)
        C = ca.cov_matrix(tr, S_EX, S_DAY)
        L = np.linalg.cholesky(C)
        self.Linv = np.linalg.inv(L)
        Xw = self.Linv @ af.design(tr)
        Q, _ = np.linalg.qr(Xw)
        self.P = np.eye(len(tr)) - Q @ Q.T  # projector removing the 5 linear astrometric parameters
        self.yw = self.P @ (self.Linv @ tr.w.values)
        self.s, self.c = np.sin(tr.psi.values), np.cos(tr.psi.values)

    def shift_al(self, p):
        tau, beta = traj(p, self.tr.t.values, self.ds_ast)
        pn, pe = p[3], p[4]
        pie = np.hypot(pn, pe)
        e_mu = np.array([pn, pe]) / pie
        e_perp = np.array([-e_mu[1], e_mu[0]])
        u_vec = -(np.outer(tau, e_mu) + np.outer(beta, e_perp))  # source - lens, (N, E)
        uu = np.hypot(tau, beta)
        sh = u_vec / (uu**2 + 2)[:, None]
        return sh[:, 1] * self.s + sh[:, 0] * self.c

    def resid(self, p):
        r = []
        for i, (t, m, e, ds) in enumerate(self.phot):
            mb, fs = p[5 + 2 * i], p[6 + 2 * i]
            tau, beta = traj(p, t, ds)
            A = magn(np.hypot(tau, beta))
            r.append((m - (mb - 2.5 * np.log10(fs * A + 1 - fs))) / e)
        tw = self.P @ (self.Linv @ self.shift_al(p))
        r.append(self.yw - p[9] * tw)
        return np.concatenate(r)

    def chi2_parts(self, p):
        r = self.resid(p)
        n = sum(len(d[0]) for d in self.phot)
        return float(r[:n] @ r[:n]), float(r[n:] @ r[n:])

    def logp(self, p, sign):
        if np.any(p < LO) or np.any(p > HI) or np.sign(p[1]) != sign or abs(p[1]) < 1e-4:
            return -np.inf
        r = self.resid(p)
        return -0.5 * float(r @ r)


def main(nwalk=40, nstep=10000, burn=3000):
    J = Joint()
    p_ph = np.load(OUT / "parallax_best.npy")
    log("joint", f"data: {sum(len(d[0]) for d in J.phot)} photometric points, {len(J.tr)} astrometric transits")
    results = {}
    for sign in (+1, -1):
        p0 = np.r_[p_ph[0], -sign * 0 + sign * abs(p_ph[1]), p_ph[2:9], 0.65]
        best = None
        for pn0, pe0 in [(p_ph[3], p_ph[4]), (-p_ph[3], p_ph[4]), (0.3, -0.5), (-0.4, -0.4)]:
            q = p0.copy(); q[3], q[4] = pn0, pe0
            q = np.clip(q, LO + 1e-6, HI - 1e-6)
            lo, hi = LO.copy(), HI.copy()
            if sign > 0:
                lo[1] = 1e-4
            else:
                hi[1] = -1e-4
            r = least_squares(J.resid, q, bounds=(lo, hi), x_scale="jac")
            c = float(r.fun @ r.fun)
            if best is None or c < best[1]:
                best = (r.x, c)
        pbest, cbest = best
        cph, cas = J.chi2_parts(pbest)
        q0 = pbest.copy(); q0[9] = 0.0
        cph0, cas0 = J.chi2_parts(q0)
        log("joint", f"u0{'+' if sign > 0 else '-'} max-likelihood: chi2 = {cbest:.1f} (phot {cph:.1f}, astro {cas:.1f}); "
                     + " ".join(f"{n}={v:.4g}" for n, v in zip(NAMES, pbest))
                     + f"; astro chi2 with thetaE=0: {cas0:.1f}")
        # MCMC
        ndim = len(NAMES)
        scale = np.array([0.5, 0.005, 1.0, 0.05, 0.03, 0.003, 0.03, 0.003, 0.03, 0.08])  # ~posterior widths
        start = pbest + 0.3 * scale * np.random.randn(nwalk, ndim)
        start = np.clip(start, LO + 1e-6, HI - 1e-6)
        start[:, 1] = sign * np.abs(start[:, 1])
        sampler = emcee.EnsembleSampler(nwalk, ndim, J.logp, args=(sign,))
        job = Job(f"joint_mcmc_u0{'p' if sign > 0 else 'm'}", nstep, f"emcee {nwalk} walkers x {nstep} steps")
        for k, _ in enumerate(sampler.sample(start, iterations=nstep)):
            if (k + 1) % 250 == 0:
                job.update(k + 1, acc=f"{np.mean(sampler.acceptance_fraction):.2f}")
        acc = sampler.acceptance_fraction
        good = acc > 0.5 * np.median(acc)  # drop stuck walkers
        chain = sampler.get_chain(discard=burn, thin=10)[:, good].reshape(-1, ndim)
        lp = sampler.get_log_prob(discard=burn, thin=10)[:, good].reshape(-1)
        log("joint", f"walkers kept {good.sum()}/{nwalk} (acceptance median {np.median(acc):.2f})")
        try:
            tau = np.max(sampler.get_autocorr_time(discard=burn, quiet=True))
        except Exception:  # noqa: BLE001
            tau = np.nan
        job.finish(f"autocorr {tau:.0f} steps, {len(chain)} samples, best chi2 {-2 * lp.max():.1f}")
        results[sign] = (chain, lp, cbest)
        np.save(OUT / f"joint_chain_u0{'p' if sign > 0 else 'm'}.npy", chain)

    # derived quantities from the preferred u0 sign
    sign = min(results, key=lambda s: results[s][2])
    other = -sign
    log("joint", f"preferred u0 sign {'+' if sign > 0 else '-'}: chi2 {results[sign][2]:.1f} vs {results[other][2]:.1f}")
    rng = np.random.default_rng(1)
    lines = []
    for s in (sign, other):
        ch = results[s][0]
        piE = np.hypot(ch[:, 3], ch[:, 4])
        thE = ch[:, 9]
        M = thE / (KAPPA * piE)
        pirel = thE * piE
        pis = rng.normal(PLX_S, PLX_S_ERR, len(ch))
        DL = 1 / (pirel + pis)
        mu = thE / ch[:, 2] * 365.25
        phi = np.degrees(np.arctan2(ch[:, 4], ch[:, 3])) % 360
        lines.append(f"\n=== u0 {'+' if s > 0 else '-'} (min chi2 {results[s][2]:.1f}) ===")
        for name, x in list(zip(NAMES, ch.T)) + [("|piE|", piE), ("PA(piE) deg", phi), ("M_L [Msun]", M),
                                               ("D_L [kpc]", DL), ("pi_rel [mas]", pirel), ("mu_rel [mas/yr]", mu)]:
            q = np.percentile(x, [2.5, 16, 50, 84, 97.5])
            lines.append(f"{name:16s} {q[2]:.4g}  (68%: {q[1]:.4g} - {q[3]:.4g};  95%: {q[0]:.4g} - {q[4]:.4g})")
        lines.append(f"thetaE > 0 detection: posterior mean/std = {thE.mean() / thE.std():.1f}")
    txt = "\n".join(lines)
    (OUT / "joint_fit_summary.txt").write_text(txt)
    for ln in txt.splitlines():
        if ln.strip():
            log("joint", ln)

    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    ch = results[sign][0]
    piE = np.hypot(ch[:, 3], ch[:, 4])
    M = ch[:, 9] / (KAPPA * piE)
    DL = 1 / (ch[:, 9] * piE + rng.normal(PLX_S, PLX_S_ERR, len(ch)))
    fig, ax = plt.subplots(1, 4, figsize=(18, 4.2))
    ax[0].plot(ch[::5, 4], ch[::5, 3], ",", alpha=.3); ax[0].set(xlabel="piE_E", ylabel="piE_N", title="microlens parallax")
    ax[1].hist(ch[:, 9], 60); ax[1].set(xlabel="thetaE [mas]")
    ax[2].hist(M, np.linspace(0, 0.6, 61)); ax[2].set(xlabel="lens mass [Msun]")
    ax[3].hist(DL, np.linspace(0, 3.6, 61)); ax[3].set(xlabel="lens distance [kpc]")
    fig.suptitle(f"Joint photometric + astrometric fit, u0 {'+' if sign > 0 else '-'} (calibrated astrometric noise)")
    fig.tight_layout(); fig.savefig(OUT / "170329679884731008_joint.png", dpi=90)
    log("joint", "plot: data/followup/170329679884731008_joint.png, summary: data/followup/joint_fit_summary.txt")


if __name__ == "__main__":
    main()
