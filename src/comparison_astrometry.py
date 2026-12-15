"""Calibrate the astrometric-microlensing test of Gaia DR4 170329679884731008 with sky neighbours.

The internal referee (docs/review/) asked for three things, all done here with stars that share
the target's HEALPix row group in the epoch-astrometry golden sample:
  1. Transit-level noise: per-transit excess noise and same-day correlation of along-scan (AL)
     residuals, measured on comparison stars of similar magnitude.
  2. Common systematics: does a ~0.3 mas position step near 2017.7 appear in neighbours too?
  3. False-alarm rate and injection-recovery: fit the target's lensing template (fixed shape and
     direction, free thetaE) to every comparison star at its own epochs.
Then re-quote the target's thetaE significance under the calibrated noise model (GLS).

Transit-level data: CCD AL centroids (used_by_agis) of one transit are combined into a weighted
mean with raw formal errors; scan angle and parallax factor are per transit.
"""
from __future__ import annotations

import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).parent))
import astrometry_fit as af  # noqa: E402
from bulk import BulkProduct  # noqa: E402

ROOT = Path(__file__).parent.parent
OUT = ROOT / "data" / "followup"
TARGET = 170329679884731008
PRODUCT = "Golden_sample/EpochAstrometryGoldenSample"
COLS = ["source_id", "transit_id", "obs_time_tcb", "scan_pos_angle", "parallax_factor_al",
        "centroid_pos_al", "centroid_pos_error_al", "used_by_agis_al", "g_mag"]
G_RANGE = (12.5, 15.5)
MIN_TRANSITS = 40
T_STEP = 2458013.0


def fetch_neighbourhood(n_rowgroups: int = 2) -> pd.DataFrame:
    cache = OUT / "neighbour_epoch_astrometry.parquet"
    if cache.exists():
        return pd.read_parquet(cache)
    bp = BulkProduct(PRODUCT)
    (path, rg), _ = next(iter(bp.locate([TARGET]).items()))
    nrg = len(bp.footer(path))
    rgs = sorted({max(0, min(nrg - 1, rg + k)) for k in range(-(n_rowgroups // 2), n_rowgroups)})[:n_rowgroups]
    import pyarrow.parquet as pq
    from bulk import _fs
    parts = []
    with _fs.open(bp.url + path, "rb", block_size=2**20, cache_type="none") as f:
        pf_ = pq.ParquetFile(f)
        for k in rgs:
            parts.append(pf_.read_row_group(k, columns=COLS).to_pandas())
            print(f"read {path} row group {k}: {len(parts[-1])} transits")
    df = pd.concat(parts, ignore_index=True)
    df.to_parquet(cache)
    return df


def transits(g: pd.DataFrame) -> pd.DataFrame:
    """Combine CCD AL centroids per transit (raw formal errors, no floor)."""
    rows = []
    for r in g.itertuples(index=False):
        al = np.asarray(r.centroid_pos_al, float)
        e = np.asarray(r.centroid_pos_error_al, float)
        use = (np.asarray(r.used_by_agis_al, float) == 1) & np.isfinite(al) & (e > 0)
        if use.sum() < 3:
            continue
        w = 1 / e[use] ** 2
        t = np.asarray(r.obs_time_tcb, float)[use] / 86400e9 + 2455197.5
        psi = np.radians(np.asarray(r.scan_pos_angle, float)[use])
        rows.append(dict(t=t.mean(), w=np.sum(w * al[use]) / w.sum(), e=1 / np.sqrt(w.sum()),
                         psi=np.angle(np.mean(np.exp(1j * psi))), f=r.parallax_factor_al))
    return pd.DataFrame(rows).sort_values("t").reset_index(drop=True)


def cov_matrix(tr, s_ex, s_day):
    C = np.diag(tr.e.values**2 + s_ex**2)
    if s_day > 0:
        same = np.abs(tr.t.values[:, None] - tr.t.values[None, :]) < 0.5
        C = C + s_day**2 * same  # shared same-day error (random effect), incl. diagonal
    return C


def gls(X, y, C):
    L = np.linalg.cholesky(C)
    Xw, yw = np.linalg.solve(L, X), np.linalg.solve(L, y)
    beta, *_ = np.linalg.lstsq(Xw, yw, rcond=None)
    r = yw - Xw @ beta
    return beta, float(r @ r), np.linalg.inv(Xw.T @ Xw)


def shift_template(t, p, sgn=-1):
    uv = af.u_vec(p, t, sgn)
    uu = np.hypot(uv[:, 0], uv[:, 1])
    return uv / (uu**2 + 2)[:, None]


def fit_star(tr, p, s_ex=0.0, s_day=0.0, inject=0.0):
    """Return 5-par chi2, template thetaE (+err, dchi2), step (E, N, dchi2), residuals."""
    y = tr.w.values.copy()
    X5 = af.design(tr)
    sh = shift_template(tr.t.values, p)
    tmpl = sh[:, 1] * np.sin(tr.psi.values) + sh[:, 0] * np.cos(tr.psi.values)
    y = y + inject * tmpl
    C = cov_matrix(tr, s_ex, s_day)
    b0, c0, _ = gls(X5, y, C)
    b1, c1, cov1 = gls(np.column_stack([X5, tmpl]), y, C)
    H = (tr.t.values > T_STEP).astype(float)
    b2, c2, cov2 = gls(np.column_stack([X5, H * np.sin(tr.psi.values), H * np.cos(tr.psi.values)]), y, C)
    return dict(n=len(tr), chi2_5=c0, thetaE=b1[5], s_thetaE=np.sqrt(cov1[5, 5]), dchi2_lens=c0 - c1,
                step_E=b2[5], step_N=b2[6], dchi2_step=c0 - c2, resid=y - X5 @ b0)


def main():
    p = np.load(OUT / "parallax_best.npy")
    raw = fetch_neighbourhood()
    gmed = raw.groupby("source_id").g_mag.median()
    ntr = raw.groupby("source_id").size()
    comp_ids = gmed[(gmed > G_RANGE[0]) & (gmed < G_RANGE[1]) & (ntr >= MIN_TRANSITS)].index
    comp_ids = [s for s in comp_ids if s != TARGET]
    print(f"{raw.source_id.nunique()} sources in row groups; {len(comp_ids)} comparison stars "
          f"(G {G_RANGE}, >= {MIN_TRANSITS} transits)")
    tr_all = {s: transits(g) for s, g in raw[raw.source_id.isin(comp_ids + [TARGET])].groupby("source_id")}
    tr_all = {s: t for s, t in tr_all.items() if len(t) >= MIN_TRANSITS - 5}
    comp = [s for s in comp_ids if s in tr_all]

    # 1a. per-transit excess noise from 5-par fits with formal errors only
    base = {s: fit_star(tr_all[s], p) for s in comp}
    red = np.array([base[s]["chi2_5"] / (base[s]["n"] - 5) for s in comp])
    print(f"formal errors only: median transit chi2/dof = {np.median(red):.2f} (16-84%: "
          f"{np.percentile(red, 16):.2f}-{np.percentile(red, 84):.2f})")
    good = red < 3.0  # drop binaries/crowded stars (the target has 108.7/54 = 2.0 incl. its signal)
    comp = [s for s, g in zip(comp, good) if g]
    print(f"well-behaved comparison stars (chi2/dof < 3): {len(comp)}")
    # 1b. same-day shared error: mean product of 5-par residuals of distinct transits within 0.5 d
    num = []
    for s in comp:
        r, t = base[s]["resid"], tr_all[s].t.values
        i, j = np.where(np.triu(np.abs(t[:, None] - t[None, :]) < 0.5, 1))
        num += list(r[i] * r[j])
    num = np.asarray(num)
    lo, hi = np.percentile(num, [1, 99])
    s_day = float(np.sqrt(max(num[(num > lo) & (num < hi)].mean(), 0)))
    # 1a. independent per-transit excess so that median chi2/dof = 1 given s_day
    grid = np.arange(0, 0.20, 0.005)
    med = np.array([np.median([fit_star(tr_all[s], p, s_ex=x, s_day=s_day)["chi2_5"] / (base[s]["n"] - 5)
                               for s in comp[:600]]) for x in grid])
    s_ex = float(np.interp(1.0, med[::-1], grid[::-1])) if med[0] > 1 else 0.0
    print(f"calibrated: same-day shared s_day = {s_day:.3f} mas ({len(num)} pairs), independent excess "
          f"s_ex = {s_ex:.3f} mas (median chi2/dof at s_ex=0: {med[0]:.2f})")

    # 2 + 3. step and template fits on comparison stars with calibrated noise
    cal = pd.DataFrame([{**{k: v for k, v in fit_star(tr_all[s], p, s_ex, s_day).items() if k != "resid"},
                         "source_id": s, "g": gmed[s]} for s in comp])
    tgt = fit_star(tr_all[TARGET], p, s_ex, s_day)
    tgt_raw = fit_star(tr_all[TARGET], p)
    print(f"\nTARGET transit-level, formal errors: chi2_5/dof = {tgt_raw['chi2_5']:.1f}/{tgt_raw['n'] - 5}, "
          f"thetaE = {tgt_raw['thetaE']:.3f} ± {tgt_raw['s_thetaE']:.3f}")
    print(f"TARGET calibrated: chi2_5/dof = {tgt['chi2_5']:.1f}/{tgt['n'] - 5}, thetaE = {tgt['thetaE']:.3f} ± "
          f"{tgt['s_thetaE']:.3f} mas ({tgt['thetaE'] / tgt['s_thetaE']:.1f} sigma), dchi2 = {tgt['dchi2_lens']:.1f}; "
          f"step E={tgt['step_E']:+.3f} N={tgt['step_N']:+.3f} dchi2={tgt['dchi2_step']:.1f}")
    z = cal.thetaE / cal.s_thetaE
    print(f"\nComparison stars, template fit (calibrated): thetaE/sigma mean {z.mean():+.2f}, std {z.std():.2f}; "
          f"|z| >= {abs(tgt['thetaE'] / tgt['s_thetaE']):.1f}: {(z.abs() >= abs(tgt['thetaE'] / tgt['s_thetaE'])).sum()} / {len(z)}; "
          f"thetaE >= {tgt['thetaE']:.2f} mas: {(cal.thetaE >= tgt['thetaE']).sum()}")
    print(f"Comparison stars, step at {T_STEP}: mean E {cal.step_E.mean():+.3f} ± {cal.step_E.std() / np.sqrt(len(cal)):.3f}, "
          f"mean N {cal.step_N.mean():+.3f} ± {cal.step_N.std() / np.sqrt(len(cal)):.3f} mas; scatter E {cal.step_E.std():.3f}, "
          f"N {cal.step_N.std():.3f}; dchi2_step >= target's: {(cal.dchi2_step >= tgt['dchi2_step']).sum()} / {len(cal)}")

    # injection-recovery
    inj = pd.DataFrame([{"source_id": s, **{k: v for k, v in fit_star(tr_all[s], p, s_ex, s_day, inject=tgt['thetaE']).items()
                                            if k in ("thetaE", "s_thetaE")}} for s in comp])
    zi = inj.thetaE / inj.s_thetaE
    print(f"Injection of thetaE={tgt['thetaE']:.2f} mas: recovered median {inj.thetaE.median():.3f} "
          f"(16-84%: {inj.thetaE.quantile(.16):.3f}-{inj.thetaE.quantile(.84):.3f}); median z {zi.median():.1f}; "
          f"z>3 in {(zi > 3).mean():.0%}")
    cal.to_csv(OUT / "comparison_astrometry.csv", index=False)

    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    fig, ax = plt.subplots(1, 3, figsize=(16, 4.8))
    ax[0].hist(z, 30, color="0.6", label=f"{len(z)} comparison stars")
    ax[0].axvline(tgt["thetaE"] / tgt["s_thetaE"], c="r", label="target")
    ax[0].hist(zi, 30, histtype="step", color="C0", label="comparison + injected signal")
    ax[0].set(xlabel="thetaE / sigma (lensing template, calibrated noise)"); ax[0].legend()
    ax[1].scatter(cal.step_E, cal.step_N, s=8, c="0.5", label="comparison stars")
    ax[1].scatter([tgt["step_E"]], [tgt["step_N"]], c="r", s=40, label="target")
    ax[1].axhline(0, c="k", lw=.5); ax[1].axvline(0, c="k", lw=.5)
    ax[1].set(xlabel="step E [mas]", ylabel="step N [mas]", title=f"position step at BJD {T_STEP:.0f}"); ax[1].legend()
    ax[2].scatter(cal.g, cal.thetaE, s=8, c="0.5"); ax[2].scatter([gmed[TARGET]], [tgt["thetaE"]], c="r", s=40)
    ax[2].set(xlabel="G", ylabel="template thetaE [mas]")
    fig.tight_layout(); fig.savefig(OUT / "170329679884731008_comparison.png", dpi=90)


if __name__ == "__main__":
    main()
