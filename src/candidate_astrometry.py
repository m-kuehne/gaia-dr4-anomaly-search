"""Astrometric microlensing test for a search candidate, calibrated on its neighbours.

Usage: python src/candidate_astrometry.py <gaia_source_id> <ra> <dec>
Uses the trajectory (t0, u0, tE, piE) of the photometric parallax fit in
data/followup/cand/<sid>_fit.json. The lens direction is left free: the centroid shift
theta_E * u/(u^2+2) is linear in (theta_E cos phi, theta_E sin phi), so the test adds two
linear templates to the 5-parameter astrometric model. The same templates are fitted to all
well-behaved stars in the same Golden-sample row group(s) to get the null distribution.
"""
from __future__ import annotations

import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).parent))
import astrometry_fit as af  # noqa: E402
import comparison_astrometry as ca  # noqa: E402
from candidate_fit import sun_offset  # noqa: E402

OUT = Path(__file__).parent.parent / "data" / "followup" / "cand"
S_EX, S_DAY = 0.023, 0.006


def fetch(sid):
    cache = OUT / f"{sid}_epoch_astrometry.parquet"
    if cache.exists():
        return pd.read_parquet(cache)
    from bulk import BulkProduct, _fs
    import pyarrow.parquet as pq
    bp = BulkProduct(ca.PRODUCT)
    (path, rg), _ = next(iter(bp.locate([sid]).items()))
    with _fs.open(bp.url + path, "rb", block_size=2**20, cache_type="none") as f:
        df = pq.ParquetFile(f).read_row_group(rg, columns=ca.COLS).to_pandas()
    df.to_parquet(cache)
    return df


def templates(tr, p, ra, dec):
    t = tr.t.values
    ds = sun_offset(t, ra, dec, p["t0"])
    tau = (t - p["t0"]) / p["tE"] + p["piEN"] * ds[:, 0] + p["piEE"] * ds[:, 1]
    beta = p["u0"] + p["piEN"] * ds[:, 1] - p["piEE"] * ds[:, 0]
    D = tau**2 + beta**2 + 2
    s, c = np.sin(tr.psi.values), np.cos(tr.psi.values)
    # a = thetaE cos(phi), b = thetaE sin(phi); shift_N = -(a tau - b beta)/D, shift_E = -(b tau + a beta)/D
    Ta = (-(tau / D)) * c + (-(beta / D)) * s
    Tb = (beta / D) * c + (-(tau / D)) * s
    return np.column_stack([Ta, Tb])


def test(tr, T):
    X5 = af.design(tr)
    C = ca.cov_matrix(tr, S_EX, S_DAY)
    _, c0, _ = ca.gls(X5, tr.w.values, C)
    b, c1, cov = ca.gls(np.column_stack([X5, T]), tr.w.values, C)
    th = np.hypot(b[5], b[6])
    return dict(n=len(tr), chi2nu=c0 / (len(tr) - 5), dchi2=c0 - c1, thetaE=th,
                phi=np.degrees(np.arctan2(b[6], b[5])), cov=cov[5:, 5:])


def main(sid, ra, dec):
    p = json.loads((OUT / f"{sid}_fit.json").read_text())["parallax"]
    raw = fetch(sid)
    gmed = raw.groupby("source_id").g_mag.median()
    g0 = gmed[sid]
    trs = {s: ca.transits(g) for s, g in raw.groupby("source_id")
           if abs(gmed[s] - g0) < 1.5 and len(g) >= 30}
    res = {s: test(tr, templates(tr, p, ra, dec)) for s, tr in trs.items() if len(tr) >= 30}
    r0 = res.pop(sid)
    nb = pd.DataFrame(res).T
    good = nb[nb.chi2nu.astype(float) < 3]
    d = good.dchi2.astype(float).values
    th = good.thetaE.astype(float).values
    frac = np.mean(d >= r0["dchi2"])
    e = np.sqrt(np.linalg.eigvalsh(r0["cov"]).mean())
    print(f"{sid}: {r0['n']} transits, 5-par chi2/dof {r0['chi2nu']:.2f}")
    print(f"  free-direction lens template: thetaE {r0['thetaE']:.3f} mas (+-{e:.3f}), phi {r0['phi']:.0f} deg, dchi2 {r0['dchi2']:.1f}")
    print(f"  neighbours (|dG|<1.5, chi2/dof<3): {len(good)}; dchi2 median {np.median(d):.1f}, 95% {np.percentile(d, 95):.1f}, "
          f"99% {np.percentile(d, 99):.1f}; fraction >= target {frac:.3f}; thetaE 95% {np.percentile(th, 95):.3f} mas")
    out = dict(sid=sid, n=r0["n"], chi2nu=r0["chi2nu"], thetaE=r0["thetaE"], s_thetaE=e, dchi2=r0["dchi2"],
               n_neigh=len(good), frac_neigh_ge=frac, neigh_dchi2_p95=float(np.percentile(d, 95)))
    (OUT / f"{sid}_astrometry.json").write_text(json.dumps(out, indent=1, default=float))


if __name__ == "__main__":
    main(int(sys.argv[1]), float(sys.argv[2]), float(sys.argv[3]))
