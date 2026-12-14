"""Follow-up of a lens_search candidate: Gaia DR4 G/BP/RP + ASAS-SN V/g light curves.

Usage: python src/candidate_followup.py <gaia_source_id> <asassn_v3_star_id>
Needs data/lc/<sid>.parquet (fetched by triage) and data/followup/cand/asassn_<id>.csv
(https://asassn-v3.ifa.hawaii.edu/v3/r/<serve>/stars/<id>/lc?format=csv).
Writes data/followup/cand/<sid>_overview.png and prints per-season ASAS-SN statistics.
"""
from __future__ import annotations

import sys
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).parent.parent
OUT = ROOT / "data" / "followup" / "cand"
OFF = 2455197.5


def load_asassn(aid):
    a = pd.read_csv(OUT / f"asassn_{aid}.csv", comment="#")
    a = a[(a.detected == 1) & ((a.quality & 0x0613) == 0) & (a.mag_err < 0.25)]
    return a


def binned(t, m, width=15.0):
    if len(t) == 0:
        return np.array([]), np.array([]), np.array([])
    k = np.floor((t - t.min()) / width)
    d = pd.DataFrame(dict(k=k, t=t, m=m)).groupby("k")
    n = d.m.count()
    ok = n >= 3
    return d.t.mean()[ok].values, d.m.median()[ok].values, (1.2533 * d.m.std() / np.sqrt(n))[ok].values


def main(sid: int, aid: int, t0=None, tE=None):
    g = pd.read_parquet(ROOT / "data" / "lc" / f"{sid}.parquet")
    a = load_asassn(aid)
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    fig, ax = plt.subplots(2, 1, figsize=(13, 8))
    gm = g[np.isfinite(g.g_mag)]
    gt = gm.g_obs_time.values + OFF
    base_g = np.median(gm.g_mag)
    for k, band, col in ((0, "V", "C2"), (1, "g", "C1")):
        b = a[a.band == band]
        tb, mb, eb = binned(b.bjd.values, b.mag.values)
        if len(tb) == 0:
            continue
        base = np.median(b.mag)
        print(f"ASAS-SN {band}: {len(b)} points, {b.bjd.min() - 2450000:.0f}-{b.bjd.max() - 2450000:.0f}, median {base:.3f}, "
              f"rms of 15-d bins {np.std(mb):.3f}")
        for axx in ax:
            axx.errorbar(tb - 2450000, mb - base, eb, fmt="o", ms=3, c=col, label=f"ASAS-SN {band} (15-d bins)")
    for axx in ax:
        axx.plot(gt - 2450000, gm.g_mag - base_g, "k.", ms=5, label="Gaia G")
        axx.invert_yaxis(); axx.set_ylabel("mag - median"); axx.axhline(0, c="0.6", lw=0.7)
    ax[0].legend(fontsize=8); ax[0].set_title(f"Gaia DR4 {sid} / ASAS-SN V3 {aid}")
    if t0 is not None:
        ax[1].set_xlim(t0 - 2450000 - 4 * tE, t0 - 2450000 + 4 * tE)
    ax[1].set_xlabel("BJD - 2450000")
    fig.tight_layout(); fig.savefig(OUT / f"{sid}_overview.png", dpi=85)
    # season statistics of ASAS-SN V/g (median per ~year) to see repeats
    for band in ("V", "g"):
        b = a[a.band == band]
        if len(b):
            yr = np.floor((b.bjd - 2451544.5) / 365.25 + 2000).astype(int)
            print(band, b.groupby(yr).mag.agg(["count", "median", "min"]).round(3).T.to_string())


if __name__ == "__main__":
    sid, aid = int(sys.argv[1]), int(sys.argv[2])
    t0 = float(sys.argv[3]) if len(sys.argv) > 3 else None
    tE = float(sys.argv[4]) if len(sys.argv) > 4 else None
    main(sid, aid, t0, tE)
