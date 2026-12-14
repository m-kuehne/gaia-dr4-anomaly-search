"""ASAS-SN Sky Patrol V3 long-baseline check for search candidates (2012-2026).

Microlensing by a single lens happens once; most impostors (Be/YSO outbursts, irregular
variables) brighten again. For each candidate: find the nearest V3 star within 5" (cone API),
download its light curve (cached), bin it in 15-d bins per band, and measure
  as_event   brightening in the Gaia event window |t - t0| < tE (confirms the event if covered)
  as_repeat  largest sustained brightening (3-bin running median) outside |t - t0| > 3 tE
  as_noise   robust scatter of the out-of-window bins
relative to the Gaia event amplitude dm_event. Flag `asassn_repeat` when an out-of-window
brightening reaches half the Gaia amplitude and 5 times the bin noise, and `asassn_variable`
when the out-of-window scatter exceeds 0.03 mag and 30% of the Gaia amplitude.
ASAS-SN's 8" pixels blend more light, so its amplitudes are diluted: the comparison is
conservative (a real repeat looks smaller in ASAS-SN than it would in Gaia).
"""
from __future__ import annotations

import io
import time
from pathlib import Path

import numpy as np
import pandas as pd
import requests

ROOT = Path(__file__).parent.parent
CACHE = ROOT / "data" / "search" / "triage" / "asassn"
API = "https://asassn-v3.ifa.hawaii.edu/v3/r/db0f41e10a70de2f/stars"
UA = {"User-Agent": "gaia-dr4-anomaly-search (research script)"}


def _get(url, timeout=180):
    for k in range(3):
        try:
            r = requests.get(url, headers=UA, timeout=timeout)
            if r.status_code == 200:
                return r.text
        except requests.RequestException:
            pass
        time.sleep(5 * (k + 1))
    return None


def fetch(sid: int, ra: float, dec: float) -> pd.DataFrame | None:
    CACHE.mkdir(parents=True, exist_ok=True)
    f = CACHE / f"{sid}.csv"
    miss = CACHE / f"{sid}.none"
    if f.exists():
        return pd.read_csv(f, comment="#")
    if miss.exists():
        return None
    txt = _get(f"{API}/cone?ra={ra}&dec={dec}&r=5&format=csv&limit=10", 60)
    if txt is None:
        return None
    cone = pd.read_csv(io.StringIO(txt), comment="#")
    if cone.empty:
        miss.write_text("no V3 star within 5 arcsec")
        return None
    aid = int(cone.sort_values("sep_arcsec").star_id.iloc[0])
    lc = _get(f"{API}/{aid}/lc?format=csv")
    if lc is None:
        return None
    f.write_text(f"# asassn_v3_id {aid}\n" + lc, encoding="utf-8")
    time.sleep(1)  # be polite to the service
    return pd.read_csv(f, comment="#")


def _bins(t, m, width=15.0):
    k = np.floor((t - t.min()) / width)
    d = pd.DataFrame(dict(k=k, t=t, m=m)).groupby("k")
    n = d.m.count()
    ok = (n >= 3).values
    return d.t.mean().values[ok], d.m.median().values[ok], (1.2533 * d.m.std() / np.sqrt(n)).values[ok]


def measure(a: pd.DataFrame, t0: float, tE: float, dm_event: float) -> dict:
    a = a[(a.detected == 1) & ((a.quality & 0x0613) == 0) & (a.mag_err < 0.25)]
    best = dict(as_n=len(a), as_event=np.nan, as_repeat=np.nan, as_noise=np.nan, as_repeat_t=np.nan, as_band="")
    for band in ("g", "V"):
        b = a[a.band == band]
        if len(b) < 50:
            continue
        t, m, e = _bins(b.bjd.values, b.mag.values)
        out = np.abs(t - t0) > 3 * tE
        if out.sum() < 10:
            continue
        base = np.median(m[out])
        dm = base - m  # positive = brighter
        noise = 1.4826 * np.median(np.abs(dm[out] - np.median(dm[out])))
        sm = pd.Series(dm).rolling(3, center=True).median().values
        smo = np.where(out, sm, np.nan)
        rep = np.nanmax(smo) if np.isfinite(smo).any() else np.nan
        inn = np.abs(t - t0) < tE
        ev = np.nanmax(sm[inn]) if inn.sum() >= 3 and np.isfinite(sm[inn]).any() else np.nan
        # keep the band with the most out-of-window coverage
        if not best["as_band"] or out.sum() > best.get("_nout", 0):
            best.update(as_event=ev, as_repeat=rep, as_noise=noise, as_band=band, _nout=int(out.sum()),
                        as_repeat_t=float(t[np.nanargmax(smo)]) if np.isfinite(rep) else np.nan)
    best.pop("_nout", None)
    best["asassn_repeat"] = bool(np.isfinite(best["as_repeat"]) and best["as_repeat"] > 0.5 * dm_event
                                 and best["as_repeat"] > 5 * best["as_noise"])
    # irregular variables: baseline scatter large compared with the event itself
    best["asassn_variable"] = bool(np.isfinite(best["as_noise"]) and best["as_noise"] > 0.3 * dm_event
                                   and best["as_noise"] > 0.03)
    return best


def check(c: pd.DataFrame, g_max: float = 15.5, max_new: int = 40) -> pd.DataFrame:
    """c needs source_id, ra, dec, t0 (Gaia time), tE, fs, amax, g_med."""
    rows, n_new = [], 0
    for r in c[c.g_med < g_max].itertuples(index=False):
        cached = (CACHE / f"{r.source_id}.csv").exists() or (CACHE / f"{r.source_id}.none").exists()
        if not cached:
            if n_new >= max_new:
                continue
            n_new += 1
        a = fetch(r.source_id, r.ra, r.dec)
        if a is None:
            continue
        dm_event = 2.5 * np.log10(r.fs * r.amax + 1 - r.fs)
        rows.append(dict(source_id=r.source_id, dm_event=dm_event,
                         **measure(a, r.t0 + 2455197.5, r.tE, dm_event)))
    return pd.DataFrame(rows)
