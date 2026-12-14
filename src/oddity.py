"""Per-file 'anything weird' statistics and a dimming detector, run on the same in-memory Gaia G
epoch photometry the lensing search streams (no extra download).

For every source kept by the search (>= 30 epochs, G < 19.5), from G magnitudes:
  gmed, sig        median and robust scatter (1.4826 MAD)
  s_int            intrinsic scatter beyond the formal errors
  skew             moment skewness (< 0: brightenings dominate, > 0: dimmings dominate)
  eta              von Neumann ratio in time order (small = smooth, slow variation)
  amp_up, amp_dn   2nd-brightest / 2nd-faintest epoch relative to the median (mag)
  n_brt, n_dim     epochs more than 4 sigma (and 0.1 mag) brighter / fainter than the median
Only extreme sources are kept (data/search/odd/<file>.parquet):
  amp_up > 1 | amp_dn > 0.5 | (|skew| > 3 and >= 3 deviant epochs) | (eta < 0.3 and s_int > 0.05)
Dimming events (stars that fade for a while: dust clouds, disks, eclipses by dark companions):
  >= 4 dim epochs, amp_dn > 0.2, dim epochs in <= 2 episodes (gaps > 60 d), main episode >= 3
  epochs spanning >= 15 d, and <= 30% of all epochs dim (not a generally faint/noisy star).
  Their G light curves go to data/search/lc_dim/<file>.parquet; flag 'dim_event' in the table.
"""
from __future__ import annotations

from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).parent.parent
ODD = ROOT / "data" / "search" / "odd"
LCD = ROOT / "data" / "search" / "lc_dim"
ZP = 25.6874


def run(sid, t, f, e, name: str) -> dict:
    """sid, t, f, e: flat arrays, already restricted to the sources the search keeps."""
    ODD.mkdir(parents=True, exist_ok=True)
    LCD.mkdir(parents=True, exist_ok=True)
    o = np.lexsort((t, sid))
    sid, t, f, e = sid[o], t[o], f[o], e[o]
    m = ZP - 2.5 * np.log10(f)
    em = 1.0857 * e / f
    # duplicate transits (two G values for one instant, typically a spurious faint twin without BP/RP):
    # both copies are excluded from the extremes and deviant-epoch counts
    tw = np.zeros(len(t), bool)
    dup = (np.diff(t) < 0.01) & (sid[1:] == sid[:-1])
    tw[1:] |= dup
    tw[:-1] |= dup
    uniq, start, cnt = np.unique(sid, return_index=True, return_counts=True)
    gi = np.repeat(np.arange(len(uniq)), cnt)
    s_m = pd.Series(m)
    med = s_m.groupby(gi).median().values
    dev = m - med[gi]
    sig = 1.4826 * pd.Series(np.abs(dev)).groupby(gi).median().values
    merr = pd.Series(em).groupby(gi).median().values
    s_int = np.sqrt(np.maximum(sig**2 - merr**2, 0))
    # moments
    mean = np.add.reduceat(m, start) / cnt
    d = m - mean[gi]
    var = np.add.reduceat(d**2, start) / cnt
    skew = (np.add.reduceat(d**3, start) / cnt) / np.maximum(var, 1e-12) ** 1.5
    # von Neumann ratio (time-ordered)
    dd = np.diff(m) ** 2
    same = gi[1:] == gi[:-1]
    num = np.bincount(gi[1:][same], weights=dd[same], minlength=len(uniq))
    eta = num / np.maximum((cnt - 1) * var, 1e-12)
    # 2nd extremes
    m_x = m.copy()
    m_x[tw] = med[gi][tw]
    o2 = np.lexsort((m_x, gi))
    ms = m_x[o2]
    amp_up = med - ms[start + 1]
    amp_dn = ms[start + cnt - 2] - med
    # deviant epochs
    noise = np.sqrt(em**2 + s_int[gi] ** 2)
    brt = (-dev > np.maximum(4 * noise, 0.1)) & ~tw
    dim = (dev > np.maximum(4 * noise, 0.1)) & ~tw
    n_brt = np.bincount(gi, weights=brt, minlength=len(uniq)).astype(int)
    n_dim = np.bincount(gi, weights=dim, minlength=len(uniq)).astype(int)
    st = pd.DataFrame(dict(source_id=uniq, n=cnt, gmed=med, sig=sig, s_int=s_int, skew=skew, eta=eta,
                           amp_up=amp_up, amp_dn=amp_dn, n_brt=n_brt, n_dim=n_dim))
    # dimming episodes (python loop only over the few sources with several dim epochs)
    st["dim_event"] = False
    st["dim_span"] = np.nan
    cand = np.nonzero((n_dim >= 4) & (amp_dn > 0.2) & (n_dim <= 0.3 * cnt))[0]
    for i in cand:
        sl = slice(start[i], start[i] + cnt[i])
        td = t[sl][dim[sl]]
        cut = np.nonzero(np.diff(td) > 60)[0]
        eps = np.split(td, cut + 1)
        main = max(eps, key=len)
        span = main[-1] - main[0]
        if len(eps) <= 2 and len(main) >= 3 and span >= 15:
            st.loc[i, "dim_event"] = True
            st.loc[i, "dim_span"] = span
    keep = ((st.amp_up > 1) | (st.amp_dn > 0.5) | ((st["skew"].abs() > 3) & ((st.n_brt + st.n_dim) >= 3))
            | ((st.eta < 0.3) & (st.s_int > 0.05)) | st.dim_event)
    odd = st[keep]
    if len(odd):
        odd.to_parquet(ODD / f"{name}.parquet")
    dims = st.source_id[st.dim_event].values
    if len(dims):
        mm = np.isin(sid, dims)
        pd.DataFrame(dict(source_id=sid[mm], t=t[mm], f=f[mm], e=e[mm])).to_parquet(LCD / f"{name}.parquet")
    return dict(n_odd=int(len(odd)), n_dim_event=int(len(dims)), n_src=int(len(uniq)))
