"""Same-scan systematics test for a dimming or brightening.

For each epoch of the target that deviates (|dm| > thr), take all other stars in the same bulk
EpochPhotometry file (same sky region) observed within +-0.01 d (same scan), with G 16-20.5, and
report their median deviation from their own median and the fraction deviating by > 0.3 mag in
the same sense. A real event in the target leaves its scan-mates unaffected.

usage: python src/same_scan.py <source_id> <bulk path, e.g. data/region=0301/sector_001/EpochPhotometry_0301_001_008.parquet> [thr]
"""
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import pyarrow.parquet as pq

sys.path.insert(0, str(Path(__file__).resolve().parent))
from bulk import BulkProduct, _fs  # noqa: E402

ZP = 25.6874


def run(sid: int, path: str, thr: float = 0.3):
    bp = BulkProduct("Photometry/EpochPhotometry")
    with _fs.open(bp.url + path, "rb", block_size=2**20, cache_type="none") as f:
        tb = pq.ParquetFile(f).read(columns=["source_id", "g_obs_time", "g_flux"])
    df = tb.to_pandas()
    df = df[np.isfinite(df.g_obs_time) & (df.g_flux > 0)]
    df["m"] = ZP - 2.5 * np.log10(df.g_flux)
    g = df.groupby("source_id").m
    df["med"] = g.transform("median"); df["n"] = g.transform("size")
    df["d"] = df.m - df.med
    tgt = df[df.source_id == sid]
    oth = df[(df.source_id != sid) & (df.n >= 10) & (df.med > 16) & (df.med < 20.5)]
    T, D = oth.g_obs_time.values, oth.d.values
    o = np.argsort(T); T, D = T[o], D[o]
    out = []
    for t, d in zip(tgt.g_obs_time.values, tgt.d.values):
        if abs(d) < thr:
            continue
        i0, i1 = np.searchsorted(T, [t - 0.01, t + 0.01])
        dd = D[i0:i1]
        frac = np.mean(dd > 0.3) if d > 0 else np.mean(dd < -0.3)
        out.append(dict(t=round(t, 3), target_dm=round(d, 2), n_others=len(dd),
                        others_median=round(float(np.median(dd)), 3) if len(dd) else np.nan,
                        frac_same_sense=round(float(frac), 4) if len(dd) else np.nan))
    return pd.DataFrame(out)


if __name__ == "__main__":
    print(run(int(sys.argv[1]), sys.argv[2], float(sys.argv[3]) if len(sys.argv) > 3 else 0.3).to_string(index=False))
