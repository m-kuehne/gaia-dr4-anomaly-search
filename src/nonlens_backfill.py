"""Backfill full (G/BP/RP) epoch photometry for the non-lens pool in files searched before the
search saved those light curves: the N largest brightenings, fetched from the CDN into data/lc."""
import glob
import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).parent))
import lightcurves  # noqa: E402
from lens_search import is_nonlens_pool  # noqa: E402
from status import Job  # noqa: E402

ROOT = Path(__file__).parent.parent
N = int(sys.argv[1]) if len(sys.argv) > 1 else 300
saved = {Path(p).stem for p in glob.glob(str(ROOT / "data/search/lc_nonlens/*.parquet"))}
parts = []
for f in sorted(glob.glob(str(ROOT / "data/search/fits/*.parquet"))):
    if Path(f).stem in saved:
        continue
    d = pd.read_parquet(f)
    parts.append(d[is_nonlens_pool(d)])
pool = pd.concat(parts, ignore_index=True)
with np.errstate(all="ignore"):
    pool["dm"] = 2.5 * np.log10((pool.Fs * pool.amax + pool.Fb) / (pool.Fs + pool.Fb))
pool = pool[pool.dm < 8].sort_values("dm", ascending=False).head(N)
pool.to_csv(ROOT / "data/search/nonlens/backfill_targets.csv", index=False)
job = Job("nonlens_backfill", len(pool), "fetch light curves of largest non-lens brightenings")
done = 0
for i in range(0, len(pool), 20):
    ids = list(pool.source_id.iloc[i:i + 20])
    lightcurves.fetch(ids, out_dir=ROOT / "data" / "lc", workers=8)
    done += len(ids)
    job.update(done)
job.finish(f"{done} light curves in data/lc")
