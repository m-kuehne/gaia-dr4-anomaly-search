"""Fetch DR4 epoch photometry for individual sources straight from the bulk
VOParquet files on the Gaia CDN, using HTTP range reads (no full downloads).

Bulk layout (2026-12): Photometry/EpochPhotometry/data/region=<R>/sector_<S>/EpochPhotometry_<R>_<S>_<N>.parquet
<R> is an adaptive HEALPix (nested) cell: first char = base pixel 0..B, then one
digit 0..3 per extra order. source_id >> 35 = HEALPix level-12 nested index.
Within a region, files are ordered by source_id; each file's footer holds
min/max source_id per row group, which we cache in data/ext/epoch_phot_footers.json.

The DataLink service (Gaia.load_data) was returning HTTP 500 on 2026-12-13;
this path avoids it.
"""
from __future__ import annotations

import json
import threading
from collections import defaultdict
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import fsspec
import numpy as np
import pandas as pd
import pyarrow.compute as pc
import pyarrow.parquet as pq

CDN = "https://cdn.gea.esac.esa.int/Gaia/gdr4/Photometry/EpochPhotometry/"
EXT = Path(__file__).parent.parent / "data" / "ext"
SIZES = EXT / "epoch_phot_sizes.txt"
FOOTERS = EXT / "epoch_phot_footers.json"
COLUMNS = [
    "source_id", "transit_id", "g_obs_time", "g_flux", "g_flux_error", "g_mag",
    "bp_obs_time", "bp_flux", "bp_flux_error", "bp_mag",
    "rp_obs_time", "rp_flux", "rp_flux_error", "rp_mag",
    "transit_acq_flags", "transit_proc_flags",
]
_lock = threading.Lock()
_fs = fsspec.filesystem("http")


def _hp_digits(source_id: int) -> str:
    """Region-style string for a source: base pixel (0-B) + 11 nested digits."""
    hp12 = int(source_id) >> 35  # level 12: hp12 in [0, 12*4^12)
    base = hp12 // 4**12
    rest = hp12 % 4**12
    digits = "".join(str((rest >> (2 * k)) & 3) for k in range(11, -1, -1))
    return "0123456789AB"[base] + digits


def _file_table() -> pd.DataFrame:
    df = pd.read_csv(SIZES, sep="\t", names=["path", "size"])
    df["path"] = df["path"].str.lstrip("./")
    parts = df["path"].str.extract(r"region=([^/]+)/sector_(\d+)/EpochPhotometry_[^_]+_\d+_(\d+)\.parquet")
    df["region"], df["sector"], df["num"] = parts[0], parts[1].astype(int), parts[2].astype(int)
    return df.sort_values(["region", "sector", "num"]).reset_index(drop=True)


_FILES: pd.DataFrame | None = None
_REGIONS: dict[str, list[str]] | None = None


def _files():
    global _FILES, _REGIONS
    if _FILES is None:
        _FILES = _file_table()
        _REGIONS = _FILES.groupby("region")["path"].apply(list).to_dict()
    return _FILES, _REGIONS


def region_of(source_id: int) -> str:
    _, regions = _files()
    d = _hp_digits(source_id)
    for k in range(len(d), 0, -1):
        if d[:k] in regions:
            return d[:k]
    raise KeyError(f"no region for {source_id}")


def _load_footers() -> dict:
    if FOOTERS.exists():
        return json.loads(FOOTERS.read_text())
    return {}


def _footer(path: str, cache: dict) -> list[list[int]]:
    """[[rg, min_sid, max_sid], ...] for one file (cached)."""
    if path in cache:
        return cache[path]
    with _fs.open(CDN + path, "rb", block_size=2**20) as f:
        md = pq.ParquetFile(f).metadata
    names = [md.row_group(0).column(j).path_in_schema for j in range(md.row_group(0).num_columns)]
    i = names.index("source_id")
    out = []
    for k in range(md.num_row_groups):
        s = md.row_group(k).column(i).statistics
        out.append([k, int(s.min), int(s.max)])
    with _lock:
        cache[path] = out
    return out


def locate(source_ids, cache: dict) -> dict[tuple[str, int], list[int]]:
    """Map (file, row_group) -> source_ids, via binary search over each region's files."""
    jobs: dict[tuple[str, int], list[int]] = defaultdict(list)
    _, regions = _files()
    for sid in map(int, source_ids):
        files = regions[region_of(sid)]
        lo, hi = 0, len(files) - 1
        while lo <= hi:
            mid = (lo + hi) // 2
            rgs = _footer(files[mid], cache)
            if sid < rgs[0][1]:
                hi = mid - 1
            elif sid > rgs[-1][2]:
                lo = mid + 1
            else:
                for k, mn, mx in rgs:
                    if mn <= sid <= mx:
                        jobs[(files[mid], k)].append(sid)
                        break
                break
    return jobs


def _read(path: str, rg: int, sids: list[int]) -> pd.DataFrame:
    with _fs.open(CDN + path, "rb", block_size=2**20, cache_type="none") as f:
        t = pq.ParquetFile(f).read_row_group(rg, columns=COLUMNS)
    t = t.filter(pc.is_in(t["source_id"], value_set=pa_array(sids)))
    return t.to_pandas()


def pa_array(x):
    import pyarrow as pa
    return pa.array(np.asarray(x, dtype=np.int64))


def fetch(source_ids, out_dir: Path | None = None, workers: int = 4) -> dict[int, pd.DataFrame]:
    """Return {source_id: epoch DataFrame}. Optionally caches per-source parquet files."""
    out: dict[int, pd.DataFrame] = {}
    todo = []
    for sid in map(int, source_ids):
        f = out_dir / f"{sid}.parquet" if out_dir else None
        if f is not None and f.exists():
            out[sid] = pd.read_parquet(f)
        else:
            todo.append(sid)
    if not todo:
        return out
    cache = _load_footers()
    jobs = locate(todo, cache)
    FOOTERS.write_text(json.dumps(cache))
    with ThreadPoolExecutor(workers) as ex:
        for df in ex.map(lambda kv: _read(kv[0][0], kv[0][1], kv[1]), jobs.items()):
            for sid, g in df.groupby("source_id"):
                g = g.sort_values("g_obs_time").reset_index(drop=True)
                out[int(sid)] = g
                if out_dir:
                    out_dir.mkdir(parents=True, exist_ok=True)
                    g.to_parquet(out_dir / f"{int(sid)}.parquet")
    return out


if __name__ == "__main__":
    import sys
    import time

    t = time.time()
    res = fetch([int(s) for s in sys.argv[1:]], out_dir=Path(__file__).parent.parent / "data" / "lc")
    for sid, g in res.items():
        print(sid, len(g), "epochs")
    print(f"took {time.time() - t:.1f}s")
