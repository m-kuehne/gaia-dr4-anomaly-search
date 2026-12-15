"""Generic reader for Gaia DR4 bulk VOParquet products on the CDN, via HTTP
range reads. Works for any product laid out as
  <product>/data/region=<R>/sector_<S>/<Name>_<R>_<S>_<N>.parquet
with <R> an adaptive nested-HEALPix cell (see lightcurves.py) and files ordered
by source_id. Footers (row-group min/max source_id) are cached per product.

Example:
    ast = BulkProduct("Golden_sample/EpochAstrometryGoldenSample")
    df = ast.fetch([170329679884731008])[170329679884731008]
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
import pyarrow as pa
import pyarrow.compute as pc
import pyarrow.parquet as pq

CDN = "https://cdn.gea.esac.esa.int/Gaia/gdr4/"
EXT = Path(__file__).parent.parent / "data" / "ext"
_fs = fsspec.filesystem("http")


def hp_digits(source_id: int) -> str:
    hp12 = int(source_id) >> 35
    base, rest = hp12 // 4**12, hp12 % 4**12
    return "0123456789AB"[base] + "".join(str((rest >> (2 * k)) & 3) for k in range(11, -1, -1))


class BulkProduct:
    def __init__(self, product: str):
        self.product = product.strip("/")
        self.name = self.product.split("/")[-1]
        self.url = CDN + self.product + "/"
        sizes = EXT / f"{self.name}_sizes.txt"
        if not sizes.exists():
            sizes.write_bytes(_fs.cat(self.url + "_data_file_sizes.txt"))
        df = pd.read_csv(sizes, sep="\t", names=["path", "size"])
        df["path"] = df["path"].str.lstrip("./")
        df["region"] = df["path"].str.extract(r"region=([^/]+)/")[0]
        df["key"] = df["path"].str.extract(r"_(\d+)_(\d+)\.parquet$").astype(int).apply(tuple, axis=1)
        df = df.sort_values(["region", "key"])
        self.regions = df.groupby("region")["path"].apply(list).to_dict()
        self.footer_file = EXT / f"{self.name}_footers.json"
        self.footers = json.loads(self.footer_file.read_text()) if self.footer_file.exists() else {}
        self._lock = threading.Lock()

    def region_of(self, sid: int) -> str:
        d = hp_digits(sid)
        for k in range(len(d), 0, -1):
            if d[:k] in self.regions:
                return d[:k]
        raise KeyError(sid)

    def footer(self, path: str):
        if path not in self.footers:
            with _fs.open(self.url + path, "rb", block_size=2**20) as f:
                md = pq.ParquetFile(f).metadata
            names = [md.row_group(0).column(j).path_in_schema for j in range(md.row_group(0).num_columns)]
            i = names.index("source_id")
            with self._lock:
                self.footers[path] = [[k, int(md.row_group(k).column(i).statistics.min),
                                       int(md.row_group(k).column(i).statistics.max)]
                                      for k in range(md.num_row_groups)]
        return self.footers[path]

    def schema(self):
        path = next(iter(self.regions.values()))[0]
        with _fs.open(self.url + path, "rb", block_size=2**20) as f:
            return pq.ParquetFile(f).schema_arrow

    def locate(self, sids):
        jobs = defaultdict(list)
        for sid in map(int, sids):
            files = self.regions[self.region_of(sid)]
            lo, hi = 0, len(files) - 1
            while lo <= hi:
                mid = (lo + hi) // 2
                rgs = self.footer(files[mid])
                if sid < rgs[0][1]:
                    hi = mid - 1
                elif sid > rgs[-1][2]:
                    lo = mid + 1
                else:
                    for k, mn, mx in rgs:
                        if mn <= sid <= mx:
                            jobs[(files[mid], k)].append(sid)
                    break
        self.footer_file.write_text(json.dumps(self.footers))
        return jobs

    def _read(self, path, rg, sids, columns):
        with _fs.open(self.url + path, "rb", block_size=2**20, cache_type="none") as f:
            t = pq.ParquetFile(f).read_row_group(rg, columns=columns)
        return t.filter(pc.is_in(t["source_id"], value_set=pa.array(np.asarray(sids, dtype=np.int64)))).to_pandas()

    def fetch(self, sids, columns=None, workers: int = 4) -> dict[int, pd.DataFrame]:
        jobs = self.locate(sids)
        out = {}
        with ThreadPoolExecutor(workers) as ex:
            for df in ex.map(lambda kv: self._read(kv[0][0], kv[0][1], kv[1], columns), jobs.items()):
                for sid, g in df.groupby("source_id"):
                    out[int(sid)] = g.reset_index(drop=True)
        return out
