"""Microlensing search over the ZTF DR24 public light curves (r band), GPU-batched.

Data: https://irsa.ipac.caltech.edu/data/ZTF/lc/lc_dr24/ , 187,936 Parquet files (one per field / CCD /
quadrant / filter, 8.3 TB in all). We stream the 77,684 r-band files (zr) and read only the columns we need.
The g-band light curve of each candidate is fetched later in triage (colour test).

Pipeline per file:
 1. Flatten the nested light curves; keep epochs with catflags == 0.
 2. Ensemble correction: per exposure (hmjd), subtract the median offset of all bright stars in the quadrant,
    and drop exposures whose stars scatter much more than usual (bad frames). This removes night-to-night
    zero-point errors that otherwise mimic brightenings.
 3. Stars with >= MIN_EPOCHS clean epochs and median r < R_MAX.
 4. The same GPU prefilter + PSPL grid fit + Adam refinement as the Gaia search (lens_search.py).
 5. Per-file results (dchi2 > 100) in data/ztf/fits/, light curves of candidates in data/ztf/lc/.

Files are processed in order of increasing |b| (Galactic plane first). Resumable via data/ztf/done.txt.

Usage:  python src/ztf_lens_search.py                       full run (GPU)
        python src/ztf_lens_search.py --cpu --max-files 2   quick test on the CPU
        python src/ztf_lens_search.py --files <url-suffix> ...  specific files (e.g. for validation)
"""
from __future__ import annotations

import argparse
import queue
import ssl
import sys
import threading
import time
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import certifi
import fsspec
import numpy as np
import pandas as pd
import pyarrow as pa
import pyarrow.compute as pc
import pyarrow.parquet as pq
import requests
import torch

sys.path.insert(0, str(Path(__file__).parent))
import lens_search as ls  # noqa: E402  (reuses prefilter / fit_sources)
from status import Job, log  # noqa: E402

ROOT = Path(__file__).parent.parent
OUT = ROOT / "data" / "ztf"
for d in ("fits", "lc"):
    (OUT / d).mkdir(parents=True, exist_ok=True)
URL = "https://irsa.ipac.caltech.edu/data/ZTF/lc/lc_dr24/"
COLS = ["objectid", "objra", "objdec", "nepochs", "hmjd", "mag", "magerr", "catflags"]
ZP = 25.0                      # arbitrary flux zero point (mag -> flux)
MIN_EPOCHS, R_MAX = 50, 20.0
BRIGHT_REF = 18.5              # stars used for the per-exposure ensemble correction
# IRSA's certificate chain is not in the default store of aiohttp; certifi has it
_fs = fsspec.filesystem("http", ssl=ssl.create_default_context(cafile=certifi.where()))


# ----------------------------------------------------------------------------- file list and order
def file_order() -> list[str]:
    cache = OUT / "file_order.txt"
    if cache.exists():
        return cache.read_text().split("\n")
    paths = [ln.split()[1].lstrip("./") for ln in (OUT / "checksum.md5").read_text().splitlines() if "_zr_" in ln]
    fld = pd.read_csv(OUT / "ZTF_Fields.txt", sep=r"\s+", comment="%", header=None,
                      names=["id", "ra", "dec", "ebv", "l", "b", "el", "eb", "entry"])
    absb = dict(zip(fld.id.astype(int), fld.b.abs()))
    df = pd.DataFrame(dict(path=paths))
    df["field"] = df.path.str.extract(r"ztf_(\d{6})_")[0].astype(int)
    df["ab"] = df.field.map(absb).fillna(90)
    # primary grid (field < 1000) first: dense cadence. Secondary-grid fields are sparsely sampled and
    # mostly re-observe primary-grid stars; in a 100-file trial they gave only early-season artefacts.
    df["secondary"] = df.field >= 1000
    order = df.sort_values(["secondary", "ab", "path"]).path.tolist()
    cache.write_text("\n".join(order))
    return order


TMP = OUT / "tmp"
MIN_BASE = 20  # baseline epochs required on each side of the event
MIN_NIGHTS = 5  # nights with clearly brightened flux inside |t - t0| < tE
DL_THREADS = 12


def _download(path: str) -> Path:
    """Download the whole file to local disk in parallel 16 MB range chunks, each retried on its own.

    IRSA drops long single connections (IncompleteRead after 100-400 MB) and serves one
    connection at ~0.3 MB/s, so a 741 MB file needs many short, parallel requests."""
    TMP.mkdir(parents=True, exist_ok=True)
    dst = TMP / Path(path).name
    part = dst.with_suffix(".part")
    h = requests.head(URL + path, timeout=60, verify=certifi.where())
    h.raise_for_status()
    size = int(h.headers["Content-Length"])
    step = 16 * 2**20
    with open(part, "wb") as fh:
        fh.truncate(size)
    lock = threading.Lock()

    def get(lo: int) -> None:
        hi = min(lo + step, size) - 1
        for k in range(8):
            try:
                r = requests.get(URL + path, headers={"Range": f"bytes={lo}-{hi}"}, timeout=(30, 90),
                                 verify=certifi.where())
                if r.status_code == 206 and len(r.content) == hi - lo + 1:
                    with lock, open(part, "r+b") as fh:
                        fh.seek(lo)
                        fh.write(r.content)
                    return
            except requests.RequestException:
                pass
            time.sleep(5 * (k + 1))
        raise OSError(f"range {lo}-{hi} of {path} failed")

    with ThreadPoolExecutor(DL_THREADS) as ex:
        list(ex.map(get, range(0, size, step)))
    part.replace(dst)
    return dst


def read_file(path: str) -> pa.Table:
    for attempt in range(5):
        try:
            local = _download(path)
            try:
                return pq.read_table(local, columns=COLS)
            finally:
                local.unlink(missing_ok=True)
        except Exception as ex:  # noqa: BLE001
            if attempt == 4:
                raise
            log("ztf", f"retry {path}: {type(ex).__name__} {str(ex)[:80]}")
            time.sleep(20 * (attempt + 1))


# ----------------------------------------------------------------------------- per-file processing
def flatten(tb: pa.Table):
    tb = tb.filter(pc.greater_equal(tb.column("nepochs"), MIN_EPOCHS))
    if tb.num_rows == 0:
        return None
    parent = pc.list_parent_indices(tb.column("hmjd")).to_numpy()
    t = pc.list_flatten(tb.column("hmjd")).to_numpy().astype(np.float64)
    m = pc.list_flatten(tb.column("mag")).to_numpy().astype(np.float64)
    e = pc.list_flatten(tb.column("magerr")).to_numpy().astype(np.float64)
    fl = pc.list_flatten(tb.column("catflags")).to_numpy()
    ok = (fl == 0) & np.isfinite(t) & np.isfinite(m) & np.isfinite(e) & (e > 0) & (e < 1)
    oid = tb.column("objectid").to_numpy()
    meta = pd.DataFrame(dict(objectid=oid, ra=tb.column("objra").to_numpy(), dec=tb.column("objdec").to_numpy()))
    return oid[parent[ok]], t[ok], m[ok], e[ok], meta


def ensemble_correct(sid, t, m, e):
    """Subtract per-exposure zero-point offsets measured on bright stars; drop bad exposures."""
    s = pd.DataFrame(dict(sid=sid, t=np.round(t, 5), m=m))
    med = s.groupby("sid").m.transform("median")
    s["d"] = s.m - med
    ref = s[med < BRIGHT_REF]
    if len(ref) < 1000:
        return sid, t, m, e, 0
    g = ref.groupby("t").d
    off = g.median()
    spread = ref.assign(a=(ref.d - ref.t.map(off)).abs()).groupby("t").a.median() * 1.4826
    nref = g.size()
    bad = (nref < 20) | (spread > 3 * spread.median())
    corr = s.t.map(off).fillna(0).to_numpy()
    keep = ~s.t.map(bad).fillna(True).astype(bool).to_numpy()
    return sid[keep], t[keep], (m - corr)[keep], e[keep], int(bad.sum())


def is_candidate(df: pd.DataFrame) -> pd.Series:
    # dense sampling: require many magnified epochs on both sides of t0 and a flat baseline
    return ((df.dchi2 > 500) & (df.chi2 / df.chi2_flat < 0.3) & (df.chi2nu_out < 3) & (df.n_rise >= 3)
            & (df.n_fall >= 3) & (df.n_event >= 10) & (df.fs > 0.05) & (df.fs < 3.0) & (df.u0 < 1.0) & (df.tE > 3) & (df.tE < 1500)
            & (df.dmag_peak > 0.1))


def process(tb: pa.Table, path: str) -> dict:
    stats = dict(n_src=tb.num_rows, n_kept=0, n_survive=0, n_fit=0, n_cand=0, bad_exp=0)
    fl = flatten(tb)
    if fl is None:
        return stats
    sid, t, m, e, meta = fl
    sid, t, m, e, stats["bad_exp"] = ensemble_correct(sid, t, m, e)
    o = np.argsort(sid, kind="stable")
    sid, t, m, e = sid[o], t[o], m[o], e[o]
    f = 10 ** (-0.4 * (m - ZP))
    fe = f * e * np.log(10) / 2.5
    us, st, ct = np.unique(sid, return_index=True, return_counts=True)
    medm = pd.Series(m).groupby(np.repeat(np.arange(len(us)), ct)).median().values
    keep = (ct >= MIN_EPOCHS) & (medm < R_MAX)
    stats["n_kept"] = int(keep.sum())
    sel = np.repeat(keep, ct)
    sid, t, f, fe = sid[sel], t[sel], f[sel], fe[sel]
    if not len(sid):
        return stats
    us, st, ct = np.unique(sid, return_index=True, return_counts=True)
    order = np.argsort(ct, kind="stable")
    results = []
    i = 0
    while i < len(us):  # batches with at most ~1.5e7 padded epochs
        j = i
        while j < len(us) and (j - i + 1) * ct[order[j]] <= 1.5e7:
            j += 1
        j = max(j, i + 1)
        idx = order[i:j]
        rows = np.concatenate([np.arange(st[k], st[k] + ct[k]) for k in idx])
        u_, cnt_, T, Fx, Ex = ls.to_padded(sid[rows], t[rows], f[rows], fe[rows])
        kp, med, sig, nb = ls.prefilter(Fx, Ex)
        ki = torch.nonzero(kp)[:, 0]
        stats["n_survive"] += int(len(ki))
        step = max(1, int(4e6 // T.shape[1]))
        for c0 in range(0, len(ki), step):
            kk = ki[c0:c0 + step]
            res = ls.fit_sources(T[kk], Fx[kk], sig[kk])
            df = pd.DataFrame(res)
            df.insert(0, "objectid", u_[kk.cpu().numpy()])
            df["n"] = cnt_[kk.cpu().numpy()]
            df["n_bright4"] = nb[kk].cpu().numpy()
            df["r_med"] = ZP - 2.5 * np.log10(med[kk].cpu().numpy())
            results.append(df[df.dchi2 > 100])
        del T, Fx, Ex, sig
        i = j
    if not results:
        return stats
    df = pd.concat(results, ignore_index=True)
    if not len(df):
        return stats
    with np.errstate(all="ignore"):
        df["dmag_peak"] = 2.5 * np.log10((df.Fs * df.amax + df.Fb) / (df.Fs + df.Fb))
    df = df.merge(meta, on="objectid", how="left")
    df["file"] = path
    df["candidate"] = is_candidate(df)
    if df.candidate.any():  # baseline on both sides: >= 20 epochs before t0 - w and after t0 + w
        us2, st2, ct2 = np.unique(sid, return_index=True, return_counts=True)
        pos = dict(zip(us2, zip(st2, ct2)))
        n_pre, n_post, n_nights = [], [], []
        for r in df.itertuples():
            if not r.candidate:
                n_pre.append(-1); n_post.append(-1); n_nights.append(-1); continue
            a0, c0 = pos[r.objectid]
            tt = t[a0:a0 + c0]
            w = min(max(r.tE, 30.0), 400.0)
            n_pre.append(int((tt < r.t0 - w).sum())); n_post.append(int((tt > r.t0 + w).sum()))
            ff, ee = f[a0:a0 + c0], fe[a0:a0 + c0]
            base = np.median(ff[np.abs(tt - r.t0) > w]) if (np.abs(tt - r.t0) > w).any() else np.median(ff)
            sbase = 1.4826 * np.median(np.abs(ff - base))  # robust scatter (errors are underestimated)
            up = (np.abs(tt - r.t0) < max(r.tE, 1.0)) & (ff - base > np.maximum(3 * ee, 3 * sbase))  # clearly brightened epochs
            n_nights.append(len(np.unique(np.floor(tt[up]))))
        df["n_base_pre"], df["n_base_post"] = n_pre, n_post
        df["n_nights_event"] = n_nights
        # single-night bursts (flares, bad nights, one-epoch spikes) are not lensing
        df["candidate"] = (df.candidate & (df.n_base_pre >= MIN_BASE) & (df.n_base_post >= MIN_BASE)
                           & (df.n_nights_event >= MIN_NIGHTS))
    stats["n_fit"], stats["n_cand"] = len(df), int(df.candidate.sum())
    name = Path(path).stem
    df.to_parquet(OUT / "fits" / f"{name}.parquet")
    c = df[df.candidate]
    if len(c):
        msk = np.isin(sid, c.objectid.values)
        pd.DataFrame(dict(objectid=sid[msk], t=t[msk], f=f[msk], e=fe[msk])).to_parquet(OUT / "lc" / f"{name}.parquet")
        for r in c.sort_values("dchi2", ascending=False).head(5).itertuples():
            log("ztf", f"CANDIDATE {r.objectid} ({r.ra:.5f}, {r.dec:+.5f}) r={r.r_med:.2f} t0=MJD {r.t0:.1f} "
                       f"tE={r.tE:.0f}d u0={r.u0:.3f} fs={r.fs:.2f} dmag={r.dmag_peak:.2f} dchi2={r.dchi2:.0f}")
    return stats


# ----------------------------------------------------------------------------- driver
def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--max-files", type=int, default=0)
    ap.add_argument("--workers", type=int, default=8)
    ap.add_argument("--cpu", action="store_true", help="run on the CPU (testing)")
    ap.add_argument("--files", nargs="*", help="explicit file paths relative to lc_dr24/")
    a = ap.parse_args()
    if a.cpu:
        ls.DEV = torch.device("cpu")
    files = a.files or file_order()
    done_f = OUT / "done.txt"
    done = set(done_f.read_text().split("\n")) if done_f.exists() and not a.files else set()
    todo = [p for p in files if p not in done]
    if a.max_files:
        todo = todo[: a.max_files]
    job = Job("ztf_lens_search", len(todo) + len(done), f"ZTF DR24 microlensing search ({ls.DEV}), {len(todo)} files to do")
    job.done = len(done)
    tot = dict(n_src=0, n_kept=0, n_survive=0, n_fit=0, n_cand=0)
    t_start = time.time()
    q: queue.Queue = queue.Queue(maxsize=2 * a.workers)

    def producer():
        with ThreadPoolExecutor(a.workers) as ex:
            for p, tb in zip(todo, ex.map(_safe_read, todo)):
                if tb is not None:
                    q.put((p, tb))
        q.put(None)

    threading.Thread(target=producer, daemon=True).start()
    n = 0
    while (item := q.get()) is not None:
        p, tb = item
        try:
            st = process(tb, p)
        except torch.cuda.OutOfMemoryError:
            torch.cuda.empty_cache()
            log("ztf", f"OOM on {p}, skipped (will retry next run)")
            continue
        for k in tot:
            tot[k] += st[k]
        if not a.files:
            with open(done_f, "a") as fh:
                fh.write(p + "\n")
        n += 1
        job.update(job.done + 1, stars=f"{tot['n_kept'] / 1e6:.2f}M", candidates=tot["n_cand"])
        if n % 20 == 0 or a.max_files or a.files:
            el = time.time() - t_start
            log("ztf", f"{job.done}/{job.total} files | {tot['n_src'] / 1e6:.2f}M objects, {tot['n_kept'] / 1e6:.2f}M kept | "
                       f"{tot['n_survive']} prefilter | {tot['n_cand']} candidates | {n / el * 3600:.0f} files/h | ETA {job.eta()}")
    job.finish(f"{tot['n_kept'] / 1e6:.2f}M stars, {tot['n_cand']} candidates")


def _safe_read(p):
    try:
        return read_file(p)
    except Exception as ex:  # noqa: BLE001
        log("ztf", f"SKIP {p}: {type(ex).__name__} {str(ex)[:100]}")
        return None


if __name__ == "__main__":
    main()
