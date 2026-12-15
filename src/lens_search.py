"""Dedicated microlensing search over Gaia DR4 epoch photometry (G band), GPU-batched.

Pipeline per bulk file (4 of 24 columns streamed from the CDN: source_id, g_obs_time, g_flux, g_flux_error):
 1. Sources with >= MIN_EPOCHS epochs and median G < G_MAX.
 2. GPU prefilter: robust baseline (median), robust excess scatter (MAD beyond the formal errors);
    keep sources with >= 3 epochs brighter than baseline by > 4 sigma, and those epochs < 40% of all.
 3. GPU grid fit of a point-source point-lens (PSPL) light curve F = Fb + Fs*A(u), Fs/Fb solved
    linearly for every model: coarse grid (tE 5-1500 d, u0 0.02-1, t0 around the brightest epoch),
    then a refinement grid around the best model. Statistic: dchi2 = chi2(flat) - chi2(PSPL).
 4. Per-source summary for every prefilter survivor with dchi2 > 50 (data/search/fits/*.parquet) and
    raw light curves of flagged candidates (data/search/lc/*.parquet). Strong candidates are logged.

Files are processed in order of increasing |b| (Galactic plane first: highest event rate).
Resumable: finished files are listed in data/search/done.txt. Progress: data/logs/status.log, STATUS.md.

Usage:  python src/lens_search.py               full run
        python src/lens_search.py --validate    only the file holding 170329679884731008 (known event)
        python src/lens_search.py --max-files N
"""
from __future__ import annotations

import argparse
import queue
import sys
import threading
import time
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import numpy as np
import pandas as pd
import pyarrow.parquet as pq
import torch

sys.path.insert(0, str(Path(__file__).parent))
from bulk import BulkProduct, _fs  # noqa: E402
from status import Job, log  # noqa: E402
import oddity  # noqa: E402

ROOT = Path(__file__).parent.parent
OUTD = ROOT / "data" / "search"
(OUTD / "fits").mkdir(parents=True, exist_ok=True)
(OUTD / "lc").mkdir(parents=True, exist_ok=True)
(OUTD / "lc_nonlens").mkdir(parents=True, exist_ok=True)
COLS = ["source_id", "g_obs_time", "g_flux", "g_flux_error"]
ZP = 25.6874
MIN_EPOCHS, G_MAX = 30, 19.5
Z_BRIGHT, N_BRIGHT_MIN, FRAC_BRIGHT_MAX = 4.0, 3, 0.4
ODD_ONLY = False  # set by --odd-only (second pass over files searched before oddity.py existed)
TE_GRID = np.geomspace(5, 1500, 16)
U0_GRID = np.array([0.02, 0.05, 0.1, 0.2, 0.3, 0.5, 0.75, 1.0])
T0_OFF = np.array([-1.5, -1.0, -0.6, -0.3, 0.0, 0.3, 0.6, 1.0, 1.5])  # in units of tE, around brightest epoch
DEV = torch.device("cuda" if torch.cuda.is_available() else "cpu")
VALIDATE_SID = 170329679884731008


# ----------------------------------------------------------------------------- file order
def file_order(bp: BulkProduct) -> list[str]:
    from astropy.coordinates import SkyCoord
    from astropy_healpix import HEALPix
    import astropy.units as u
    rows = []
    for reg, files in bp.regions.items():
        k = len(reg) - 1
        idx = "0123456789AB".index(reg[0]) * 4**k + (int(reg[1:], 4) if k else 0)
        lon, lat = HEALPix(nside=2**k, order="nested").healpix_to_lonlat([idx])
        rows += [(f, float(lon.deg[0]), float(lat.deg[0])) for f in files]
    df = pd.DataFrame(rows, columns=["path", "ra", "dec"])
    gal = SkyCoord(df.ra.values * u.deg, df.dec.values * u.deg).galactic
    df["l"], df["b"] = gal.l.deg, gal.b.deg
    df["ab"] = df.b.abs()
    # Interleave sky zones round-robin (owner's idea, 2026-12-13): bulge, rest of the plane,
    # intermediate and high latitude, so that results from all environments arrive early.
    bulge = ((df.l < 20) | (df.l > 340)) & (df.ab < 10)
    df["zone"] = np.select([bulge, df.ab < 10, df.ab < 30], ["bulge", "plane", "mid"], "high")
    df = df.sort_values(["ab", "path"])
    df["rank"] = df.groupby("zone").cumcount()
    df[["path", "zone", "l", "b"]].to_csv(OUTD / "file_zones.csv", index=False)
    return df.sort_values(["rank", "zone"]).path.tolist()


def read_file(bp: BulkProduct, path: str):
    for attempt in range(5):
        try:
            with _fs.open(bp.url + path, "rb", block_size=2**20, cache_type="none") as f:
                tb = pq.ParquetFile(f, pre_buffer=True).read(columns=COLS)
            return tb
        except Exception as ex:  # noqa: BLE001
            if attempt == 4:
                raise
            log("search", f"retry {path}: {type(ex).__name__} {str(ex)[:80]}")
            time.sleep(20 * (attempt + 1))


# ----------------------------------------------------------------------------- GPU processing
def to_padded(sid, t, f, e):
    """Group flat arrays (each source contiguous, any source order) into padded GPU tensors."""
    start = np.r_[0, np.nonzero(np.diff(sid))[0] + 1]
    cnt = np.diff(np.r_[start, len(sid)])
    uniq = sid[start]
    S, N = len(uniq), int(cnt.max())
    row = np.repeat(np.arange(S), cnt)
    col = np.arange(len(sid)) - np.repeat(start, cnt)
    T = torch.full((S, N), float("nan"), device=DEV, dtype=torch.float64)
    Fx, Ex = T.clone(), T.clone()
    r, c = torch.from_numpy(row).to(DEV), torch.from_numpy(col).to(DEV)
    T[r, c] = torch.from_numpy(t).to(DEV)
    Fx[r, c] = torch.from_numpy(f).to(DEV)
    Ex[r, c] = torch.from_numpy(e).to(DEV)
    return uniq, cnt, T, Fx, Ex


def prefilter(Fx, Ex):
    med = torch.nanmedian(Fx, dim=1).values
    mad = 1.4826 * torch.nanmedian((Fx - med[:, None]).abs(), dim=1).values
    e2 = torch.nanmedian(Ex**2, dim=1).values
    s_exc2 = torch.clamp(mad**2 - e2, min=0)
    sig = torch.sqrt(Ex**2 + s_exc2[:, None])
    z = (Fx - med[:, None]) / sig
    valid = torch.isfinite(Fx)
    nb = ((z > Z_BRIGHT) & valid).sum(1)
    n = valid.sum(1)
    keep = (nb >= N_BRIGHT_MIN) & (nb <= FRAC_BRIGHT_MAX * n)
    return keep, med, sig, nb


def magn(u):
    return (u**2 + 2) / (u * torch.sqrt(u**2 + 4))


def grid_fit(T, Fx, W, t0s, tEs, u0s):
    """T, Fx, W: (S, N) with W = 0 on padding. t0s, tEs, u0s: (S, M) model parameters per source.
    Returns chi2 (S, M), Fs, Fb."""
    S, N = T.shape
    M = t0s.shape[1]
    out_c = torch.empty((S, M), device=DEV, dtype=torch.float64)
    out_s, out_b = out_c.clone(), out_c.clone()
    Tn = torch.nan_to_num(T)
    Fn = torch.nan_to_num(Fx)
    sw = W.sum(1)
    swf = (W * Fn).sum(1)
    swff = (W * Fn * Fn).sum(1)
    chunk = max(1, int(4e7 // max(S * N, 1)))
    for a in range(0, M, chunk):
        b = min(M, a + chunk)
        tau = (Tn[:, None, :] - t0s[:, a:b, None]) / tEs[:, a:b, None]
        A = magn(torch.sqrt(tau**2 + u0s[:, a:b, None] ** 2))
        Wb = W[:, None, :]
        swa = (Wb * A).sum(2)
        swaa = (Wb * A * A).sum(2)
        swaf = (Wb * A * Fn[:, None, :]).sum(2)
        det = sw[:, None] * swaa - swa**2
        Fs = (sw[:, None] * swaf - swa * swf[:, None]) / det
        Fb = (swf[:, None] - Fs * swa) / sw[:, None]
        chi2 = swff[:, None] - 2 * Fb * swf[:, None] - 2 * Fs * swaf + Fb**2 * sw[:, None] + 2 * Fb * Fs * swa + Fs**2 * swaa
        bad = (Fs <= 0) | ~torch.isfinite(chi2)
        chi2 = torch.where(bad, torch.full_like(chi2, float("inf")), chi2)
        out_c[:, a:b], out_s[:, a:b], out_b[:, a:b] = chi2, Fs, Fb
    return out_c, out_s, out_b


def adam_refine(T, Fx, W, t0, tE, u0, iters=300, lr=0.03):
    Tn, Fn = torch.nan_to_num(T), torch.nan_to_num(Fx)
    tE0 = tE.clone()
    x = torch.stack([torch.zeros_like(t0), tE.log(), u0.log()], 1).requires_grad_(True)
    opt = torch.optim.Adam([x], lr=lr)
    sw, swf = W.sum(1), (W * Fn).sum(1)
    swff = (W * Fn * Fn).sum(1)
    for _ in range(iters):
        opt.zero_grad()
        t0_ = t0 + x[:, 0] * tE0
        tE_ = x[:, 1].clamp(np.log(1.0), np.log(3000)).exp()
        u0_ = x[:, 2].clamp(np.log(1e-3), np.log(3.0)).exp()
        tau = (Tn - t0_[:, None]) / tE_[:, None]
        A = magn(torch.sqrt(tau**2 + u0_[:, None] ** 2))
        swa, swaa, swaf = (W * A).sum(1), (W * A * A).sum(1), (W * A * Fn).sum(1)
        det = sw * swaa - swa**2
        Fs = (sw * swaf - swa * swf) / det
        Fb = (swf - Fs * swa) / sw
        chi2 = swff - 2 * Fb * swf - 2 * Fs * swaf + Fb**2 * sw + 2 * Fb * Fs * swa + Fs**2 * swaa
        loss = torch.nan_to_num(chi2, nan=0.0, posinf=0.0).sum()
        loss.backward()
        opt.step()
    with torch.no_grad():
        return (t0 + x[:, 0] * tE0, x[:, 1].clamp(np.log(1.0), np.log(3000)).exp(),
                x[:, 2].clamp(np.log(1e-3), np.log(3.0)).exp())


def fit_sources(T, Fx, sig):
    S = T.shape[0]
    W = torch.where(torch.isfinite(Fx), 1 / sig**2, torch.zeros_like(Fx))
    W = torch.nan_to_num(W)
    # brightest epoch (in sigma units) as t0 anchor
    med = torch.nanmedian(Fx, dim=1).values
    z = torch.nan_to_num((Fx - med[:, None]) / sig, nan=-1e9)
    tbr = torch.gather(torch.nan_to_num(T), 1, z.argmax(1, keepdim=True))[:, 0]
    tE, u0, off = np.meshgrid(TE_GRID, U0_GRID, T0_OFF, indexing="ij")
    tE, u0, off = (torch.tensor(x.ravel(), device=DEV, dtype=torch.float64) for x in (tE, u0, off))
    t0s = tbr[:, None] + off[None, :] * tE[None, :]
    c, Fs, Fb = grid_fit(T, Fx, W, t0s, tE.expand(S, -1), u0.expand(S, -1))
    k = c.argmin(1)
    bt0, btE, bu0 = t0s[torch.arange(S), k], tE[k], u0[k]
    # refinement grid around the best coarse model
    f_t0 = torch.tensor([-0.2, -0.1, 0, 0.1, 0.2], device=DEV, dtype=torch.float64)
    f_tE = torch.tensor([0.7, 0.85, 1.0, 1.2, 1.4], device=DEV, dtype=torch.float64)
    f_u0 = torch.tensor([0.5, 0.7, 1.0, 1.4, 2.0], device=DEV, dtype=torch.float64)
    a, b_, c_ = torch.meshgrid(f_t0, f_tE, f_u0, indexing="ij")
    a, b_, c_ = a.ravel(), b_.ravel(), c_.ravel()
    t0r = bt0[:, None] + a[None, :] * btE[:, None]
    tEr = btE[:, None] * b_[None, :]
    u0r = torch.clamp(bu0[:, None] * c_[None, :], 0.003, 2.0)
    c2, Fs2, Fb2 = grid_fit(T, Fx, W, t0r, tEr, u0r)
    k2 = c2.argmin(1)
    ar = torch.arange(S)
    t0g, tEg, u0g = t0r[ar, k2], tEr[ar, k2], u0r[ar, k2]
    # continuous refinement: Adam on (dt0/tE, ln tE, ln u0), Fs/Fb solved linearly (differentiable)
    t0g, tEg, u0g = adam_refine(T, Fx, W, t0g, tEg, u0g)
    c3, Fs3, Fb3 = grid_fit(T, Fx, W, t0g[:, None], tEg[:, None], u0g[:, None])
    use3 = c3[:, 0] <= c2[ar, k2]
    best = dict(t0=torch.where(use3, t0g, t0r[ar, k2]), tE=torch.where(use3, tEg, tEr[ar, k2]),
                u0=torch.where(use3, u0g, u0r[ar, k2]), Fs=torch.where(use3, Fs3[:, 0], Fs2[ar, k2]),
                Fb=torch.where(use3, Fb3[:, 0], Fb2[ar, k2]), chi2=torch.minimum(c3[:, 0], c2[ar, k2]))
    # flat model and event diagnostics
    sw = W.sum(1)
    fbar = (W * torch.nan_to_num(Fx)).sum(1) / sw
    chi2_flat = (W * (torch.nan_to_num(Fx) - fbar[:, None]) ** 2).sum(1)
    tau = (torch.nan_to_num(T) - best["t0"][:, None]) / best["tE"][:, None]
    A = magn(torch.sqrt(tau**2 + best["u0"][:, None] ** 2))
    valid = W > 0
    inev = (A > 1.1) & valid
    out = (A < 1.02) & valid
    resid2 = W * (torch.nan_to_num(Fx) - best["Fb"][:, None] - best["Fs"][:, None] * A) ** 2
    n = valid.sum(1)
    best.update(
        chi2_flat=chi2_flat, dchi2=chi2_flat - best["chi2"],
        chi2nu=best["chi2"] / torch.clamp(n - 5, min=1),
        # robust reduced chi2 of the baseline: median of r^2 / 0.455 (median of chi2 with 1 dof)
        chi2nu_out=torch.nanmedian(torch.where(out, resid2, torch.full_like(resid2, float("nan"))), dim=1).values / 0.455,
        n_event=inev.sum(1), n_rise=(inev & (tau < 0)).sum(1), n_fall=(inev & (tau > 0)).sum(1),
        fs=best["Fs"] / (best["Fs"] + best["Fb"]),
        amax=magn(best["u0"]),
    )
    return {k: v.detach().cpu().numpy() for k, v in best.items()}


def is_nonlens_pool(df: pd.DataFrame) -> pd.Series:
    """Large (> 1 mag), well-sampled, single-episode brightenings on a flat baseline that are NOT
    lens-shaped: kept for the 'interesting non-lens' analysis (FUor-like, mergers, outbursts)."""
    with np.errstate(all="ignore"):
        dm = 2.5 * np.log10((df.Fs * df.amax + df.Fb) / (df.Fs + df.Fb))
        ratio = df.chi2 / df.chi2_flat
    return ((dm > 1) & (ratio > 0.1) & (ratio < 0.5) & (df.chi2nu_out < 2) & (df.n_event >= 8)
            & (df.n_rise >= 2) & (df.n_fall >= 2) & (df.tE > 30) & (df.g_med < 19) & ~df.candidate)


def is_candidate(df: pd.DataFrame) -> pd.Series:
    # Gaia sampling is sparse: require magnified epochs on both sides of t0, a lens model that
    # explains >= 90% of the variance, and a flat baseline outside the event.
    return ((df.dchi2 > 300) & (df.chi2 / df.chi2_flat < 0.1) & (df.chi2nu_out < 3) & (df.n_rise >= 1)
            & (df.n_fall >= 1) & (df.n_event >= 4) & (df.fs > 0.05) & (df.fs < 1.3) & (df.tE > 5) & (df.tE < 1500))


def process(tb, path: str) -> dict:
    sid = tb.column("source_id").to_numpy()
    t = tb.column("g_obs_time").to_numpy(zero_copy_only=False).astype(np.float64)
    f = tb.column("g_flux").to_numpy(zero_copy_only=False).astype(np.float64)
    e = tb.column("g_flux_error").to_numpy(zero_copy_only=False).astype(np.float64)
    ok = np.isfinite(t) & np.isfinite(f) & np.isfinite(e) & (f > 0) & (e > 0)
    sid, t, f, e = sid[ok], t[ok], f[ok], e[ok]
    if len(sid) and np.any(np.diff(sid) < 0):
        o = np.argsort(sid, kind="stable")
        sid, t, f, e = sid[o], t[o], f[o], e[o]
    uniq, start, cnt = np.unique(sid, return_index=True, return_counts=True)
    # median flux per source (CPU, fast via reduceat on sorted-within-source would need sorting by flux;
    # use pandas groupby median)
    medf = pd.Series(f).groupby(np.repeat(np.arange(len(uniq)), cnt)).median().values
    gmag = ZP - 2.5 * np.log10(medf)
    keep_src = (cnt >= MIN_EPOCHS) & (gmag < G_MAX)
    sel = np.repeat(keep_src, cnt)
    sid, t, f, e = sid[sel], t[sel], f[sel], e[sel]
    stats = dict(n_src=len(uniq), n_kept=int(keep_src.sum()), n_survive=0, n_fit=0, n_cand=0)
    if not len(sid):
        return stats
    # same in-memory data: 'anything weird' statistics and dimming detector (CPU, ~1 s per file)
    od = oddity.run(sid, t, f, e, Path(path).stem)
    stats.update(n_odd=od["n_odd"], n_dim=od["n_dim_event"])
    with open(OUTD / "done_odd.txt", "a") as fh:
        fh.write(path + "\n")
    if ODD_ONLY:
        return stats
    # batches of ~25k sources, sorted by epoch count to limit padding
    us, st, ct = np.unique(sid, return_index=True, return_counts=True)
    order = np.argsort(ct, kind="stable")
    results, lcs = [], []
    for bstart in range(0, len(us), 25000):
        idx = order[bstart:bstart + 25000]
        rows = np.concatenate([np.arange(st[i], st[i] + ct[i]) for i in idx])
        u_, cnt_, T, Fx, Ex = to_padded(sid[rows], t[rows], f[rows], e[rows])
        keep, med, sig, nb = prefilter(Fx, Ex)
        ki = torch.nonzero(keep)[:, 0]
        stats["n_survive"] += int(len(ki))
        for c0 in range(0, len(ki), 4000):
            kk = ki[c0:c0 + 4000]
            res = fit_sources(T[kk], Fx[kk], sig[kk])
            df = pd.DataFrame(res)
            df.insert(0, "source_id", u_[kk.cpu().numpy()])
            df["n"] = cnt_[kk.cpu().numpy()]
            df["n_bright4"] = nb[kk].cpu().numpy()
            df["g_med"] = ZP - 2.5 * np.log10(med[kk].cpu().numpy())
            df = df[df.dchi2 > 50]
            results.append(df)
        del T, Fx, Ex, sig
    if results:
        df = pd.concat(results, ignore_index=True)
        df["file"] = path
        df["candidate"] = is_candidate(df)
        stats["n_fit"], stats["n_cand"] = len(df), int(df.candidate.sum())
        name = Path(path).stem
        if len(df):
            df.to_parquet(OUTD / "fits" / f"{name}.parquet")
        pool = df[is_nonlens_pool(df)]
        if len(pool):
            m = np.isin(sid, pool.source_id.values)
            pd.DataFrame(dict(source_id=sid[m], t=t[m], f=f[m], e=e[m])).to_parquet(OUTD / "lc_nonlens" / f"{name}.parquet")
        cands = df[df.candidate]
        if len(cands):
            m = np.isin(sid, cands.source_id.values)
            pd.DataFrame(dict(source_id=sid[m], t=t[m], f=f[m], e=e[m])).to_parquet(OUTD / "lc" / f"{name}.parquet")
            for r in cands.sort_values("dchi2", ascending=False).head(5).itertuples():
                if r.dchi2 > 1000:
                    log("search", f"CANDIDATE {r.source_id} G={r.g_med:.2f} t0={r.t0 + 2455197.5:.1f} tE={r.tE:.0f}d "
                                  f"u0={r.u0:.3f} fs={r.fs:.2f} dchi2={r.dchi2:.0f} chi2nu={r.chi2nu:.2f}")
        stats["df"] = df
    return stats


# ----------------------------------------------------------------------------- driver
def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--validate", action="store_true")
    ap.add_argument("--max-files", type=int, default=0)
    ap.add_argument("--workers", type=int, default=16)
    ap.add_argument("--odd-only", action="store_true", help="oddity/dimming pass over already-searched files")
    a = ap.parse_args()
    bp = BulkProduct("Photometry/EpochPhotometry")
    if a.validate:
        files = [next(iter(bp.locate([VALIDATE_SID])))[0]]
    else:
        order_cache = OUTD / "file_order.txt"
        if not order_cache.exists():
            order_cache.write_text("\n".join(file_order(bp)))
        files = order_cache.read_text().split("\n")
    done_f = OUTD / "done.txt"
    done = set(done_f.read_text().split("\n")) if done_f.exists() and not a.validate else set()
    todo = [p for p in files if p not in done]
    if a.odd_only:
        global ODD_ONLY
        ODD_ONLY = True
        df_ = OUTD / "done_odd.txt"
        done_odd = set(df_.read_text().split("\n")) if df_.exists() else set()
        todo = [p for p in files if p in done and p not in done_odd]
        done = set()
    if a.max_files:
        todo = todo[: a.max_files]
    job = Job("odd_pass" if a.odd_only else ("lens_search" if not a.validate else "lens_search_validate"), len(todo) + len(done & set(files)),
              f"GPU microlensing search ({DEV}), {len(todo)} files to do, {len(done)} already done")
    job.done = len(done & set(files))
    tot = dict(n_src=0, n_kept=0, n_survive=0, n_fit=0, n_cand=0, mb=0.0)
    t_start = time.time()
    q: queue.Queue = queue.Queue(maxsize=12)

    def producer():
        with ThreadPoolExecutor(a.workers) as ex:
            futs = []
            for p in todo:
                futs.append((p, ex.submit(read_file, bp, p)))
                while len([1 for _, fu in futs if not fu.done()]) >= a.workers:
                    time.sleep(0.2)
                    futs = _drain(futs)
                futs = _drain(futs)
            while futs:
                time.sleep(0.2)
                futs = _drain(futs)
        q.put(None)

    def _drain(futs):
        rest = []
        for p, fu in futs:
            if fu.done():
                try:
                    q.put((p, fu.result()))
                except Exception as ex:  # noqa: BLE001
                    log("search", f"SKIP {p}: {type(ex).__name__} {str(ex)[:100]}")
            else:
                rest.append((p, fu))
        return rest

    threading.Thread(target=producer, daemon=True).start()
    n_done = 0
    while True:
        item = q.get()
        if item is None:
            break
        p, tb = item
        try:
            st = process(tb, p)
        except torch.cuda.OutOfMemoryError:
            torch.cuda.empty_cache()
            log("search", f"OOM on {p}, skipped (will retry next run)")
            continue
        tot["mb"] += tb.nbytes / 1e6
        for k in ("n_src", "n_kept", "n_survive", "n_fit", "n_cand"):
            tot[k] += st[k]
        if a.validate and "df" in st:
            hit = st["df"][st["df"].source_id == VALIDATE_SID]
            log("search", "VALIDATE target row:\n" + (hit.T.to_string() if len(hit) else "target NOT recovered"))
        tot["n_odd"] = tot.get("n_odd", 0) + st.get("n_odd", 0)
        tot["n_dim"] = tot.get("n_dim", 0) + st.get("n_dim", 0)
        if not a.validate and not a.odd_only:
            with open(done_f, "a") as fh:
                fh.write(p + "\n")
        n_done += 1
        el = time.time() - t_start
        job.update(job.done + 1, sources=f"{tot['n_src'] / 1e6:.1f}M", fitted=tot["n_survive"],
                   candidates=tot["n_cand"], MBps=f"{tot['mb'] / el:.0f}", gpu_mem=f"{torch.cuda.max_memory_allocated() / 1e9:.1f}GB")
        if n_done % 20 == 0 or a.validate:
            log("search", f"{job.done}/{job.total} files | {tot['n_src'] / 1e6:.1f}M sources, {tot['n_kept'] / 1e6:.1f}M G<{G_MAX} "
                          f"| {tot['n_survive']} prefilter survivors | {tot['n_cand']} candidates | {tot.get('n_odd', 0)} odd, {tot.get('n_dim', 0)} dimming | "
                          f"{tot['mb'] / el:.0f} MB/s in-memory | ETA {job.eta()}")
    job.finish(f"{tot['n_src'] / 1e6:.1f}M sources, {tot['n_cand']} candidates")


if __name__ == "__main__":
    main()
