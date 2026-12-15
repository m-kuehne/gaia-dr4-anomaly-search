"""'Interesting non-lens' analysis: shape features of real (non-artefact) brightenings that are not
microlensing, and rule-based flags for rare classes worth a closer look.

Inputs
  * lensing candidates judged non-lens: review.csv rows that are not artefacts but are known
    variables, ASAS-SN impostors, colour-inconsistent, or have a rejected/doubtful verdict
  * the non-lens pool saved by the search: data/search/lc_nonlens/*.parquet (G only)
  * backfilled full light curves: data/search/nonlens/backfill_targets.csv -> data/lc/<sid>.parquet
Full G/BP/RP light curves (data/lc) are used when present (colour features), else G only.

Features (Gaia G, magnitudes; dm > 0 = brighter than quiescence)
  base        quiescent level: 75th percentile of G (robust to long outbursts)
  amp         2nd-largest brightening (one outlier cannot make an outburst)
  n_ep        episodes: epochs brighter than amp/2, split at gaps > 150 d
  rise, decl  days from first bright epoch to peak, and from peak to last bright epoch
  plateau     span of epochs brighter than 0.7 amp in the main episode
  ongoing     still brighter than amp/2 in the last 3 epochs
  pre         days of data before the episode starts (an outburst needs a quiescent start)
  ep_cv_amp, ep_cv_gap   amplitude / spacing scatter of episodes (regularity)
  dcol_peak   BP-RP at the brightest epochs minus quiescent BP-RP (> 0 = redder)
  dcol_late   BP-RP in the second half of the decline minus at peak

Rare-type rules (flags; several may apply)
  fuor_like      amp >= 1, single episode, rise >= 60 d, plateau >= 300 d or ongoing, pre >= 200 d, |b| < 20
  merger_like    amp >= 1.5, single episode, decline >= 100 d, reddens by >= 0.3 during the decline
  highlat_burst  |b| > 20, amp >= 1, episode <= 60 d, <= 2 episodes
  periodic_bumps >= 3 episodes of >= 2 epochs each, 0.3 <= amp < 1, amplitudes within 30%, spacing within 15%
  big_outburst   amp >= 2, single episode, |b| < 10 (generic large isolated outburst)
"""
from __future__ import annotations

import glob
import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).parent))
from status import log  # noqa: E402

ROOT = Path(__file__).parent.parent
SRCH = ROOT / "data" / "search"
OUT = SRCH / "nonlens"
ZP = 25.6874
OFF = 2455197.5


def _load_g(sid, pool_lc):
    f = ROOT / "data" / "lc" / f"{sid}.parquet"
    if f.exists():
        g = pd.read_parquet(f)
        ok = np.isfinite(g.g_mag) & np.isfinite(g.g_obs_time)
        return g[ok].sort_values("g_obs_time"), True
    g = pool_lc.get(sid)
    if g is None:
        return None, False
    g = g[g.f > 0].sort_values("t")
    return pd.DataFrame(dict(g_obs_time=g.t.values, g_mag=ZP - 2.5 * np.log10(g.f.values))), False


def features(g: pd.DataFrame, full: bool) -> dict:
    t, m = g.g_obs_time.values, g.g_mag.values
    if len(t) < 15:
        return {}
    base = np.percentile(m, 75)
    dm = base - m
    srt = np.sort(dm)
    amp = srt[-2]
    if amp <= 0.05:
        return {}
    br = dm > 0.5 * amp
    tb = t[br]
    cut = np.where(np.diff(tb) > 150)[0]
    eps = np.split(np.arange(len(tb)), cut + 1)
    ep_t = [tb[e] for e in eps]
    ep_amp = [dm[br][e].max() for e in eps]
    k = int(np.argmax(ep_amp))
    t1, t2 = ep_t[k][0], ep_t[k][-1]
    w = (t >= t1) & (t <= t2)
    tpk = t[w][np.argmax(dm[w])]
    p70 = t[w & (dm > 0.7 * amp)]
    out = dict(n=len(t), base=base, amp=amp, n_ep=len(eps), rise=tpk - t1, decl=t2 - tpk,
               plateau=(p70.max() - p70.min()) if len(p70) else 0.0,
               ongoing=bool(np.all(dm[-3:] > 0.5 * amp)), pre=t1 - t[0], t_peak=tpk + OFF,
               ep_min_n=min(len(e) for e in ep_t),
               ep_min_vis=min(1 + int(np.sum(np.diff(e) > 2)) for e in ep_t),
               main_vis=1 + int(np.sum(np.diff(ep_t[k]) > 2)), main_n=len(ep_t[k]),
               win_frac=float(br[w].mean()), win_low=int(np.sum(dm[w] < -0.2)),
               ep_cv_amp=np.std(ep_amp) / np.mean(ep_amp) if len(eps) >= 3 else np.nan,
               ep_cv_gap=(np.std(np.diff([e.mean() for e in ep_t])) / np.mean(np.diff([e.mean() for e in ep_t])))
               if len(eps) >= 3 else np.nan, full=full)
    if full and {"bp_mag", "rp_mag"} <= set(g.columns):
        col = (g.bp_mag - g.rp_mag).values
        okc = np.isfinite(col)
        q = okc & (dm < 0.2 * amp)
        pk = okc & (dm > 0.7 * amp)
        late = okc & (t > tpk + (t2 - tpk) / 2) & (t <= t2 + 60)
        if q.sum() >= 3 and pk.sum() >= 1:
            out["dcol_peak"] = np.median(col[pk]) - np.median(col[q])
            if late.sum() >= 1:
                out["dcol_late"] = np.median(col[late]) - np.median(col[pk])
    return out


def classify(f: pd.DataFrame) -> pd.DataFrame:
    ab = f.b.abs()
    single = f.n_ep == 1
    f["fuor_like"] = (f.amp >= 1) & single & (f.rise >= 60) & ((f.plateau >= 300) | f.ongoing) & (f.pre >= 200) & (ab < 20)
    f["merger_like"] = (f.amp >= 1.5) & single & (f.decl >= 100) & (f.get("dcol_late", np.nan) >= 0.3)
    # the outburst must be seen on >= 2 transits (both fields of view of one visit, or several visits):
    # lone single-transit spikes are dominated by scan artefacts
    f["highlat_burst"] = ((ab > 20) & (f.amp >= 1) & ((f.rise + f.decl) <= 60) & (f.n_ep <= 2) & (f.main_n >= 2) & (f.win_frac >= 0.9)
                           & (f.win_low == 0))  # no transit inside the burst far below the baseline (mixed scans)
    f["periodic_bumps"] = ((f.n_ep >= 3) & (f.amp >= 0.3) & (f.amp < 1) & (f.ep_cv_amp < 0.3) & (f.ep_cv_gap < 0.15)
                           & (f.ep_min_n >= 2) & (f.ep_min_vis >= 2))  # each bump over >= 2 visits (not flares)
    f["big_outburst"] = (f.amp >= 2) & single & (ab < 10) & (f.main_n >= 2) & (f.win_frac >= 0.9) & (f.win_low == 0)
    types = ["fuor_like", "merger_like", "highlat_burst", "periodic_bumps", "big_outburst"]
    f["types"] = f[types].apply(lambda r: ",".join(t for t in types if r[t]), axis=1)
    return f


def sample() -> tuple[pd.DataFrame, dict]:
    rows = []
    rv = SRCH / "triage" / "review.csv"
    if rv.exists():
        c = pd.read_csv(rv)
        vf = ROOT / "docs" / "followup" / "verdicts.csv"
        v = pd.read_csv(vf) if vf.exists() else pd.DataFrame(columns=["source_id", "verdict"])
        bad = set(v[v.verdict.isin(["rejected", "doubtful"])].source_id)
        nl = c[~c.artefact & ~c.known.astype(bool) & (c.known_variable | c.impostor | (c.colour_ok == 0) | c.source_id.isin(bad))]
        rows.append(nl[["source_id", "l", "b", "g_med", "vsx"]].assign(origin="candidate"))
    pool_lc = {}
    for p in glob.glob(str(SRCH / "lc_nonlens" / "*.parquet")):
        for sid, g in pd.read_parquet(p).groupby("source_id"):
            pool_lc[int(sid)] = g
    bf = OUT / "backfill_targets.csv"
    ids = list(pool_lc)
    if bf.exists():
        ids += [s for s in pd.read_csv(bf).source_id if (ROOT / "data" / "lc" / f"{s}.parquet").exists()]
    ids = [s for s in dict.fromkeys(ids) if not (rows and s in set(rows[0].source_id))]
    if ids:
        from astropy_healpix import HEALPix
        from astropy.coordinates import SkyCoord
        hp = HEALPix(nside=2**12, order="nested")
        lon, lat = hp.healpix_to_lonlat(np.array(ids, dtype=np.int64) >> 35)
        gal = SkyCoord(lon, lat).galactic
        rows.append(pd.DataFrame(dict(source_id=ids, l=gal.l.deg, b=gal.b.deg, g_med=np.nan, vsx="", origin="pool")))
    return pd.concat(rows, ignore_index=True), pool_lc


def plot(r, g, path):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    fig, ax = plt.subplots(figsize=(11, 4))
    t = g.g_obs_time.values + OFF - 2450000
    ax.plot(t, g.g_mag, "k.", ms=4, label="G")
    if "bp_mag" in g:
        ax.plot(t, g.bp_mag - np.nanmedian(g.bp_mag) + np.nanmedian(g.g_mag) - 0.6, ".", c="C0", ms=3, label="BP (offset)")
        ax.plot(t, g.rp_mag - np.nanmedian(g.rp_mag) + np.nanmedian(g.g_mag) + 0.6, ".", c="C3", ms=3, label="RP (offset)")
    ax.invert_yaxis(); ax.legend(fontsize=8); ax.set_xlabel("BJD - 2450000"); ax.set_ylabel("mag")
    ax.set_title(f"{r.source_id}  [{r.types}]  l={r.l:.1f} b={r.b:.1f}  amp={r.amp:.2f}  episodes={r.n_ep}  "
                 f"rise={r.rise:.0f}d decl={r.decl:.0f}d plateau={r.plateau:.0f}d  {r.vsx if isinstance(r.vsx, str) else ''}",
                 fontsize=8)
    fig.tight_layout(); fig.savefig(path, dpi=80); plt.close(fig)


def run():
    OUT.mkdir(parents=True, exist_ok=True)
    (OUT / "plots").mkdir(exist_ok=True)
    s, pool_lc = sample()
    feats = []
    for r in s.itertuples(index=False):
        g, full = _load_g(r.source_id, pool_lc)
        if g is None:
            continue
        f = features(g, full)
        if f:
            feats.append(dict(source_id=r.source_id, **f))
    f = s.merge(pd.DataFrame(feats), on="source_id")
    f = classify(f)
    # shared-date systematics: flagged brightenings whose bright dates coincide with deviant dates of
    # other stars in the same ~1.8 deg cell (saved pool / dimming light curves) are scan artefacts
    dev = {}
    for p in glob.glob(str(SRCH / "lc_dim" / "*.parquet")) + glob.glob(str(SRCH / "lc_nonlens" / "*.parquet")):
        for sid, g in pd.read_parquet(p).groupby("source_id"):
            mm = ZP - 2.5 * np.log10(g.f.values)
            md = np.median(mm)
            sg = max(1.4826 * np.median(np.abs(mm - md)), 0.02)
            dev[int(sid)] = set(np.round(g.t.values[np.abs(mm - md) > max(4 * sg, 0.1)]).astype(int))
    cell = lambda x: int(x) >> (35 + 2 * (12 - 5))  # noqa: E731
    shared = []
    for r in f.itertuples(index=False):
        if r.types == "":
            shared.append(0)
            continue
        g, _ = _load_g(r.source_id, pool_lc)
        mm = g.g_mag.values
        mine = set(np.round(g.g_obs_time.values[(np.percentile(mm, 75) - mm) > 0.5 * r.amp]).astype(int))
        mine |= {d + 1 for d in mine} | {d - 1 for d in mine}
        n = sum(1 for s2, ds in dev.items() if s2 != r.source_id and cell(s2) == cell(r.source_id) and len(mine & ds) >= 2)
        shared.append(n)
    f["date_cluster"] = np.array(shared) >= 1
    f.loc[f.date_cluster, "types"] = ""
    for t_ in ["fuor_like", "merger_like", "highlat_burst", "periodic_bumps", "big_outburst"]:
        f.loc[f.date_cluster, t_] = False
    # bright neighbour (>= 2 mag brighter within 4"): its light fakes outbursts at some scan angles
    f["nb_dmag"] = np.nan
    if (f.types != "").any():
        try:
            import triage
            from astropy_healpix import HEALPix
            hp = HEALPix(nside=2**12, order="nested")
            q = f[f.types != ""].copy()
            lon, lat = hp.healpix_to_lonlat(q.source_id.values.astype(np.int64) >> 35)
            q["ra"], q["dec"], q["pos_approx"] = lon.deg, lat.deg, True
            q["g_med"] = q["base"] if "base" in q else np.nan
            nb = triage.bright_neighbour(q[["source_id", "ra", "dec", "g_med", "pos_approx"]])
            if len(nb) and "nb_dmag" in nb:
                cols = [c for c in ["source_id", "nb_dmag", "in_dr3", "cone_gmin"] if c in nb]
                f = f.drop(columns="nb_dmag").merge(nb[cols], on="source_id", how="left")
                bad = f.nb_dmag.notna()
                # not in DR3 at all (DR4-only source) with a much brighter star within ~1': likely a spurious
                # detection on a bright star's image (ghost / diffraction feature)
                if "cone_gmin" in f:
                    bad |= (f.in_dr3 == False) & (f.cone_gmin < f.base - 2)  # noqa: E712
                f.loc[bad, "types"] = ""
                for t_ in ["fuor_like", "merger_like", "highlat_burst", "periodic_bumps", "big_outburst"]:
                    f.loc[bad, t_] = False
        except Exception as ex:  # noqa: BLE001
            log("nonlens", f"bright-neighbour check failed: {ex}")
    if (f.types != "").any():
        pq = dr3_pqso(f.source_id[f.types != ""])
        f["pqso"] = f.source_id.map(lambda x: pq.get(int(x), np.nan))
        q = ~(f.pqso <= 0.5)  # quasar, or lookup failed (retried next pass)
        mq = milliquas(f.source_id[(f.types != "") & ~q])
        f["milliquas"] = f.source_id.map(lambda x: mq.get(int(x), np.nan))
        q |= ~(f.milliquas == 0) & (f.types != "")  # known AGN, or lookup failed
        f.loc[q, "types"] = ""
        for t_ in ["fuor_like", "merger_like", "highlat_burst", "periodic_bumps", "big_outburst"]:
            f.loc[q, t_] = False
    # label known VSX variables whose triage VSX field is empty (triage lookup may have failed)
    if (f.types != "").any():
        nov = (f.types != "") & f.vsx.astype(str).str.strip().isin(["", "nan", "None"])
        if nov.any():
            vx = vsx_match(f.source_id[nov])
            hit = nov & (f.source_id.map(lambda x: vx.get(int(x), 0)).fillna(0) > 0)
            f["vsx"] = f.vsx.astype(object)
            f.loc[hit, "vsx"] = "VSX(3as)"
    # flare stars: single-visit bursts on red, intrinsically faint stars (M dwarfs)
    if (f.types != "").any():
        src = dr4_source(f.source_id[f.types != ""])
        if len(src):
            f = f.drop(columns=[c for c in ("bp_rp", "abs_g") if c in f]).merge(
                src[["source_id", "bp_rp", "parallax", "phot_g_mean_mag"]].rename(columns={"parallax": "plx_dr4"}),
                on="source_id", how="left")
            f["abs_g"] = f.phot_g_mean_mag + 5 * np.log10(f.plx_dr4.clip(lower=1e-3) / 100)
            fl_star = (f.types != "") & (f.bp_rp > 1.8) & (f.abs_g > 7.5) & (f.main_vis <= 1)
            f.loc[fl_star, "types"] = ""
            for t_ in ["fuor_like", "merger_like", "highlat_burst", "periodic_bumps", "big_outburst"]:
                f.loc[fl_star, t_] = False
    f.to_csv(OUT / "features.csv", index=False)
    fl = f[f.types != ""].sort_values("amp", ascending=False)
    fl.to_csv(OUT / "flagged.csv", index=False)
    for p in (OUT / "plots").glob("*.png"):
        p.unlink()
    for i, r in enumerate(fl.head(60).itertuples(index=False)):
        g, _ = _load_g(r.source_id, pool_lc)
        plot(r, g, OUT / "plots" / f"{i + 1:03d}_{r.source_id}.png")
    counts = {t: int(f[t].sum()) for t in ["fuor_like", "merger_like", "highlat_burst", "periodic_bumps", "big_outburst"]}
    log("nonlens", f"{len(f)} non-lens brightenings analysed ({int((f.origin == 'candidate').sum())} from candidates, "
                   f"{int((f.origin == 'pool').sum())} from pool); flagged {len(fl)}: {counts}")
    return f


def dr3_pqso(ids) -> dict:
    """Quasar score per source from Gaia DR3 (CfA / CDS VizieR), cached; failed lookups not cached.
    Returns PQSO (DSC quasar probability) if the source is also astrometrically extragalactic
    (proper motion and parallax both < 4 sigma), else 0. -1: no DSC result / not found.
    (PQSO alone is not enough: blue Galactic objects such as dwarf novae get high PQSO.)"""
    import requests
    cache = OUT / "dr3_quasar.csv"
    known = pd.read_csv(cache) if cache.exists() else pd.DataFrame(columns=["source_id", "pqso"])
    have = dict(zip(known.source_id.astype("int64"), known.pqso))
    new = []
    for sid in ids:
        sid = int(sid)
        if sid in have:
            continue
        for host in ("vizier.cfa.harvard.edu", "vizier.cds.unistra.fr"):
            try:
                tx = requests.get(f"https://{host}/viz-bin/asu-tsv?-source=I/355/gaiadr3&Source={sid}"
                                  "&-out=Source,PQSO,Plx,e_Plx,pmRA,e_pmRA,pmDE,e_pmDE", timeout=60).text
            except requests.RequestException:
                continue
            if "QUERY_STATUS=ERROR" in tx or "<html" in tx[:500].lower() or "\nSource\t" not in tx:
                continue
            rows = [ln.split("\t") for ln in tx.splitlines() if ln.strip() and ln.strip()[0].isdigit()]
            v = -1.0
            if rows:
                x = [float(a) if a.strip() else np.nan for a in rows[0][1:8]]
                pq, plx, eplx, pmra, epmra, pmde, epmde = x
                if np.isfinite(pq):
                    pm_snr = np.hypot(pmra / epmra, pmde / epmde) if np.isfinite(pmra) else 0.0
                    plx_snr = plx / eplx if np.isfinite(plx) else 0.0
                    v = pq if (pm_snr < 4 and plx_snr < 4) else 0.0
            have[sid] = v
            new.append(dict(source_id=sid, pqso=v))
            break
    if new:
        pd.concat([known, pd.DataFrame(new)], ignore_index=True).to_csv(cache, index=False)
    return have


def milliquas(ids) -> dict:
    """Known AGN/quasar within 3" in Milliquas (VII/290, via VizieR) at the exact DR3 position.
    1 match, 0 none; failed lookups not cached."""
    return cat_match(ids, "VII/290", "Name,Type,z", "milliquas")


def vsx_match(ids) -> dict:
    """Known variable (any type) within 3" in VSX (B/vsx/vsx) at the exact DR3 position."""
    return cat_match(ids, "B/vsx/vsx", "Name,Type", "vsx_match")


def cat_match(ids, catalog: str, outcols: str, cache_name: str) -> dict:
    import requests
    cache = OUT / f"{cache_name}.csv"
    known = pd.read_csv(cache) if cache.exists() else pd.DataFrame(columns=["source_id", "mq"])
    have = dict(zip(known.source_id.astype("int64"), known.mq))
    new = []
    for sid in ids:
        sid = int(sid)
        if sid in have:
            continue
        val = None
        for host in ("vizier.cfa.harvard.edu", "vizier.cds.unistra.fr"):
            try:
                tx = requests.get(f"https://{host}/viz-bin/asu-tsv?-source=I/355/gaiadr3&Source={sid}"
                                  "&-out=Source,RA_ICRS,DE_ICRS", timeout=60).text
                if "QUERY_STATUS=ERROR" in tx or "<html" in tx[:500].lower() or "\nSource\t" not in tx:
                    continue
                rows = [ln.split("\t") for ln in tx.splitlines() if ln.strip() and ln.strip()[0].isdigit()]
                if not rows:
                    val = 0
                    break
                ra, de = float(rows[0][1]), float(rows[0][2])
                tx = requests.get(f"https://{host}/viz-bin/asu-tsv?-source={catalog}&-c={ra}{de:+}&-c.rs=3"
                                  f"&-out={outcols}", timeout=60).text
                if "QUERY_STATUS=ERROR" in tx or "<html" in tx[:500].lower() or "#RESOURCE" not in tx:
                    continue
                lines = tx.splitlines()
                dash = [i for i, ln in enumerate(lines) if ln.startswith("---")]
                val = int(bool(dash) and any(ln.strip() for ln in lines[dash[0] + 1:] if not ln.startswith("#")))
                break
            except requests.RequestException:
                continue
        if val is not None:
            have[sid] = val
            new.append(dict(source_id=sid, mq=val))
    if new:
        pd.concat([known, pd.DataFrame(new)], ignore_index=True).to_csv(cache, index=False)
    return have


def dr4_source(ids) -> pd.DataFrame:
    """Colour, parallax and position from the DR4 GaiaSource bulk product (CDN, not VizieR), cached."""
    cache = OUT / "dr4_source.parquet"
    have = pd.read_parquet(cache) if cache.exists() else pd.DataFrame(columns=["source_id"])
    todo = [int(x) for x in ids if int(x) not in set(have.source_id.astype("int64"))]
    if todo:
        try:
            from bulk import BulkProduct
            r = BulkProduct("GaiaSource").fetch(todo, workers=4)
            cols = ["source_id", "ra", "dec", "phot_g_mean_mag", "bp_rp", "parallax", "parallax_error", "ruwe"]
            new = pd.concat([d[[c for c in cols if c in d]] for d in r.values()], ignore_index=True) if r else None
            if new is not None and len(new):
                have = pd.concat([have, new], ignore_index=True).drop_duplicates("source_id")
                have.to_parquet(cache)
        except Exception as ex:  # noqa: BLE001
            log("nonlens", f"DR4 GaiaSource fetch failed: {ex}")
    return have


def run_dimming():
    """Review the dimming events found in the stream (data/search/lc_dim, flags in data/search/odd).
    Flag 'deep_dimming': depth (2nd-faintest epoch vs median) >= 0.5 mag, dim episode >= 30 d, a flat
    out-of-dip baseline (robust scatter < 0.1 mag), a contiguous dip (>= 60% of the epochs inside the
    dip window are faint, >= 2 Gaia visits), and no other dimming star in the same ~1.8 deg cell
    sharing a dim date (crowding/calibration systematics hit neighbours on the same scans)."""
    (OUT / "dim_plots").mkdir(parents=True, exist_ok=True)
    odd = [pd.read_parquet(p) for p in glob.glob(str(SRCH / "odd" / "*.parquet"))]
    odd = pd.concat(odd, ignore_index=True) if odd else pd.DataFrame()
    if not len(odd) or "dim_event" not in odd:
        return pd.DataFrame()
    d = odd[odd.dim_event].copy()
    lcs = {}
    for p in glob.glob(str(SRCH / "lc_dim" / "*.parquet")):
        for sid, g in pd.read_parquet(p).groupby("source_id"):
            lcs[int(sid)] = g.sort_values("t")
    # a real dip is contiguous: inside the main dim window most epochs are faint, over >= 2 visits
    rows = []
    for sid in d.source_id:
        g = lcs.get(int(sid))
        if g is None:
            rows.append(dict(source_id=sid, win_frac=np.nan, dim_visits=0, dim_dates="", n_dim_lc=0))
            continue
        t0_ = g.t.values
        tw = np.zeros(len(t0_), bool)
        dup = np.diff(t0_) < 0.01
        tw[1:] |= dup
        tw[:-1] |= dup
        g = g[~tw]
        m = ZP - 2.5 * np.log10(g.f.values)
        t = g.t.values
        med = np.median(m)
        sig = 1.4826 * np.median(np.abs(m - med))
        dim = (m - med) > np.maximum(4 * sig, 0.1)
        td = t[dim]
        if len(td) < 2:
            rows.append(dict(source_id=sid, win_frac=0.0, dim_visits=len(td), dim_dates="", n_dim_lc=len(td)))
            continue
        eps = np.split(td, np.nonzero(np.diff(td) > 60)[0] + 1)
        main = max(eps, key=len)
        inwin = (t >= main[0]) & (t <= main[-1])
        # short eclipses: a dim transit with a normal transit of the same visit (< 1 d away)
        nd_t = t[~dim]
        n_short = int(sum(np.any(np.abs(nd_t - x) < 1.0) for x in td))
        mo = m[~inwin & ~dim]
        base_sig = 1.4826 * float(np.median(np.abs(mo - np.median(mo)))) if len(mo) >= 10 else np.nan
        n_after = int(np.sum(~dim & (t > main[-1] + 1)))  # recovery: normal transits after the dip
        rows.append(dict(source_id=sid, base_sig=base_sig, n_short=n_short, n_after=n_after, win_frac=float(dim[inwin].mean()), n_dim_lc=int(dim.sum()),
                         dim_visits=1 + int(np.sum(np.diff(main) > 4)),
                         dim_dates=" ".join(str(int(x)) for x in np.unique(np.round(td)))))
    d = d.merge(pd.DataFrame(rows), on="source_id", how="left")
    d["deep_dimming"] = ((d.n_dim_lc >= 3) & (d.amp_dn >= 0.5) & (d.dim_span >= 30) & (d.sig < 0.1) & (d.win_frac >= 0.6)
                         & (d.dim_visits >= 3) & (d.base_sig < 0.06)
                         & (d.n_short <= 0.25 * d.n_dim_lc)
                         & (d.n_after >= 2))  # back to normal afterwards (not a one-way fade, e.g. quasars)  # not eclipses (dim and normal in one visit)
    from astropy_healpix import HEALPix
    from astropy.coordinates import SkyCoord
    hp = HEALPix(nside=2**12, order="nested")
    lon, lat = hp.healpix_to_lonlat(d.source_id.values.astype(np.int64) >> 35)
    gal = SkyCoord(lon, lat).galactic
    d["l"], d["b"] = gal.l.deg, gal.b.deg
    # epoch clusters: dims in nearby stars (same ~1.8 deg HEALPix cell) on the same dates are systematics
    d["cell"] = d.source_id.values.astype(np.int64) >> (35 + 2 * (12 - 5))
    shared = []
    for r in d.itertuples(index=False):
        mine = set(r.dim_dates.split()) if isinstance(r.dim_dates, str) else set()
        others = d[(d.cell == r.cell) & (d.source_id != r.source_id)].dim_dates.dropna()
        n = sum(1 for o in others if mine & set(o.split()))
        shared.append(n)
    d["dim_cluster"] = np.array(shared) >= 1
    d["deep_dimming"] = d.deep_dimming & ~d.dim_cluster
    # BP/RP must confirm the dip: >= 3 dim G epochs that have BP or RP fainter by >= 25% of the G drop
    # (faint G values without BP/RP are typically truncated windows or spurious duplicate transits)
    d["bprp_conf"] = np.nan
    if d.deep_dimming.any():
        import lightcurves
        ids = [int(x) for x in d.source_id[d.deep_dimming]]
        try:
            lightcurves.fetch(ids, out_dir=ROOT / "data" / "lc", workers=4)
        except Exception as ex:  # noqa: BLE001
            log("nonlens", f"dimming BP/RP fetch failed: {ex}")
        for sid in ids:
            fp = ROOT / "data" / "lc" / f"{sid}.parquet"
            if not fp.exists():
                continue
            g = pd.read_parquet(fp)
            dg = g.g_mag - g.g_mag.median()
            dbp = g.bp_mag - g.bp_mag.median()
            drp = g.rp_mag - g.rp_mag.median()
            dimg = dg > 0.2
            ok = dimg & ((dbp >= 0.25 * dg) | (drp >= 0.25 * dg))
            d.loc[d.source_id == sid, "bprp_conf"] = int(ok.sum())
        d["deep_dimming"] = d.deep_dimming & (d.bprp_conf.fillna(0) >= 3)
    # quasars: slow stochastic variability, common at high latitude
    d["pqso"] = np.nan
    if d.deep_dimming.any():
        pq = dr3_pqso(d.source_id[d.deep_dimming])
        d["pqso"] = d.source_id.map(lambda x: pq.get(int(x), np.nan))
        d["deep_dimming"] = d.deep_dimming & (d.pqso <= 0.5)  # NaN (lookup failed): wait for the next pass
        mq = milliquas(d.source_id[d.deep_dimming])
        d["deep_dimming"] = d.deep_dimming & (d.source_id.map(lambda x: mq.get(int(x), np.nan)) == 0)
        vx = vsx_match(d.source_id[d.deep_dimming])
        d["vsx_known"] = d.source_id.map(lambda x: vx.get(int(x), np.nan))
        d["deep_dimming"] = d.deep_dimming & (d.vsx_known == 0)
    # contamination by a bright neighbour (>= 2 mag brighter within 4"): fakes dips/brightenings
    d["ra"], d["dec"] = lon.deg, lat.deg
    d["nb_dmag"] = np.nan
    if d.deep_dimming.any():
        import triage
        q = d[d.deep_dimming].rename(columns={"gmed": "g_med"}).assign(pos_approx=True)
        nb = triage.bright_neighbour(q[["source_id", "ra", "dec", "g_med", "pos_approx"]])
        if len(nb) and "nb_dmag" in nb:
            d = d.drop(columns="nb_dmag").merge(nb[["source_id", "nb_dmag"]], on="source_id", how="left")
            d["deep_dimming"] = d.deep_dimming & d.nb_dmag.isna()
    d = d.sort_values(["deep_dimming", "amp_dn"], ascending=False)
    d.to_csv(OUT / "dimmings.csv", index=False)
    for q in (OUT / "dim_plots").glob("*.png"):
        q.unlink()
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    for i, r in enumerate(d[d.deep_dimming].head(40).itertuples(index=False)):
        g = lcs.get(int(r.source_id))
        if g is None:
            continue
        fig, ax = plt.subplots(figsize=(11, 3.5))
        ax.plot(g.t + OFF - 2450000, ZP - 2.5 * np.log10(g.f), "k.", ms=4)
        ax.invert_yaxis(); ax.set_xlabel("BJD - 2450000"); ax.set_ylabel("G")
        ax.set_title(f"{r.source_id}  l={r.l:.1f} b={r.b:.1f}  G={r.gmed:.2f}  depth={r.amp_dn:.2f}  span={r.dim_span:.0f} d  "
                     f"n_dim={r.n_dim}/{r.n}", fontsize=9)
        fig.tight_layout(); fig.savefig(OUT / "dim_plots" / f"{i + 1:03d}_{r.source_id}.png", dpi=80); plt.close(fig)
    log("nonlens", f"dimming: {len(d)} dimming events, {int(d.deep_dimming.sum())} deep (>= 0.5 mag, >= 30 d, flat baseline)")
    return d


if __name__ == "__main__":
    run()
    run_dimming()
