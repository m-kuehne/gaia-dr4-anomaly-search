"""Triage of lens_search candidates: artefacts, known events, colour test, ranked review list.

Steps (all on saved search output; no re-download of the bulk photometry):
 1. Candidates from data/search/fits/*.parquet (candidate == True).
 2. Gaia info (position, l/b, colour, RUWE) from the archive (cached; HEALPix position as fallback).
 3. Artefact flags
    - single_visit: all magnified epochs (A > 1.1) fall within one Gaia visit (< 4 d). These events
      cannot be confirmed from Gaia alone, and single-scan glitches look like this.
    - epoch_cluster: the peak time is shared (|dt0| < 0.5 d) with other candidates in the same
      ~7 deg sky cell much more often than chance (Poisson p < 1e-3): a bad scan/calibration.
 4. Known events: Gaia DR4 microlensing catalogue (Wyrzykowski et al. 2026, arXiv:2612.04044; by source_id),
    OGLE-IV EWS 2014-2019 (2 arcsec), VSX (3 arcsec; known variable).
 5. Colour test for the remaining candidates: fetch BP/RP epoch photometry, fit the G-band magnification
    curve with free source/blend flux per band; lensing should fit both bands.
 6. Ranked list data/search/triage/review.csv and plots data/search/triage/plots/<rank>_<source_id>.png.

Usage: python src/triage.py            once
       python src/triage.py --watch    rerun whenever >= 300 more search files are done (checks every 15 min)
"""
from __future__ import annotations

import argparse
import sys
import time
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import poisson

sys.path.insert(0, str(Path(__file__).parent))
from status import Job, log  # noqa: E402

ROOT = Path(__file__).parent.parent
SRCH = ROOT / "data" / "search"
TRI = SRCH / "triage"
(TRI / "plots").mkdir(parents=True, exist_ok=True)
EXT = ROOT / "data" / "ext"
OFFSET = 2455197.5
ZONES = None


def load_candidates() -> pd.DataFrame:
    parts = []
    for f in sorted((SRCH / "fits").glob("*.parquet")):
        d = pd.read_parquet(f)
        if "candidate" in d and d.candidate.any():
            parts.append(d[d.candidate])
    c = pd.concat(parts, ignore_index=True).drop_duplicates("source_id")
    c["T0"] = c.t0 + OFFSET
    c["hp3"] = (c.source_id.values >> 35) >> 18  # HEALPix level-3 cell (~7 deg)
    return c


def gaia_info(sids) -> pd.DataFrame:
    cache = TRI / "gaia_info.parquet"
    cols = ["source_id", "in_dr3", "dr3_has_phot", "nb_dmag", "nb_sep", "cone_gmin"]
    old = pd.read_parquet(cache) if cache.exists() else pd.DataFrame({k: pd.Series(dtype="float64") for k in cols})
    old["source_id"] = old["source_id"].astype("int64")
    new = [int(s) for s in sids if s not in set(old.source_id)]
    down = TRI / "tap_down.txt"  # after a failure, skip the archive for 20 min (e.g. maintenance)
    if down.exists() and time.time() - down.stat().st_mtime < 1200:
        new = []
    if new:
        import gaia_tap
        rows = []
        for i in range(0, len(new), 400):
            ids = ",".join(map(str, new[i:i + 400]))
            try:
                t = gaia_tap.query("SELECT source_id, ra, dec, l, b, phot_g_mean_mag, bp_rp, ruwe, parallax, "
                                   f"parallax_error FROM gaiadr4.gaia_source WHERE source_id IN ({ids})", retries=1)
                rows.append(t.to_pandas())
            except Exception as ex:  # noqa: BLE001
                log("triage", f"gaia_source query failed ({type(ex).__name__}); HEALPix positions used for {len(new[i:i + 400])}")
                down.write_text(f"{type(ex).__name__}: {ex}")
                break
        if rows:
            got = pd.concat(rows, ignore_index=True)
            got.columns = [c.lower() for c in got.columns]
            old = pd.concat([old, got], ignore_index=True).drop_duplicates("source_id")
            old.to_parquet(cache)
    info = pd.DataFrame({"source_id": list(sids)}).merge(old, on="source_id", how="left")
    miss = info.ra.isna()
    if miss.any():  # fallback: centre of the HEALPix level-12 pixel (~0.86 arcmin)
        from astropy_healpix import HEALPix
        from astropy.coordinates import SkyCoord
        import astropy.units as u
        hp = HEALPix(nside=2**12, order="nested")
        lon, lat = hp.healpix_to_lonlat(info.source_id[miss].values >> 35)
        g = SkyCoord(lon, lat).galactic
        info.loc[miss, "ra"], info.loc[miss, "dec"] = lon.deg, lat.deg
        info.loc[miss, "l"], info.loc[miss, "b"] = g.l.deg, g.b.deg
        info["pos_approx"] = miss
    else:
        info["pos_approx"] = False
    return info


def known_catalogues():
    from astropy.coordinates import SkyCoord
    import astropy.units as u
    dr4 = pd.read_csv(EXT / "dr4ml" / "GaiaDR4_microlensing_events.csv", dtype={"source_id": "int64"})
    og = []
    for f in sorted((EXT / "ogle").glob("lenses_*.par")):
        d = pd.read_csv(f, sep=r"\s+", comment=None, skiprows=1, header=None, usecols=[0, 3, 4, 5],
                        names=["name", "ra", "dec", "tmax"])
        og.append(d)
    # KMTNet event lists 2016-2025 (listpage.dat from kmtnet.kasi.re.kr/~ulens/event/<year>/), same role as OGLE EWS
    import re as _re
    for f in sorted((EXT / "kmt").glob("kmt_*.dat")):
        rows = _re.findall(r"^(KMT-\d{4}-BLG-\d+)\s+\S+\s+\S+\s+\S+\s+(\d\d:\d\d:\d\d\.\d+)\s+([+-]\d\d:\d\d:\d\d\.\d+)\s+(\S+)",
                           f.read_text(errors="ignore"), flags=_re.M)
        og.append(pd.DataFrame(rows, columns=["name", "ra", "dec", "tmax"]))
    # OGLE-IV Galactic plane (GVS) events, Mroz et al. 2020 (VizieR J/ApJS/249/16/tableb1): not in the EWS lists
    gvs = EXT / "ogle" / "gvs_mroz2020.tsv"
    if gvs.exists():
        g = pd.read_csv(gvs, sep="\t", skiprows=[1, 2])
        og.append(pd.DataFrame({"name": "GVS-" + g.OGLE.str.strip(), "ra": g.RAJ2000.str.strip(),
                                "dec": g.DEJ2000.str.strip(), "tmax": g.t0}))
    og = pd.concat(og, ignore_index=True)
    ogc = SkyCoord(og.ra.values, og.dec.values, unit=(u.hourangle, u.deg))
    return dr4, og, ogc


def zone_of(l, b):
    ab = np.abs(b)
    return np.select([((l < 20) | (l > 340)) & (ab < 10), ab < 10, ab < 30], ["bulge", "plane", "mid"], "high")


def lc_flags(c: pd.DataFrame) -> pd.DataFrame:
    """Per-candidate checks on the saved G light curve:
    n_vis       distinct Gaia visits (gap > 4 d) containing epochs > 3 sigma above baseline
    out_frac    fraction of baseline epochs (model A < 1.02) deviating by > 4 sigma (outlier-prone star)
    partial     peak time outside the observed time range (only rise or only fall seen)
    ev_chi2nu   chi2/n of the search's PSPL fit over the magnified epochs (A > 1.05), with a 0.5%
                flux floor: smooth lensing curves fit well, flickering outbursts (Be stars) do not"""
    rows = []
    for f in sorted((SRCH / "lc").glob("*.parquet")):
        lc = pd.read_parquet(f)
        for sid, g in lc[lc.source_id.isin(c.source_id)].groupby("source_id"):
            r = c.loc[c.source_id == sid].iloc[0]
            t, fl, e = g.t.values, g.f.values, g.e.values
            med = np.median(fl)
            s_exc2 = max((1.4826 * np.median(np.abs(fl - med))) ** 2 - np.median(e**2), 0)
            z = (fl - med) / np.sqrt(e**2 + s_exc2)
            u = np.hypot((t - r.t0) / r.tE, r.u0)
            A = (u**2 + 2) / (u * np.sqrt(u**2 + 4))
            tb = np.sort(t[(z > 3) & (A > 1.02)])
            n_vis = 0 if len(tb) == 0 else 1 + int(np.sum(np.diff(tb) > 4))
            base = A < 1.02
            ev = A > 1.05
            rr = (fl - (r.Fs * A + r.Fb)) / np.hypot(e, 0.005 * fl)
            ev_chi2nu = float(np.mean(rr[ev] ** 2)) if ev.sum() >= 3 else np.nan
            rows.append(dict(source_id=sid, n_vis=n_vis, ev_chi2nu=ev_chi2nu,
                             out_frac=float(np.mean(np.abs(z[base]) > 4)) if base.any() else np.nan,
                             partial=bool(r.t0 < t.min() or r.t0 > t.max())))
    return pd.DataFrame(rows)


def epoch_cluster(c: pd.DataFrame) -> pd.Series:
    span = 2000.0
    flag = pd.Series(False, index=c.index)
    for _, g in c.groupby("hp3"):
        if len(g) < 3:
            continue
        t = g.T0.values
        k = (np.abs(t[:, None] - t[None, :]) < 0.5).sum(1) - 1
        lam = (len(g) - 1) * 1.0 / span
        flag.loc[g.index] = poisson.sf(k - 1, lam) < 1e-3
    return flag


def g_only(c: pd.DataFrame) -> pd.DataFrame:
    """G-only brightenings: in transits where G is > 0.3 mag above its median and BP/RP were measured
    in the same transit, a real (achromatic) brightening must also show in BP or RP. Flag when the
    median BP/RP brightening there is < 25% of the G brightening (G-window contamination artefacts)."""
    rows = []
    for sid in c.source_id:
        f = ROOT / "data" / "lc" / f"{sid}.parquet"
        if not f.exists():
            continue
        g = pd.read_parquet(f, columns=["g_mag", "bp_mag", "rp_mag"])
        dg = np.nanmedian(g.g_mag) - g.g_mag
        db = np.nanmedian(g.bp_mag) - g.bp_mag
        dr = np.nanmedian(g.rp_mag) - g.rp_mag
        m = (dg > 0.3) & (np.isfinite(db) | np.isfinite(dr))
        if m.sum() == 0:
            continue
        ratio = float(np.median(np.fmax(db[m].fillna(-9), dr[m].fillna(-9)) / dg[m]))
        rows.append(dict(source_id=sid, gonly_n=int(m.sum()), gonly_ratio=ratio, g_only=ratio < 0.25))
    return pd.DataFrame(rows, columns=["source_id", "gonly_n", "gonly_ratio", "g_only"])


def bright_neighbour(c: pd.DataFrame, max_new: int = 40) -> pd.DataFrame:
    """Spurious/contaminated sources next to bright stars: Gaia DR3 cone (5") via the CfA VizieR
    mirror. Flags a neighbour >= 2 mag brighter than the candidate within 4" (its light enters
    the candidate's window at some scan angles and fakes brightenings). Cached per source."""
    import io
    import requests
    cache = TRI / "neighbours.parquet"
    cols = ["source_id", "in_dr3", "dr3_has_phot", "nb_dmag", "nb_sep", "cone_gmin"]
    old = pd.read_parquet(cache) if cache.exists() else pd.DataFrame({k: pd.Series(dtype="float64") for k in cols})
    old["source_id"] = old["source_id"].astype("int64")
    todo = [r for r in c.itertuples(index=False) if r.source_id not in set(old.source_id)][:max_new]
    rows = []
    for r in todo:
        url = ("https://vizier.cfa.harvard.edu/viz-bin/asu-tsv?-source=I/355/gaiadr3"
               f"&-c={r.ra}+{r.dec:+}&-c.rs={60 if r.pos_approx else 5}&-out=Source,Gmag,_r,RA_ICRS,DE_ICRS&-sort=_r")
        txt = None
        for host in ("vizier.cfa.harvard.edu", "vizier.cds.unistra.fr"):
            try:
                tx = requests.get(url.replace("vizier.cfa.harvard.edu", host), timeout=60).text
            except requests.RequestException:
                continue
            # a failed query (database down, HTML error page) must not be cached as "no neighbour"
            if "QUERY_STATUS=ERROR" in tx or "<html" in tx[:500].lower() or "\nSource\t" not in tx:
                continue
            txt = tx
            break
        if txt is None:
            log("triage", "bright-neighbour: VizieR unavailable (CfA and CDS), will retry next pass")
            break
        lines = [ln.strip() for ln in txt.splitlines() if ln.strip() and not ln.startswith("#") and ln.strip()[0].isdigit()]
        t = pd.read_csv(io.StringIO("\n".join(lines)), sep="\t", names=["src", "gmag", "r", "ra", "de"])
        for k in ("gmag", "r", "ra", "de"):
            t[k] = pd.to_numeric(t[k], errors="coerce")
        me = t[t.src == r.source_id]
        t = t[t.src != r.source_id]
        if len(me):  # true separations from the candidate's exact DR3 position
            ra0, de0 = float(me.ra.iloc[0]), float(me.de.iloc[0])
            sep = 3600 * np.hypot((t.ra - ra0) * np.cos(np.radians(de0)), t.de - de0)
        else:
            sep = t.r
        # >= 2 mag brighter within 4", or a comparable star (up to 0.5 mag fainter) within 2" (close pair:
        # scan-dependent merging adds up to ~0.75 mag)
        nb = t[((sep < 4) & (t.gmag < r.g_med - 2)) | ((sep < 2) & (t.gmag < r.g_med + 0.5))]
        if r.pos_approx and not len(me):  # cannot locate the candidate: do not guess
            nb = t.iloc[:0]
        rows.append(dict(source_id=r.source_id, in_dr3=bool(len(me)),
                         dr3_has_phot=bool(len(me) and np.isfinite(me.gmag.iloc[0])),
                         nb_dmag=float(r.g_med - nb.gmag.min()) if len(nb) else np.nan,
                         nb_sep=float(sep[nb.index].min()) if len(nb) else np.nan,
                         cone_gmin=float(t.gmag.min()) if len(t) and t.gmag.notna().any() else np.nan))
    new = pd.DataFrame(rows)
    allc = pd.concat([old, new], ignore_index=True).drop_duplicates("source_id", keep="last") if len(new) else old
    if len(allc):
        allc.to_parquet(cache)
    return allc


def colour_test(c: pd.DataFrame, max_new: int = 15) -> pd.DataFrame:
    """Fit BP and RP with the G-band magnification curve (free Fs, Fb per band)."""
    cache = TRI / "colour.parquet"
    cols = ["source_id", "in_dr3", "dr3_has_phot", "nb_dmag", "nb_sep", "cone_gmin"]
    old = pd.read_parquet(cache) if cache.exists() else pd.DataFrame({k: pd.Series(dtype="float64") for k in cols})
    old["source_id"] = old["source_id"].astype("int64")
    todo = [s for s in c.source_id if s not in set(old.source_id)][:max_new]
    rows = []
    if todo:
        import lightcurves
        lcs = lightcurves.fetch(todo, out_dir=ROOT / "data" / "lc", workers=8)
        for sid in todo:
            r = c.loc[c.source_id == sid].iloc[0]
            row = {"source_id": sid}
            g = lcs.get(sid)
            for band in ("bp", "rp"):
                if g is None:
                    break
                t, f, e = (g[f"{band}_obs_time"].values, g[f"{band}_flux"].values, g[f"{band}_flux_error"].values)
                ok = np.isfinite(t) & np.isfinite(f) & np.isfinite(e) & (e > 0)
                t, f, e = t[ok], f[ok], e[ok]
                if len(t) < 10:
                    continue
                med = np.median(f)
                s_exc2 = max((1.4826 * np.median(np.abs(f - med))) ** 2 - np.median(e**2), 0)
                w = 1 / (e**2 + s_exc2)
                u = np.hypot((t - r.t0) / r.tE, r.u0)
                A = (u**2 + 2) / (u * np.sqrt(u**2 + 4))
                X = np.vstack([np.ones_like(A), A]).T
                beta = np.linalg.lstsq(X * np.sqrt(w)[:, None], f * np.sqrt(w), rcond=None)[0]
                chi2 = np.sum(w * (f - X @ beta) ** 2)
                chi2_flat = np.sum(w * (f - np.sum(w * f) / w.sum()) ** 2)
                nev = int(((A > 1.1)).sum())
                row.update({f"{band}_n": len(t), f"{band}_nev": nev, f"{band}_dchi2": chi2_flat - chi2,
                            f"{band}_chi2nu": chi2 / max(len(t) - 2, 1),
                            f"{band}_fs": beta[1] / (beta[0] + beta[1]) if beta.sum() else np.nan})
            rows.append(row)
    new = pd.DataFrame(rows)
    allc = pd.concat([old, new], ignore_index=True).drop_duplicates("source_id", keep="last") if len(new) else old
    if len(allc):
        allc.to_parquet(cache)
    return allc


def plot(r, path):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    lcp = ROOT / "data" / "lc" / f"{r.source_id}.parquet"
    fig, ax = plt.subplots(2, 1, figsize=(11, 6.5))
    tm = np.linspace(r.t0 - 6 * r.tE, r.t0 + 6 * r.tE, 800)
    if lcp.exists():
        g = pd.read_parquet(lcp)
        for k, (band, col) in enumerate([("g", "k"), ("bp", "C0"), ("rp", "C3")]):
            t, f = g[f"{band}_obs_time"].values, g[f"{band}_flux"].values
            ok = np.isfinite(t) & np.isfinite(f) & (f > 0)
            m = -2.5 * np.log10(f[ok])
            m = m - np.median(m) + k * 0.0
            for a in ax:
                a.plot(t[ok] + OFFSET - 2450000, m - (0.6 * k if a is ax[0] else 0.6 * k), ".", c=col, ms=4,
                       label=band.upper() if a is ax[0] else None)
    u = np.hypot((tm - r.t0) / r.tE, r.u0)
    A = (u**2 + 2) / (u * np.sqrt(u**2 + 4))
    mod = -2.5 * np.log10(r.fs * A + 1 - r.fs)
    ax[1].plot(tm + OFFSET - 2450000, mod, "k-", lw=1)
    ax[1].set_xlim((tm[0] + OFFSET - 2450000), (tm[-1] + OFFSET - 2450000))
    for a in ax:
        a.invert_yaxis(); a.set_ylabel("mag - median (BP, RP offset)")
    ax[0].legend(); ax[1].set_xlabel("BJD - 2450000")
    ax[0].set_title(f"#{r['rank']} Gaia DR4 {r.source_id}  G={r.g_med:.2f}  l={r.l:.1f} b={r.b:.1f} ({r.zone})  "
                    f"tE={r.tE:.0f} d u0={r.u0:.3f} fs={r.fs:.2f}  dchi2={r.dchi2:.0f}", fontsize=9)
    fig.tight_layout(); fig.savefig(path, dpi=80); plt.close(fig)


_T0 = [0.0]


def _lap(stage):
    now = time.time()
    if _T0[0]:
        log("triage", f"  {stage}: {now - _T0[0]:.0f} s")
    _T0[0] = now


def run_once():
    _T0[0] = time.time()
    job = Job("triage", None, "candidate triage")
    c = load_candidates()
    log("triage", f"{len(c)} candidates from {len(list((SRCH / 'fits').glob('*.parquet')))} processed files")
    c = c.merge(gaia_info(c.source_id), on="source_id", how="left")
    _lap("load+gaia_info")
    c["zone"] = zone_of(c.l.values, c.b.values)
    c = c.merge(lc_flags(c), on="source_id", how="left")
    _lap("lc_flags")
    c["single_visit"] = c.n_vis.fillna(0) < 2
    c["outlier_prone"] = c.out_frac.fillna(0) > 0.05
    c["high_ruwe"] = c.ruwe.fillna(1) > 1.4
    c["epoch_cluster"] = epoch_cluster(c)
    _lap("epoch_cluster")
    dr4, og, ogc = known_catalogues()
    from astropy.coordinates import SkyCoord
    import astropy.units as u
    c["known_gaia_dr4"] = c.source_id.isin(dr4.source_id)
    cc = SkyCoord(c.ra.values * u.deg, c.dec.values * u.deg)
    idx, sep, _ = cc.match_to_catalog_sky(ogc)
    rad = np.where(c.pos_approx, 60.0, 2.0)
    c["known_ogle"] = np.where(sep.arcsec < rad, og.name.values[idx], "")
    try:
        import xmatch_known
        v = xmatch_known.load_vsx()
        vc = SkyCoord(v.RAJ2000.values * u.deg, v.DEJ2000.values * u.deg)
        i2, s2, _ = cc.match_to_catalog_sky(vc)
        c["vsx"] = np.where(s2.arcsec < 3, v.Name.astype(str).values[i2] + " " + v.Type.astype(str).values[i2], "")
    except Exception as ex:  # noqa: BLE001
        log("triage", f"VSX match skipped: {ex}")
        c["vsx"] = ""
    c["artefact"] = c.single_visit | c.epoch_cluster | c.outlier_prone | c.high_ruwe
    import xmatch_known as xk
    vt = c.vsx.astype(str).str.split(" ").str[-1]
    c["known_variable"] = (c.vsx != "") & ~vt.isin(xk.GENERIC) & ~vt.str.contains("ML|EP|ULENS", na=False)
    c["known"] = c.known_gaia_dr4 | (c.known_ogle != "")
    _lap("catalogues+VSX")
    fresh = c[~c.artefact & ~c.known]
    col = colour_test(fresh.sort_values("dchi2", ascending=False))
    c = c.merge(col, on="source_id", how="left")
    c = c.merge(g_only(c), on="source_id", how="left")
    _lap("colour+g_only")
    c["g_only"] = c.g_only.astype("boolean").fillna(False).astype(bool)
    c["artefact"] = c.artefact | c.g_only
    fresh_nb = c[~c.artefact & ~c.known].sort_values("dchi2", ascending=False)
    c = c.merge(bright_neighbour(fresh_nb), on="source_id", how="left")
    c["bright_nb"] = c.nb_dmag.notna()
    c["artefact"] = c.artefact | c.bright_nb
    both = c.bp_dchi2.notna() & c.rp_dchi2.notna()
    # relative criteria (absolute chi2 fails for bright stars with tiny errors, as for G in the search):
    # the G-band lensing shape must explain >= 80% of the variance in BP and in RP, and the source
    # fraction must agree between the bands (lensing is achromatic; Be/YSO outbursts redden)
    for band in ("bp", "rp"):
        chi2 = c[f"{band}_chi2nu"] * (c[f"{band}_n"] - 2)
        c[f"{band}_frac_unexpl"] = chi2 / (chi2 + c[f"{band}_dchi2"])
    fs_bp, fs_rp = c.bp_fs.clip(0, 2), c.rp_fs.clip(0, 2)
    c["fs_ratio"] = np.minimum(fs_bp, fs_rp) / np.maximum(fs_bp, fs_rp)
    c["colour_ok"] = np.where(both, (c.bp_dchi2 > 25) & (c.rp_dchi2 > 25) & (c.bp_frac_unexpl < 0.2)
                              & (c.rp_frac_unexpl < 0.2) & (c.fs_ratio > 0.7), np.nan)
    # ASAS-SN 2012-2026 long-baseline check (bright candidates): repeats / irregular variability
    try:
        import asassn_check
        fresh2 = c[~c.artefact & ~c.known & ~c.known_variable]
        asn = asassn_check.check(fresh2.sort_values("dchi2", ascending=False))
        c = c.merge(asn, on="source_id", how="left") if len(asn) else c.assign(asassn_repeat=False, asassn_variable=False)
    except Exception as ex:  # noqa: BLE001
        log("triage", f"ASAS-SN check skipped: {ex}")
        c = c.assign(asassn_repeat=False, asassn_variable=False)
    _lap("asassn")
    # manual follow-up verdicts (docs/followup/verdicts.csv): rejected candidates drop out of the list
    vf = ROOT / "docs" / "followup" / "verdicts.csv"
    v = pd.read_csv(vf) if vf.exists() else pd.DataFrame(columns=["source_id", "verdict", "reason"])
    c = c.merge(v, on="source_id", how="left")
    c["impostor"] = (c.verdict == "rejected") | (c.asassn_repeat.astype("boolean").fillna(False) | c.asassn_variable.astype("boolean").fillna(False)).astype(bool)
    # ranking: new, non-artefact, colour-consistent first; non-bulge preferred; then brighter, then dchi2
    zone_rank = c.zone.map({"high": 0, "mid": 0, "plane": 1, "bulge": 2}).fillna(1)
    c["score"] = (c.artefact * 100 + c.known * 50 + c.known_variable * 40 + c.impostor * 40 + c.partial.fillna(False) * 8
                  + (c.colour_ok == 0) * 30 + c.colour_ok.isna() * 10
                  + zone_rank * 5 + c.g_med.clip(10, 20) - np.log10(c.dchi2.clip(1)))
    c = c.sort_values("score").reset_index(drop=True)
    c["rank"] = np.arange(1, len(c) + 1)
    c.to_csv(TRI / "review.csv", index=False)
    top = c[~c.artefact & ~c.known & ~c.known_variable & ~c.impostor].head(40)
    for p in (TRI / "plots").glob("*.png"):
        p.unlink()
    for _, r in top.iterrows():
        plot(r, TRI / "plots" / f"{r['rank']:03d}_{r.source_id}.png")
    _lap("rank+plots")
    n_new = int((~c.artefact & ~c.known & ~c.known_variable & ~c.impostor).sum())
    summary = (f"{len(c)} candidates: artefacts {int(c.artefact.sum())} (single-visit {int(c.single_visit.sum())}, G-only {int(c.g_only.sum())}, bright neighbour {int(c.bright_nb.sum())}, "
               f"epoch clusters {int(c.epoch_cluster.sum())}); known {int(c.known.sum())} "
               f"(Gaia DR4 cat. {int(c.known_gaia_dr4.sum())}, OGLE {int((c.known_ogle != '').sum())}); "
               f"in VSX {int((c.vsx != '').sum())}; ASAS-SN repeat/variable {int(c.impostor.sum())}; remaining {n_new} "
               f"(by zone: {c[~c.artefact & ~c.known & ~c.known_variable & ~c.impostor].zone.value_counts().to_dict()}); "
               f"colour-consistent {int((c.colour_ok == 1).sum())}, colour-inconsistent {int((c.colour_ok == 0).sum())}")
    job.update(len(c), remaining=n_new)
    job.finish(summary + " -> data/search/triage/review.csv, plots in data/search/triage/plots/")
    return c


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--watch", action="store_true")
    ap.add_argument("--step", type=int, default=20)
    a = ap.parse_args()
    if not a.watch:
        run_once()
        return
    last = -1
    while True:
        done_f = SRCH / "done.txt"
        n = len(done_f.read_text().split()) if done_f.exists() else 0
        if last < 0 or n - last >= a.step:
            try:
                run_once()
            except Exception as ex:  # noqa: BLE001
                log("triage", f"FAILED {type(ex).__name__}: {ex}")
            try:
                import nonlens
                nonlens.run()
                nonlens.run_dimming()
            except Exception as ex:  # noqa: BLE001
                log("nonlens", f"FAILED {type(ex).__name__}: {ex}")
            last = n
        time.sleep(60)


if __name__ == "__main__":
    main()
