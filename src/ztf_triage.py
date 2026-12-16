"""Triage of ZTF DR24 microlensing candidates from src/ztf_lens_search.py.

Steps:
  1. collect candidate rows from data/ztf/fits/*.parquet; dedupe sources seen in several
     fields/CCDs (same position within 2", keep the best dchi2)
  2. match the published ZTF events (Rodriguez+2022, Medford+2023, Zhai+2024; data/ext/ztfml)
  3. SIMBAD object type within 3" (CfA TAP): young stars, known variables, galaxies/AGN are
     the commonest impostors (the 100-file trial's only real brightening was a known YSO)
  4. Gaia DR3 counterpart (G, BP-RP, parallax, RUWE) and the Gaia DR4 classifier
     probabilities; flags whether the event falls inside Gaia DR4 (before 2020-01-20)

Output: data/ztf/triage.csv, sorted with the unexplained candidates first.
Usage: python src/ztf_triage.py
"""
from __future__ import annotations

import glob
import sys
import time
from pathlib import Path

import numpy as np
import pandas as pd
import requests

sys.path.insert(0, str(Path(__file__).parent))
import gaia_tap  # noqa: E402

ROOT = Path(__file__).parent.parent
OUT = ROOT / "data" / "ztf"
SIMBAD = "https://simbad.cfa.harvard.edu/simbad/sim-tap/sync"
GAIA_DR4_END_MJD = 58868.0  # end of the Gaia DR4 photometry (2020-01-20)
IMPOSTOR_TYPES = ("Y*O", "Y*?", "TT*", "TT?", "Ae*", "Ae?", "Or*", "FU*", "Em*", "Be*", "V*", "V*?", "Ir*",
                  "LP*", "Mi*", "RV*", "C*", "S*", "WR*", "CV*", "No*", "QSO", "AGN", "Sy1", "Sy2", "Bla", "BLL",
                  "G", "SN*", "EB*", "RS*", "BY*", "Ro*", "Pu*", "s*r", "s*y", "s*b", "HB*")


def collect() -> pd.DataFrame:
    rows = []
    for f in glob.glob(str(OUT / "fits" / "*.parquet")):
        d = pd.read_parquet(f)
        if "candidate" in d and d.candidate.any():
            # re-apply cuts added after a file was searched
            ok = d.candidate & (d.u0 < 1.0)
            if "n_base_pre" in d:
                ok &= (d.n_base_pre >= 20) & (d.n_base_post >= 20)
            rows.append(d[ok])
    if not rows:
        return pd.DataFrame()
    c = pd.concat(rows, ignore_index=True).sort_values("dchi2", ascending=False)
    allc = c.copy()
    # nights inside the event window, from the saved candidate light curves
    lcs = {}
    for f in glob.glob(str(OUT / "lc" / "*.parquet")):
        lcs[Path(f).stem] = pd.read_parquet(f)
    nn, npre, npost = [], [], []
    for r in c.itertuples():
        x = lcs.get(Path(r.file).stem)
        if x is None:
            nn.append(-1); npre.append(-1); npost.append(-1)
            continue
        y = x[x.objectid == r.objectid]
        tt, ff, ee = y.t.to_numpy(), y.f.to_numpy(), y.e.to_numpy()
        w = min(max(r.tE, 30.0), 400.0)
        out = np.abs(tt - r.t0) > w
        base = np.median(ff[out]) if out.any() else np.median(ff)
        sbase = 1.4826 * np.median(np.abs(ff - base))  # robust scatter (errors are underestimated)
        up = (np.abs(tt - r.t0) < max(r.tE, 1.0)) & (ff - base > np.maximum(3 * ee, 3 * sbase))  # clearly brightened epochs
        nn.append(len(np.unique(np.floor(tt[up]))))
        npre.append(int((tt < r.t0 - w).sum())); npost.append(int((tt > r.t0 + w).sum()))
    c["n_nights_event"], c["n_base_pre"], c["n_base_post"] = nn, npre, npost
    c = c[((c.n_nights_event >= 5) & (c.n_base_pre >= 20) & (c.n_base_post >= 20)) | (c.n_nights_event < 0)]
    # epoch clusters: >= 5 candidates peaking within 10 d of each other = bad night(s)
    c["field"] = c.file.str.extract(r"field(\d+)")[0].astype(int)
    # bad nights hit neighbouring fields too, so count over all candidates (from the full candidate list,
    # before the cuts above, since cluster members often fail them only partly)
    t0 = c.t0.to_numpy()
    t0_all = allc.t0.to_numpy()
    n = np.array([(np.abs(t0_all - x) < 10).sum() for x in t0])
    c["epoch_cluster"] = n >= 5
    c = c[~c.epoch_cluster]
    keep, grp = [], np.full(len(c), -1)
    ra, de = c.ra.to_numpy(), c.dec.to_numpy()
    for i in range(len(c)):
        if grp[i] >= 0:
            continue
        s = np.hypot((ra - ra[i]) * np.cos(np.radians(de[i])), de - de[i]) * 3600
        m = (s < 2) & (grp < 0)
        grp[m] = i
        keep.append(i)
    c["n_detections"] = pd.Series(grp).map(pd.Series(grp).value_counts()).to_numpy()
    return c.iloc[keep].reset_index(drop=True)


def known(c: pd.DataFrame) -> pd.Series:
    k = pd.read_csv(ROOT / "data" / "ext" / "ztfml" / "known_ztf_ml.csv")
    out = []
    for r in c.itertuples():
        s = np.hypot((k.ra - r.ra) * np.cos(np.radians(r.dec)), k.dec - r.dec) * 3600
        out.append(f"{k.src[s.idxmin()]}:{k.name[s.idxmin()]}" if s.min() < 3 else "")
    return pd.Series(out, index=c.index)


def simbad(ra: float, dec: float) -> tuple[str, str]:
    q = (f"SELECT TOP 3 main_id, otype, DISTANCE(POINT('ICRS',ra,dec),POINT('ICRS',{ra},{dec}))*3600 AS sep "
         f"FROM basic WHERE CONTAINS(POINT('ICRS',ra,dec),CIRCLE('ICRS',{ra},{dec},3/3600.))=1 ORDER BY sep")
    for k in range(3):
        try:
            r = requests.get(SIMBAD, params=dict(request="doQuery", lang="adql", format="csv", query=q), timeout=60)
            if r.status_code == 200:
                lines = [ln for ln in r.text.splitlines()[1:] if ln.strip()]
                if not lines:
                    return "", ""
                p = lines[0].split(",")
                return p[0].strip('"'), p[1].strip('"')
        except requests.RequestException:
            pass
        time.sleep(5 * (k + 1))
    return "?", "?"


def gaia(c: pd.DataFrame) -> pd.DataFrame:
    rows = []
    for r in c.itertuples():
        q = (f"SELECT TOP 1 source_id, phot_g_mean_mag, bp_rp, parallax, parallax_error, ruwe, "
             f"DISTANCE(POINT('ICRS',ra,dec),POINT('ICRS',{r.ra},{r.dec}))*3600 AS gsep FROM gaiadr3.gaia_source "
             f"WHERE 1=CONTAINS(POINT('ICRS',ra,dec),CIRCLE('ICRS',{r.ra},{r.dec},2/3600.)) ORDER BY phot_g_mean_mag")
        try:
            t = gaia_tap.query(q).to_pandas()
        except Exception:  # noqa: BLE001
            t = pd.DataFrame()
        rows.append(t.iloc[0].to_dict() if len(t) else {})
    g = pd.DataFrame(rows, index=c.index)
    if "source_id" in g and g.source_id.notna().any():
        ids = ",".join(str(int(x)) for x in g.source_id.dropna())
        try:
            v = gaia_tap.query(f"SELECT source_id, classifier_best_class_name AS dr4_class, prob_microlensing AS dr4_p_ml "
                               f"FROM gaiadr4.vari_classifier_result WHERE source_id IN ({ids})").to_pandas()
            g = g.merge(v, on="source_id", how="left").set_index(c.index)
        except Exception:  # noqa: BLE001
            pass
    return g


def main():
    c = collect()
    if c.empty:
        print("no candidates")
        return
    c["known"] = known(c)
    sb = [simbad(r.ra, r.dec) for r in c.itertuples()]
    c["simbad_id"], c["simbad_type"] = [s[0] for s in sb], [s[1] for s in sb]
    c = pd.concat([c, gaia(c)], axis=1)
    c["in_gaia_dr4"] = c.t0 - c.tE < GAIA_DR4_END_MJD
    c["impostor_type"] = c.simbad_type.isin(IMPOSTOR_TYPES)
    c["status"] = np.where(c.known != "", "known-event", np.where(c.impostor_type, "known-variable", "review"))
    c = c.sort_values(["status", "tE"], ascending=[False, False])
    c.to_csv(OUT / "triage.csv", index=False)
    print(c.status.value_counts().to_string())
    cols = ["objectid", "ra", "dec", "r_med", "t0", "tE", "u0", "fs", "dmag_peak", "dchi2", "n_detections", "known",
            "simbad_type", "phot_g_mean_mag", "parallax", "in_gaia_dr4", "status"]
    print(c[[x for x in cols if x in c]].round(3).to_string())


if __name__ == "__main__":
    main()
