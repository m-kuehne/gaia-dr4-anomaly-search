"""Step 3: flag sources already known as variables, using a local copy of the
AAVSO International Variable Star Index (VSX, VizieR B/vsx).

The CDS XMatch service was unreachable on 2026-12-13, so VSX is downloaded once
from the Harvard VizieR mirror and matched locally:

    curl --compressed -o data/ext/vsx_bright.tsv "https://vizier.cfa.harvard.edu/viz-bin/asu-tsv?-source=B/vsx/vsx&-out=OID,Name,RAJ2000,DEJ2000,Type,Period,max,min&max=%3C17&-out.max=unlimited"

Adds columns to data/ranked.csv -> data/ranked_xm.csv.
"""
from __future__ import annotations

from pathlib import Path

import astropy.units as u
import numpy as np
import pandas as pd
from astropy.coordinates import SkyCoord

DATA = Path(__file__).parent.parent / "data"
EXT = Path(__file__).parent.parent / "data" / "ext"
RADIUS = 3 * u.arcsec  # bright stars; DR4 epoch vs. heterogeneous VSX epochs
GENERIC = {"VAR", "MISC", "VAR:", "MISC:", "L", "L:"}  # VSX types that mean "variable, not understood"


def load_vsx() -> pd.DataFrame:
    pq = EXT / "vsx_bright.parquet"
    if pq.exists():
        return pd.read_parquet(pq)
    rows = []
    with open(EXT / "vsx_bright.tsv", encoding="utf-8", errors="replace") as fh:
        header = None
        for line in fh:
            if line.startswith("#") or not line.strip():
                continue
            parts = [p.strip() for p in line.rstrip("\n").split("\t")]
            if header is None:
                header = parts
                continue
            if parts[0] in ("", "--------") or parts[0].startswith("-"):
                continue  # units / separator lines
            rows.append(parts)
    v = pd.DataFrame(rows, columns=header)
    for c in ["RAJ2000", "DEJ2000", "Period", "max", "min"]:
        v[c] = pd.to_numeric(v[c], errors="coerce")
    v = v.dropna(subset=["RAJ2000", "DEJ2000"])
    v.to_parquet(pq)
    return v


def main() -> None:
    df = pd.read_csv(DATA / "ranked.csv")
    vsx = load_vsx()
    c1 = SkyCoord(df.ra.values * u.deg, df.dec.values * u.deg)
    c2 = SkyCoord(vsx.RAJ2000.values * u.deg, vsx.DEJ2000.values * u.deg)
    idx, sep, _ = c1.match_to_catalog_sky(c2)
    ok = sep < RADIUS
    m = vsx.iloc[idx].reset_index(drop=True)
    for c in ["Name", "Type", "Period", "max", "min"]:
        df[f"vsx_{c}"] = np.where(ok, m[c].values, None)
    df["vsx_sep_arcsec"] = np.where(ok, sep.arcsec, np.nan)
    df["known_vsx"] = ok
    t = df["vsx_Type"].fillna("").astype(str).str.strip()
    df["known_classified"] = ok & ~t.isin(GENERIC) & (t != "")
    df.to_csv(DATA / "ranked_xm.csv", index=False)

    n = len(df)
    print(f"VSX rows loaded: {len(vsx)}")
    print(f"{ok.sum()} / {n} ({ok.mean():.1%}) in VSX; {df.known_classified.sum()} with a specific type")
    top = df.head(1000)
    print(f"top 1000 anomalies: {top.known_vsx.sum()} in VSX, {top.known_classified.sum()} with specific type")
    print("VSX types among matches (top 20):")
    print(t[ok].value_counts().head(20).to_string())


if __name__ == "__main__":
    main()
