"""Fetch DR4 GaiaSource + ApXp rows for dark-companion candidates (ids in a CSV), appending to
data/search/bh/shortlist_src.parquet and shortlist_ap.parquet (ids already present are skipped)."""
import sys
from pathlib import Path

import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
from bulk import BulkProduct  # noqa: E402

BH = Path(__file__).resolve().parents[1] / "data" / "search" / "bh"
SRC_COLS = ["source_id", "ra", "dec", "l", "b", "phot_g_mean_mag", "bp_rp", "ruwe", "radial_velocity", "phot_variable_flag"]
AP_COLS = ["source_id", "teff_gspphot", "logg_gspphot", "ag_gspphot", "ag_gspphot_lower", "ag_gspphot_upper",
           "ebpminrp_gspphot", "absmag_g_gspphot", "mass_flame", "lum_flame", "evolstage_flame", "spectraltype_espels"]


def fetch(product, ids, cols, out):
    have = pd.read_parquet(out) if out.exists() else pd.DataFrame(columns=["source_id"])
    todo = sorted(set(ids) - set(have.source_id.astype("int64")))
    print(product, len(todo), "to fetch", flush=True)
    if not todo:
        return
    r = BulkProduct(product).fetch(todo, workers=8)
    new = pd.concat([d[[c for c in cols if c in d]] for d in r.values()], ignore_index=True)
    pd.concat([have, new], ignore_index=True).drop_duplicates("source_id").to_parquet(out)
    print(product, len(new), "fetched", flush=True)


if __name__ == "__main__":
    ids = pd.read_csv(sys.argv[1]).source_id.astype("int64").tolist()
    fetch("GaiaSource", ids, SRC_COLS, BH / "shortlist_src.parquet")
    fetch("Astrophysical_parameters/ApXp", ids, AP_COLS, BH / "shortlist_ap.parquet")
