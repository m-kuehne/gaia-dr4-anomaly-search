"""Stage A vetting of heavy dark-companion candidates (docs/bh_search_plan.md).

Input: data/search/bh/dark_companions.parquet (src/dark_companions.py), the DR4 GaiaSource rows
(shortlist_src.parquet) and DR4 ApXp astrophysical parameters (shortlist_ap.parquet) of the shortlist.

Luminous-companion test
  An unseen companion of mass >= m2_lo (16% lower bound) cannot be a normal main-sequence star if
  even the faintest way of packing that mass into stars -- an inner binary of two equal stars of
  m2_lo/2 each -- would be at least 2x brighter in G than the whole system, after removing the
  largest plausible extinction (ag_gspphot_upper; A_G = 0 is never assumed when it is unknown:
  then the test is "unknown").  This is the same argument DPAC uses for Gaia BH1-3.
  Main-sequence M_G(mass) from a Pecaut & Mamajek-type table (solar metallicity, zero-age to mid-MS).

Quality cuts reported as columns (not applied): parallax S/N, a0 S/N, period within the
DR4 baseline (~2000 d), solution type, RUWE.
"""
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
BH = ROOT / "data" / "search" / "bh"

MS_MASS = np.array([0.1, 0.2, 0.3, 0.4, 0.5, 0.6, 0.7, 0.8, 0.9, 1.0, 1.1, 1.2, 1.4, 1.6, 1.8, 2.0,
                    2.5, 3.0, 4.0, 5.0, 7.0, 10.0, 15.0, 20.0, 40.0])
MS_MG = np.array([13.5, 11.6, 10.4, 9.3, 8.4, 7.6, 6.8, 6.0, 5.3, 4.6, 4.1, 3.6, 2.9, 2.3, 1.8, 1.4,
                  0.7, 0.1, -0.6, -1.1, -1.9, -2.7, -3.5, -4.0, -5.0])


def ms_mg(mass):
    return np.interp(np.log10(np.clip(mass, 0.1, 40)), np.log10(MS_MASS), MS_MG)


def run(lo_col="m2_dark_lo", margin=0.75):
    o = pd.read_parquet(BH / "dark_companions.parquet")
    s = pd.read_parquet(BH / "shortlist_src.parquet")
    ap = pd.read_parquet(BH / "shortlist_ap.parquet") if (BH / "shortlist_ap.parquet").exists() else pd.DataFrame(columns=["source_id"])
    c = o[o.source_id.isin(s.source_id)].merge(s, on="source_id", how="left", suffixes=("", "_src"))
    c = c.merge(ap, on="source_id", how="left")
    c["G"] = c.phot_g_mean_mag
    c["ag_max"] = c.ag_gspphot_upper
    c["MG_obs"] = c.G + 5 * np.log10(c.parallax / 100)            # parallax already zero-point corrected
    c["MG0_bright"] = c.MG_obs - c.ag_max                          # brightest the system can intrinsically be
    c["MG_comp_pair"] = ms_mg(c[lo_col] / 2) - 2.5 * np.log10(2)   # two equal MS stars of m2_lo/2
    c["MG_comp_single"] = ms_mg(c[lo_col])
    c["dark_margin"] = c.MG0_bright - c.MG_comp_pair               # > 0.75: companion pair alone >= 2x the system
    c["lum_test"] = np.select([c.ag_max.isna(), c.dark_margin > margin], ["unknown", "dark"], "could_be_stars")
    c["period_ok"] = c.period < 2000
    c["good"] = (c.plx_snr > 5) & (c.a0_snr > 5) & c.period_ok & (c.solution_type != "OrbitalPoorlyConstrained")
    keep = ["source_id", "solution_type", "period", "eccentricity", "semi_major_axis", "parallax", "plx_snr", "a0_snr",
            "significance", "m1", "combination_method", "m2_dark", "m2_dark_lo", "m2_dark_hi", "m2_dark_lo3",
            "ra", "dec", "l", "b", "G", "bp_rp", "ruwe", "teff_gspphot", "logg_gspphot", "ag_gspphot", "ag_max",
            "evolstage_flame", "spectraltype_espels", "MG_obs", "MG0_bright", "MG_comp_pair", "dark_margin",
            "lum_test", "period_ok", "good", "radial_velocity", "phot_variable_flag"]
    c = c[[k for k in keep if k in c]].sort_values("m2_dark_lo", ascending=False)
    c.to_csv(BH / "vetted.csv", index=False)
    return c


if __name__ == "__main__":
    c = run()
    print(len(c), "shortlist;", c.lum_test.value_counts().to_dict())
    d = c[(c.lum_test == "dark") & c.good]
    print(len(d), "dark and good quality;", (d.m2_dark_lo > 5).sum(), "with m2_lo > 5")
