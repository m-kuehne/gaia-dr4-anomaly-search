"""Stage A of the dormant black hole / neutron star search: dark-companion masses for all Gaia DR4
astrometric orbits (nss_two_body_orbit), using DPAC's primary masses (nss_masses).

For an astrometric orbit with photocentre semi-major axis a0 (mas), parallax plx (mas) and period P (d),
assuming the companion is dark (photocentre = primary):
    f = (a0/plx)^3 / P_yr^2 = M2^3 / (M1 + M2)^2      [M_sun]
which is solved for M2 given M1. Uncertainties by Monte Carlo over a0, plx, P, M1 (independent Gaussians;
the a0-plx correlation is ignored, so errors are approximate).

Output: data/search/bh/dark_companions.parquet (all orbital solutions with M2 estimates) and
data/search/bh/shortlist.csv (M2_dark 16th percentile > 1.2 M_sun, not among DPAC's 126 BH entries).
"""
from __future__ import annotations

import glob
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).parent.parent
NSS = ROOT / "data" / "ext" / "nss"
OUT = ROOT / "data" / "search" / "bh"
ZP = 25.6874
PLX_ZP = 0.058  # mas, added to DR4 parallaxes
ORB_TYPES = {"Orbital", "OrbitalPoorlyConstrained", "OrbitalAlternative", "OrbitalTargetedSearch",
             "OrbitalTargetedSearchValidated", "AstroSpectroSB1"}


def solve_m2(f, m1):
    """Solve M2^3 = f (M1 + M2)^2 for M2 > 0 (vectorised Newton iterations)."""
    m2 = np.maximum(np.cbrt(f * m1**2), 1e-3) + f  # start above the root
    for _ in range(60):
        g = m2**3 - f * (m1 + m2) ** 2
        dg = 3 * m2**2 - 2 * f * (m1 + m2)
        m2 = np.maximum(m2 - g / dg, 1e-4)
    return m2


def load(name, cols=None):
    fs = sorted(glob.glob(str(NSS / name / "*.parquet")))
    return pd.concat([pd.read_parquet(f, columns=cols) for f in fs], ignore_index=True)


def main(n_mc: int = 400, seed: int = 1):
    OUT.mkdir(parents=True, exist_ok=True)
    cols = ["solution_id", "source_id", "solution_type", "significance", "gof", "parallax", "parallax_error",
            "period", "period_error", "semi_major_axis", "semi_major_axis_error", "eccentricity",
            "inclination", "ref_flux_g", "astrometric_n_good_obs_al", "bootstrap_probability", "flags",
            "center_of_mass_velocity", "semi_amplitude_primary", "semi_amplitude_primary_error"]
    o = load("NssTwoBodyOrbit", cols)
    print("orbits", len(o), o.solution_type.value_counts().to_dict())
    # DR4 parallax zero point: DPAC's BH table applies a "tentative_parallax_bias" of -0.058 +- 0.005 mas
    # (median over its 126 entries); correct all parallaxes by it and add its spread in quadrature
    o["parallax_raw"] = o.parallax
    o["parallax"] = o.parallax + PLX_ZP
    o["parallax_error"] = np.hypot(o.parallax_error, 0.010)
    o = o[o.solution_type.isin(ORB_TYPES) & o.semi_major_axis.notna() & (o.parallax > 0)].copy()
    m = load("NssMasses", ["solution_id", "source_id", "m1", "m1_lower", "m1_upper", "m2", "m2_lower",
                           "m2_upper", "fluxratio", "combination_method", "m1_ref", "flag"])
    # nss_masses uses its own solution_id: match on source_id, preferring the orbital (astrometric) mass entry
    m["pref"] = m.combination_method.fillna("").str.contains("ORBITAL").astype(int)
    m = m.sort_values("pref", ascending=False).drop_duplicates("source_id").drop(columns=["solution_id", "pref"])
    o = o.merge(m, on="source_id", how="left")
    o["g"] = ZP - 2.5 * np.log10(o.ref_flux_g)
    # dark-companion mass: point estimate for all, Monte Carlo only where it could matter (m2 > 0.8)
    rng = np.random.default_rng(seed)
    o = o.reset_index(drop=True)
    m1all = o.m1.fillna(1.0).values
    m1eall = ((o.m1_upper - o.m1_lower) / 2).fillna(pd.Series(0.2 * m1all)).clip(lower=0.02).values
    f0 = (o.semi_major_axis / o.parallax) ** 3 / (o.period / 365.25) ** 2
    res = {k: np.full(len(o), np.nan) for k in ("m2_dark", "m2_dark_lo", "m2_dark_hi", "m2_dark_lo3")}
    res["m2_dark"] = solve_m2(f0.fillna(1e-6).values, m1all)
    idx = np.nonzero(res["m2_dark"] > 0.8)[0]
    print("Monte Carlo for", len(idx), "solutions", flush=True)
    for i0 in range(0, len(idx), 200_000):
        ii = idx[i0:i0 + 200_000]
        c = o.iloc[ii]
        n = len(c)
        m2s = np.empty((n_mc, n), np.float32)
        for k in range(n_mc):
            a0 = c.semi_major_axis.values + c.semi_major_axis_error.fillna(0).values * rng.standard_normal(n)
            plx = c.parallax.values + c.parallax_error.values * rng.standard_normal(n)
            per = c.period.values + c.period_error.fillna(0).values * rng.standard_normal(n)
            mm1 = np.maximum(m1all[ii] + m1eall[ii] * rng.standard_normal(n), 0.08)
            ok = (a0 > 0) & (plx > 0) & (per > 0)
            f = np.where(ok, (np.abs(a0) / np.abs(plx)) ** 3 / (np.abs(per) / 365.25) ** 2, 1e-6)
            m2s[k] = np.where(ok, solve_m2(f, mm1), np.nan)
        res["m2_dark"][ii] = np.nanmedian(m2s, 0)
        res["m2_dark_lo"][ii] = np.nanpercentile(m2s, 16, 0)
        res["m2_dark_hi"][ii] = np.nanpercentile(m2s, 84, 0)
        res["m2_dark_lo3"][ii] = np.nanpercentile(m2s, 0.15, 0)  # ~3 sigma lower bound
    for k, v in res.items():
        o[k] = v
    o["plx_snr"] = o.parallax / o.parallax_error
    o["a0_snr"] = o.semi_major_axis / o.semi_major_axis_error
    o["abs_g_noext"] = o.g + 5 * np.log10(o.parallax / 100)
    bh = pd.read_parquet(NSS / "BhTwoBodyOrbit" / "BhTwoBodyOrbit.parquet",
                         columns=["source_id", "gaia_black_hole_name", "confidence_level", "refute_reason", "m2"])
    o = o.merge(bh.rename(columns={"m2": "m2_dpac_bh"}), on="source_id", how="left")
    o.to_parquet(OUT / "dark_companions.parquet")
    sl = o[(o.m2_dark_lo > 1.2) & o.confidence_level.isna()].sort_values("m2_dark", ascending=False)
    sl.to_csv(OUT / "shortlist.csv", index=False)
    print(f"{len(o)} orbital solutions; shortlist (M2_dark 16% > 1.2 Msun, not in DPAC BH table): {len(sl)}")
    return o


if __name__ == "__main__":
    main()
