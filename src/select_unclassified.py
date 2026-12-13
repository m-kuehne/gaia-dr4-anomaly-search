"""Step 1: select bright, strongly variable DR4 sources that are in none of the
DPAC specialised variability tables, with their summary statistics, basic
astrometry/photometry and supervised-classifier output.

Output: data/unclassified_bright.parquet
"""
from __future__ import annotations

import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).parent))
from gaia_tap import query  # noqa: E402

SPECIALISED = (
    "rrlyrae cepheid planetary_transit short_timescale long_period_variable "
    "eclipsing_binary rotation_modulation flaring_star pms_oscillator agn yso "
    "microlensing compact_companion"
).split()

STATS = [
    "num_selected_g_fov", "time_duration_g_fov", "mean_mag_g_fov", "median_mag_g_fov",
    "range_mag_g_fov", "trimmed_range_mag_g_fov", "std_dev_mag_g_fov",
    "skewness_mag_g_fov", "kurtosis_mag_g_fov", "mad_mag_g_fov", "abbe_mag_g_fov",
    "iqr_mag_g_fov", "stetson_mag_g_fov", "std_dev_over_rms_err_mag_g_fov",
    "outlier_median_g_fov", "num_selected_bp", "num_selected_rp",
    "trimmed_range_mag_bp", "trimmed_range_mag_rp",
    "pearson_mag_g_bp", "pearson_mag_g_rp", "pearson_mag_bp_rp",
    "in_vari_classifier_result", "in_vari_unsupervised",
]
CLASS_PROBS = """prob_acep prob_acv prob_acyg prob_agn prob_arrd prob_bcep prob_be_gcas prob_blap
prob_blazar prob_cep prob_cp prob_cv prob_dcep prob_dsct_sxphe prob_ea_eb prob_ecl prob_ell prob_ep
prob_ew prob_galaxy prob_gdor prob_hb prob_l prob_lpv prob_m prob_microlensing prob_n prob_other
prob_rcb prob_rr prob_rrab prob_rrc prob_rrd prob_rs prob_rv prob_s prob_sdb prob_sdor prob_sn
prob_solarlike prob_spb prob_sxari prob_syst prob_t2cep prob_wd prob_wr prob_yso prob_zzlep""".split()


MAX_SOURCE_ID = 12 * 4**12 * 2**35  # source_id = healpix12 * 2^35 + ...; healpix order 12 has 12*4^12 pixels
N_CHUNKS = 192  # one full 3-table join times out; slicing by source_id (= sky region) lets indexes work


def build_adql(lo: int | None = None, hi: int | None = None) -> str:
    not_spec = " AND ".join(f"s.in_vari_{x}='false'" for x in SPECIALISED)
    rng = f" AND s.source_id >= {lo} AND s.source_id < {hi}" if lo is not None else ""
    cols = ", ".join(f"s.{c}" for c in STATS)
    ovr = ", ".join(f"o.{p} AS ovr_{p}" for p in CLASS_PROBS)
    return f"""
SELECT s.source_id, {cols},
  g.ra, g.dec, g.l, g.b, g.parallax, g.parallax_over_error, g.pmra, g.pmdec, g.ruwe,
  g.phot_g_mean_mag, g.bp_rp, g.blended, g.unreliable_astrometry, g.unreliable_g_photometry,
  g.ipd_frac_multi_peak, g.ipd_frac_odd_win, g.ipd_gof_harmonic_amplitude,
  g.astrometric_excess_noise, g.radial_velocity, g.teff, g.logg, g.distance_gspphot, g.ag,
  g.phot_variable_flag, g.phot_variable_score, g.phot_variable_best_class,
  m.classifier_best_class_name AS mc_class, m.classifier_best_class_prob AS mc_prob,
  {ovr}
FROM gaiadr4.vari_summary AS s
LEFT JOIN gaiadr4.gaia_source AS g ON g.source_id = s.source_id
LEFT JOIN gaiadr4.vari_classifier_result AS m
  ON m.source_id = s.source_id AND m.classifier_name = 'Multiclass'
LEFT JOIN gaiadr4.vari_classifier_result AS o
  ON o.source_id = s.source_id AND o.classifier_name = 'Ovr'
WHERE s.mean_mag_g_fov < 15 AND s.num_selected_g_fov >= 40
  AND s.std_dev_over_rms_err_mag_g_fov > 5 AND s.trimmed_range_mag_g_fov > 0.2
  AND {not_spec}{rng}
"""


def main() -> None:
    import pandas as pd

    data = Path(__file__).parent.parent / "data"
    chunks = data / "chunks"
    chunks.mkdir(parents=True, exist_ok=True)
    out = data / "unclassified_bright.parquet"
    step = MAX_SOURCE_ID // N_CHUNKS + 1
    failed = []
    for i in range(N_CHUNKS):
        f = chunks / f"unclassified_{i:03d}.parquet"
        if f.exists():  # resumable: rerun the script to fill in failed chunks
            continue
        try:
            t = query(build_adql(i * step, (i + 1) * step), async_job=True, retries=5)
        except Exception as e:  # archive overloaded after release; skip, retry later
            failed.append(i)
            print(f"chunk {i + 1}/{N_CHUNKS}: FAILED ({str(e)[:80].strip()})", flush=True)
            continue
        t.to_pandas().to_parquet(f)
        print(f"chunk {i + 1}/{N_CHUNKS}: {len(t)} rows", flush=True)
    if failed:
        print(f"{len(failed)} chunks failed: {failed} -> rerun to retry", flush=True)
        return
    df = pd.concat([pd.read_parquet(f) for f in sorted(chunks.glob("unclassified_*.parquet"))])
    print(f"rows: {len(df)}, unique sources: {df.source_id.nunique()}")
    df.to_parquet(out)
    print("saved", out)


if __name__ == "__main__":
    main()
