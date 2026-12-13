# Gaia DR4 – working notes (2026-12-13)

Sources: Gaia Collaboration, Brown et al., *Gaia DR4: Content and Properties*
(arXiv:2612.06191); Fabricius et al., *Gaia DR4: Catalogue validation* (arXiv:2612.02792).
Numbers marked (~) came from a summarised read of the papers and still need checking.

## Contents
- `all_source_astrometry`: 2,793,009,568 sources. `gaia_source`: ~2.0 billion with reliable astrometry and photometry.
- Epoch photometry for practically all sources (~2.75 billion with G). Mean epochs: ~359 G, ~29 BP, ~27 RP (~). Time span is 5.5 years.
  **There are no quality flags on the epoch photometry. Outliers and spurious epochs must be filtered by the user.**
- Epoch astrometry: fit **along-scan only**, because the across-scan coordinate is derived from the solution.
- Epoch XP spectra (~2.1 billion sources) and epoch RVS spectra (~296 million sources).
- Access: TAP schema `gaiadr4.*` (120 tables). Arrays (light curves, spectra) come via DataLink.

## What DPAC already did (we should not duplicate it)
- Variability: ~281 million sources variable plus ~111 million possibly variable, but only ~27 million in 36 classes (~).
  Tables: `vari_summary` (statistics plus `in_vari_*` membership flags for all specialised tables),
  `vari_classifier_result` (supervised; probabilities for ~48 classes including `prob_other`),
  `vari_unsupervised` (latent coordinates and 2D visualisation), and specialised tables
  (eclipsing binaries, LPVs, RR Lyrae, Cepheids, YSOs, flaring stars, AGN, microlensing,
  compact companions, planetary transits, short-timescale variables).
- Astrophysical classification: DSC / UCA / OA in `ap_class`. OA (outlier analysis) gives a definite class for only ~7% of sources; the rest are UNKNOWN.
- Non-single stars: ~5.9 million two-body orbits and ~3.5 million acceleration solutions (~). Selection by BIC with purity favoured over completeness, so there should be many missed binaries.
- Exoplanets: `gaia_exoplanet_candidates`, 1,007 transit systems (362 new), 1,360 microlensing events (482 new), 23 new dormant black holes (`bh_two_body_orbit`).

## Caveats
- Scanning law adds spurious periods (6 h spin, 63 d precession). Check against `spurious_signal`.
- 484 million sources in `all_source_astrometry` are flagged spurious. Use `unreliable_astrometry` and `quality_flag`.
- Crowded fields: completeness drops to G ≈ 19–20.6.
- `vari_*` tables have known glitches: zero errors, out-of-range epochs, Fourier ratios outside [0,1].
- Known-issues page: https://www.cosmos.esa.int/web/gaia/dr4-known-issues

## First observations (our own)
- Test query (G < 14, range > 0.5 mag, skewness > 2) → 3 of 5 sources had **no** supervised class.
  Bright, strongly variable sources without a class exist and are easy to select.
- On 2026-12-13 TAP works, but DataLink epoch photometry returns HTTP 500 (server-side database error).
  Archive maintenance is announced for 2026-12-14, 09:00–17:00 CET.

## Access lessons (2026-12-13)
- Bulk VOParquet files: https://cdn.gea.esac.esa.int/Gaia/gdr4/ (listing via https://gaia-dr4.eu-1.cdn77-storage.com/?prefix=...&delimiter=/).
  Epoch photometry is 7.2 TB in 33,470 files (~226 MB each, 2 row groups), split by adaptive-HEALPix region.
  `src/lightcurves.py` reads only the needed row groups with HTTP range requests (~8 s per source, less when sources share a row group).
- Epoch photometry is in long format: one row per transit (`g_obs_time` = BJD − 2455197.5).
- `transit_proc_flags` is non-zero for almost every epoch, so it does **not** mark rejected epochs. Those are in `vari_epoch_flags` (158 GB, not yet used).
- The CDS XMatch service and TAPVizieR were down. VSX was downloaded from the Harvard VizieR mirror (G-band max < 17: 5.99 million rows) and is matched locally.
- One three-table join over the whole sky times out. Splitting by `source_id` range (= sky region) into 192 slices works, at ~40 s per slice.

## Review round 1 (partial sample, 51/192 slices)
- Quality cuts remove ~46%: not in gaia_source 15%, blended 7%, multi-peak doubles 24%.
- The Ovr classifier labels ~89% of the remaining sources "other" with p ≈ 0.998, so DPAC knows they are variable but not what they are.
- Only 10.8% are in VSX.
- **Artifact class:** high RUWE (20–40) plus quantised G-only drops of 0.5–0.9 mag, with BP/RP flat. These are unresolved doubles losing the companion at some scan angles. High RUWE is 14% of the top-1000 anomalies vs. 2% overall, so review now defaults to RUWE < 1.4.
- **Candidate:** Gaia DR4 170329679884731008 (RA 60.1074, Dec +32.5909; l = 162.8, b = −15.3).
  Red giant (Teff 4820 K, log g 2.39, d ≈ 3.2 kpc, G = 14.0, RUWE 1.01), no bright neighbour within 15″.
  A single achromatic brightening of ~2.2 mag peaking near BJD 2458015 (2017-09-26), rising over ~50 days, otherwise flat for 5 years.
  Not in VSX, `science_alerts` or `vari_microlensing`. It is a possible microlensing event.

### Follow-up 2026-12-13 (`src/followup_event.py`)
- **ASAS-SN Sky Patrol V3** (star 1222334 = AV3_040025.77+323527.4; serve_id db0f41e10a70de2f) confirms the event independently.
  V baseline is 14.46. Peak V = 12.25 at BJD 2458013 (2017-09-24). Back to baseline by ~2458100. No other brightening in 15 years (V 2012–2018, g 2018–2026).
  The old SkyPatrol V2 client was retired on 2026-12-01. Use the V3 HTTP API (`/v3/r/{serve_id}/stars/{id}/lc?format=csv`).
- **PSPL fit to ASAS-SN V:** t0 = 2458011.9, u0 = 0.126, tE = 49.8 d, A_max ≈ 8, fs = 0.97 (unblended), χ²/dof = 2.0 with a 0.02 mag error floor.
  Mild asymmetry: the rise is slower, and the decline is 0.2–0.36 mag fainter at equal |t − t_peak|. Annual parallax is plausible for tE = 50 d. Fitting a parallax model is still to do.
- **Achromatic:** Gaia BP−RP is 1.574–1.580 during the event vs 1.571 outside it. Gaia G scatter outside the event is 0.006 mag.
- **Not previously reported (quick checks):** nothing in SIMBAD within 30″ (CfA mirror) and nothing in TNS within 10″.
  A web search found other 2017 anticentre events at other positions (TCP J05074264+2447555, ASASSN-V J044558.57+081444.6), not this one.
  Not yet checked: ADS full text, ATel/CBAT archives, Gaia Alerts web index, ATLAS forced photometry (needs an account).
- **Ideas for more:** Gaia DR4 has 68 epoch XP spectra and 26 RVS RV epochs for this star. Spectra taken during magnification should be unchanged (a lensing test).
  Gaia epoch astrometry during the event may show an astrometric-microlensing centroid shift, which would give the lens mass.

## Candidate directions
1. Bright (G < 15) strongly variable sources with no class or high `prob_other`.
   Cluster them on summary statistics and fetch light curves of the outliers.
2. Long-timescale oddballs (dippers, slow fades, outbursts): select on skewness, Abbe value and trimmed range.
3. Cross-match the leftovers with TESS, ZTF and WISE.
4. Later: astrometric wobble (high RUWE) without an NSS solution, using epoch astrometry.
