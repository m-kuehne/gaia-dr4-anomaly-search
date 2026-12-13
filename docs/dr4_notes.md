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

## Candidate directions
1. Bright (G < 15) strongly variable sources with no class or high `prob_other`.
   Cluster them on summary statistics and fetch light curves of the outliers.
2. Long-timescale oddballs (dippers, slow fades, outbursts): select on skewness, Abbe value and trimmed range.
3. Cross-match the leftovers with TESS, ZTF and WISE.
4. Later: astrometric wobble (high RUWE) without an NSS solution, using epoch astrometry.
