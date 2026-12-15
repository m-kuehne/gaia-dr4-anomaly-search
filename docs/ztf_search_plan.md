# ZTF DR24 microlensing search: plan (prepared 2026-12-15, not yet run)

## Why
- ZTF public light curves (DR24, 2018-03 to 2025) cover the northern sky to r ≈ 20.5 with hundreds of epochs per star.
- Published ZTF microlensing searches stop at DR17 (2018–2023): Rodriguez et al. 2022 (DR5, plane, 60 events),
  Medford et al. 2023 (DR5, 60), Zhai et al. 2024 (DR17, 155 high-confidence + 54 possible;
  [Zenodo](https://zenodo.org/doi/10.5281/zenodo.10976973)). DR24 adds about two more years, and a second independent
  search over the earlier years can catch events they missed.
- **Impact goal: long events (tE > 100 d).** With ZTF's dense sampling the annual microlensing parallax can be
  measured. A long event with a small parallax and no light from the lens is the standard way to select
  black-hole and neutron-star lens candidates (as done with OGLE data). Only one isolated stellar-mass black hole
  is confirmed so far.

## Limits we know of
- Gaia DR4 epochs end in **January 2020**, so Gaia only confirms or measures astrometry for events from 2018–2019,
  and most of those are already in the published lists. Events from 2020–2025 are confirmed with the ZTF g band
  (lensing is achromatic), ASAS-SN for bright stars and ATLAS. Gaia DR5 (~2030) will cover them astrometrically.
- Bright, long, known 2018–19 events (ZTF19abagvae/Gaia19eca, ZTF19aavnrqt/Gaia19dae, ZTF18abqbeqv, r_s ≈ 17)
  are a small side project for Gaia DR4 epoch astrometry. Check the Gaia Alerts mass paper and the DR4 repos
  (munimtechnologies/dark-lens-dr4, slopdealer/...-astrometric-microlensing-audit) first.

## Pipeline ([`src/ztf_lens_search.py`](../src/ztf_lens_search.py))
1. Stream the 77,684 r-band files (one per field / CCD / quadrant), only the needed columns, Galactic plane first.
2. Keep epochs with catflags = 0; per-exposure ensemble correction on bright stars of the same quadrant, and drop
   exposures with unusual scatter (bad frames).
3. Stars with ≥ 50 clean epochs and median r < 20.
4. GPU prefilter and point-lens fit reused from the Gaia search; stricter cuts for dense sampling
   (≥ 10 magnified epochs, ≥ 3 on each side of the peak, flat baseline).
5. Triage (to do): merge duplicates across overlapping fields, match against the known lists
   (`data/ext/ztfml/known_ztf_ml.csv`: 329 rows from the three papers, plus Gaia DR4, OGLE, KMTNet), g-band colour
   test, Gaia DR4 counterpart, ASAS-SN, TNS; then a parallax fit for every event with tE > 60 d.

## Cost
- About 8.3 TB for all bands; the r band alone is roughly 4 TB. The GPU, not the network, is expected to limit speed.
