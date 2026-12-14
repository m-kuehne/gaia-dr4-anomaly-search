# Plan: dormant black holes (and neutron stars) in Gaia DR4 binaries (2026-12-14)

## Idea
A star orbiting an invisible massive companion moves on a small ellipse on the sky. From the
orbit size a0 (mas), parallax ϖ and period P, Kepler's third law gives the mass of the system. If the
companion is heavier than ~3 M☉ but contributes no light, it must be a black hole; 1.3–3 M☉ dark → neutron star.
This is how Gaia BH1, BH2 and BH3 were found.

## What DR4 provides (checked on the CDN, 2026-12-14)
| Product | Size | Content |
|---|---|---|
| `nss_two_body_orbit` | 2.7 GB | official orbits (astrometric, spectroscopic, eclipsing), ~5.9 M |
| `nss_acceleration_astro` | 1.2 GB | accelerating stars, ~3.5 M (orbit too long to close in 5.5 yr) |
| `nss_masses` | 171 MB | DPAC mass estimates for NSS solutions |
| `bh_two_body_orbit` | 117 kB | the 23 new dormant BHs DPAC announced |
| `gbms` | 11 GB | DPAC binary-mass product (contents still to check) |
| `epoch_astrometry_golden_sample` | 3.6 TB | per-transit along-scan positions, **G < 16 only** (12,435 files) |
| `epoch_astrometry` (all) | 62 TB | only on request to the Gaia Helpdesk, or per source via DataLink / ESA Datalabs |

The NSS selection favours purity over completeness (BIC cuts), so real orbits are missing from it.
Gaia BH1 (G 13.8), BH2 (G 12.3) and BH3 (G 11.0) are all brighter than G 16, so they are inside the Golden sample
and serve as test cases.

## Stage A: mine the official orbits (cheap: ~5 GB, a few hours)
1. Download `nss_two_body_orbit`, `nss_masses`, `bh_two_body_orbit`, `nss_acceleration_astro`.
2. For every astrometric orbit: mass function from a0, ϖ, P; primary mass from DR4 astrophysical parameters
   (or the DPAC mass); minimum dark-companion mass assuming the companion is dark.
3. Check the luminous-companion alternative: a companion of that mass on the main sequence would be visible
   (flux ratio vs. photocentre orbit). Keep systems where a luminous companion is excluded.
4. Remove the 23 published BHs and known objects (SIMBAD, literature); what remains are the systems DPAC did
   not announce: candidates just under their thresholds, neutron-star candidates (1.3–3 M☉, a niche DPAC
   barely treated), and BHs around giants or in triples.
5. Accelerations: very large accelerations of nearby faint stars imply massive dark companions on long orbits.

## Stage B: our own orbit search in the epoch astrometry (G < 16, ~3 days of download)
1. Stream the 3.6 TB Golden sample like the photometry (nothing stored except per-source fit results).
2. Per source, on the GPU: fit the single-star model (5 parameters) to the along-scan positions, then a
   Keplerian orbit on a period grid (30–3000 d; for fixed P, e, T the model is linear in the Thiele–Innes
   constants, so a grid plus linear least squares is fast). Keep Δχ², a0, P, e and a significance test.
3. Selection: significant orbits **without** an NSS solution, or with an NSS solution that disagrees; then the
   same mass-function and dark-companion test as in Stage A.
4. Calibration: false-orbit rate from neighbouring stars in the same files (like the lens astrometry test);
   scan-law periods (63 d, 6 h) masked; validation on Gaia BH1/BH2/BH3 and a sample of published NSS orbits.
5. Timing: runs after the lensing search finishes (~Tuesday night), because both share the download bandwidth.

## Stage C: vetting each candidate
- Gaia DR4 radial velocities (`rv_amplitude_robust`, epoch RVS where available): a massive companion causes
  tens of km/s of RV variation.
- ASAS-SN / ZTF light curves: ellipsoidal variation or eclipses would reveal a luminous or close companion.
- SED / spectral type: is the primary mass reliable (giant vs dwarf)?
- Final confirmation needs spectroscopic RV follow-up at a telescope. That means contacting observers, which we
  only do after the user decides.

## Realistic expectations
- DPAC already published 23 BHs from the same data, so the obvious cases are taken.
- Best chances: neutron-star candidates (less covered), BH candidates just below DPAC's significance cuts,
  and orbits the NSS pipeline missed (Stage B). A handful of credible new dark-companion candidates would be a
  publishable result; a confirmed new BH needs follow-up spectroscopy.
- Main pitfalls: triples, luminous companions mimicking a large photocentre orbit, wrong primary masses for
  giants, and astrometric systematics in bright stars (G < 13, window gating).
