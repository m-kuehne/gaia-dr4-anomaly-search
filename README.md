# Gaia DR4 anomaly search

Human + AI feedback loop on Gaia Data Release 4 (published 2026-12-02):
the PC runs queries/pipelines, an AI assistant (Claude, Anthropic) reviews candidates and
diagnostics and proposes the next run.

Goal: find variable or astrometric objects that the DPAC pipelines left
unclassified or mis-handled, vet them against known catalogues, and publish
short notes (RNAAS / arXiv) or a small catalogue.

![explainer](docs/figures/explainer.png)

## Candidate 1: unflagged 2017 microlensing event with lens-mass measurement

> **Status: candidate, not peer-reviewed.** Analysis by the author with AI assistance;
> not yet checked by microlensing experts. Feedback is very welcome (open an issue).
> First posted 2026-12-13.

**Source:** Gaia DR4 170329679884731008 (RA 60.10738°, Dec +32.59095°, l = 162.8°, b = −15.3°),
a red giant (Teff ≈ 4820 K, log g ≈ 2.4) at ≈ 3.2 kpc, G = 14.03, RUWE 1.01.
Not in VSX, SIMBAD, TNS, Gaia science alerts or the DR4 `vari_microlensing` table, and not
among the 56 alert-based events of arXiv:2611.24561.

**Findings**

| | result |
|---|---|
| Event | single achromatic brightening, peak BJD ≈ 2458014 (2017-09-24), ΔG ≈ 2.2 mag; confirmed independently in ASAS-SN V (no other brightening in ~15 yr) |
| Photometric fit (Gaia G + ASAS-SN V) | PSPL with annual parallax: tE ≈ 48.6 d, u0 ≈ 0.126, blending fs ≈ 1 |
| Microlensing parallax | Δχ² = 579 vs. no parallax; πE = (πE,N, πE,E) ≈ (−0.149, −0.546), \|πE\| ≈ 0.57 |
| Microlensing parallax, Gaia G alone | Δχ² ≈ 48 (0.01 mag floor), same πE,E; the asymmetry is not caused by ground-based systematics |
| Astrometric microlensing (Gaia DR4 epoch astrometry, 59 transits along scan) | θE = 0.655 ± 0.098 mas (6.7σ, Δχ² = 45) with noise calibrated on **3,489 neighbouring stars** (same HEALPix row group, G 12.5–15.5). None of the neighbours reaches 6.7σ with the same template, there is no common position jump at the event time, and injected signals are recovered without bias. The axis and sign of the shift agree with the photometric πE |
| **Joint fit** (photometry + astrometry, MCMC, calibrated astrometric noise) | θE = 0.654 (+0.097/−0.100) mas, \|πE\| = 0.577 ± 0.04 at PA 256° ± 5°, tE = 48.4 ± 1.6 d. u0 < 0 is preferred by Δχ² = 4 (the u0 > 0 solution gives the same mass) |
| **Lens** | **M = 0.139 (+0.024/−0.023) M☉** (95%: 0.094–0.188) at **D_L = 1.53 (+0.16/−0.14) kpc**, μ_rel ≈ 5.0 mas/yr. Lens light is not required (fs ≈ 1), consistent with an M dwarf |
| **Xallarap** (source-orbit alternative, free period 10–3000 d) | Periods < 35 d: worse than parallax by Δχ² > 280. 35–145 d: worse by Δχ² 33–285, needs a 2–10 M☉ dark companion, and the predicted source wobble is disfavoured by Gaia astrometry (Δχ² +11 to +300). ≥ 160 d: fits as well as parallax but needs a 17 to > 1000 M☉ dark companion and a 0.5–18 mas source wobble excluded by Gaia astrometry (Δχ² > 900). **Annual parallax is the only physical explanation** |

**Internal review** (independent AI referee, 2026-12-13): [`docs/review/`](docs/review/2026-12-13_internal_referee_report.md).
Verdict: the event and the parallax are likely real; the astrometric mass is plausible but not proven.
Follow-up on the review ([`src/comparison_astrometry.py`](src/comparison_astrometry.py), figure below):
- **Noise calibration: done.** On the neighbours, the per-transit excess noise is 0.023 mas and the same-day shared error is 0.006 mas.
- **Common calibration jump: ruled out.** The neighbours' mean step is < 0.01 mas, against 0.32 mas for the target. A source-specific step still fits as well as lensing, because the data cannot separate the two shapes.

Further follow-up (2026-12-13): joint MCMC fit ([`src/joint_fit.py`](src/joint_fit.py), summary in
[`docs/review/joint_fit_summary.txt`](docs/review/joint_fit_summary.txt)) and xallarap scan
([`src/xallarap_test.py`](src/xallarap_test.py)). Both are in the table above.

Still open:
- A source-specific position step cannot be excluded by the shape of the signal alone.
- Gaia alerts CSV, ATLAS and ADS full-text checks.
- Expert review.

![joint fit](docs/figures/170329679884731008_joint.png)
![xallarap](docs/figures/170329679884731008_xallarap.png)

![comparison stars](docs/figures/170329679884731008_comparison.png)

A sign error in the trajectory's perpendicular component was found by the review and fixed (θE 0.68 → 0.66).
Details and all numbers: [`docs/dr4_notes.md`](docs/dr4_notes.md).

![event](docs/figures/170329679884731008_event.png)
![parallax fit](docs/figures/170329679884731008_parallax.png)
![astrometry](docs/figures/170329679884731008_astrometry.png)

Reproduce: `src/followup_event.py` → `src/parallax_fit.py` → `src/astrometry_fit.py` → `src/comparison_astrometry.py` → `src/joint_fit.py` → `src/xallarap_test.py`.

## Dedicated microlensing search (running)

[`src/lens_search.py`](src/lens_search.py) streams the G-band epoch photometry of all 33,470 DR4 bulk files and fits
single-lens (PSPL) models to every star brighter than G = 19.5 with significant brightening. Models are fit on the GPU
(batched grid plus gradient refinement). The Galactic plane is processed first. Validation: the event above is recovered
(Δχ² ≈ 1.7×10⁶) and is the only candidate among the ~100k stars of its file.

## Setup

```powershell
py -3.12 -m venv .venv
.venv\Scripts\python -m pip install -r requirements.txt --extra-index-url https://download.pytorch.org/whl/cu128
```

## Layout

- `src/` – pipeline code (TAP selection, ranking, cross-match, bulk-CDN epoch data access, fits)
- `docs/dr4_notes.md` – what DR4 contains, what DPAC already did, caveats, access notes, results log
- `docs/figures/` – figures for candidates
- `data/` – local downloads (git-ignored)

## Acknowledgements and data credits

This work has made use of data from the European Space Agency (ESA) mission *Gaia*
(https://www.cosmos.esa.int/gaia), processed by the Gaia Data Processing and Analysis Consortium
(DPAC, https://www.cosmos.esa.int/web/gaia/dpac/consortium). Funding for the DPAC has been provided
by national institutions, in particular the institutions participating in the Gaia Multilateral
Agreement. Gaia data are released under CC BY-SA 3.0 IGO.

This work uses photometry from the All-Sky Automated Survey for Supernovae (ASAS-SN; Shappee et al. 2014;
Kochanek et al. 2017) via ASAS-SN Sky Patrol, and the AAVSO International Variable Star Index (VSX).

Analysis was carried out with the help of Claude (Anthropic), an AI assistant.

Code: MIT license (see `LICENSE`).
