# Gaia DR4 anomaly search

Human + AI feedback loop on Gaia Data Release 4 (published 2026-12-02):
the PC runs queries/pipelines, an AI assistant (Claude, Anthropic) reviews candidates and
diagnostics and proposes the next run.

Goal: find variable or astrometric objects that the DPAC pipelines left
unclassified or mis-handled, vet them against known catalogues, and publish
short notes (RNAAS / arXiv) or a small catalogue.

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
| Astrometric microlensing (Gaia DR4 epoch astrometry, 59 transits / 517 CCD along-scan measurements) | θE = 0.68 ± 0.11 mas (6.1σ, Δχ² = 37.7); free-direction fit gives the lens–source motion axis at 70°, vs. 75° from the photometric πE |
| Implied lens | M = θE/(κ πE) ≈ 0.15 M☉ at D_L ≈ 1.4 kpc, μ_rel ≈ 5 mas/yr; consistent with an unseen M dwarf (no blend light) |

Robustness checks, caveats and all numbers: [`docs/dr4_notes.md`](docs/dr4_notes.md).
Open items: joint photometric + astrometric fit with full error budget, systematics review of
DR4 epoch astrometry, ATLAS/other survey data.

![event](docs/figures/170329679884731008_event.png)
![parallax fit](docs/figures/170329679884731008_parallax.png)
![astrometry](docs/figures/170329679884731008_astrometry.png)

Reproduce: `src/followup_event.py` → `src/parallax_fit.py` → `src/astrometry_fit.py`.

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
