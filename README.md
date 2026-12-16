# Gaia DR4 anomaly search

Human + AI feedback loop on Gaia Data Release 4 (published 2026-12-02):
the PC runs queries/pipelines, an AI assistant (Claude, Anthropic) reviews candidates and
diagnostics and proposes the next run.

Goal: find variable or astrometric objects that the DPAC pipelines left
unclassified or mis-handled, vet them against known catalogues, and publish
short notes (RNAAS / arXiv) or a small catalogue.

## New findings at a glance

> All are candidates, not peer-reviewed. Each was checked against the Gaia DR4 microlensing catalogue and variability
> classifier, OGLE (EWS and Galactic-plane events), KMTNet, TNS, SIMBAD, VSX, the Gaia DR3, ATLAS, ZTF and ASAS-SN
> variable catalogues, and about 300 public GitHub repositories of other DR4 analyses. Last updated 2026-12-16.

| # | Gaia DR4 source_id | What | Why it is interesting | Details |
|---|---|---|---|---|
| 1 | 170329679884731008 | Unflagged 2017 microlensing event with an astrometric lens mass (0.14 M☉) | Not in Gaia's catalogue of 1,360 events, and Gaia's variability classifier gives it no microlensing probability; image shift seen in Gaia astrometry. Mass plausible, not proven. | [section below](#lensing-event-170329679884731008-unflagged-2017-event-with-a-lens-mass-measurement) |
| 2 | 4052873291135325312 | Microlensing event in a bright bulge giant (baseline G 14.2), 2019 | Confirmed by ASAS-SN; just outside the OGLE/KMTNet fields | [light curve](docs/followup/4052873291135325312_gaia_asassn.png) |
| 3 | 4143806609213044608 | Microlensing event, 2018 (+1.2 mag, ~24 d) | Confirmed by ASAS-SN; outside the OGLE/KMTNet fields | [notes](docs/followup/4143806609213044608.md) |
| 4 | 4052231068882375296 | Microlensing event, 2017 (+0.9 mag, 5–10 d) | Confirmed by ASAS-SN (blended) | [light curve](docs/followup/4052231068882375296_gaia.png) |
| 5 | 4051602393069905664 | Weak microlensing candidate, 2019 (0.3 mag) | Clean shape, but no colour data and no independent confirmation | [details](#microlensing-events-not-found-in-any-catalogue-we-checked) |

For #2–4, Gaia's DR4 variability classifier gives a microlensing probability of 0.89–1.0, but they are not in Gaia's
published microlensing catalogue and we found no report of them as events. What we add is the model fit and the
independent confirmation in ASAS-SN.

**Found independently, but others were first** (our analysis agrees with theirs):

| Gaia DR4 source_id | What | Earlier report | What we add |
|---|---|---|---|
| 443453449168206464 | Deep dimmer: 0.8 mag (2017, Gaia), 2.0 mag (2020–21, ZTF), 0.15 mag (2023) | [Frostbyrne/gaia-dr4-fading-stars](https://github.com/Frostbyrne/gaia-dr4-fading-stars) (2026-12-07), grade A "single deep occultation" | The dips may repeat every ~3 years (next one 2026–27?); [write-up](docs/followup/443453449168206464.md) |
| 5719121487212684288 | Distant red giant, single 0.55 mag dimming lasting 2–7 months (2017) | [Frostbyrne/gaia-dr4-fading-stars](https://github.com/Frostbyrne/gaia-dr4-fading-stars) (2026-12-07), grade A "single occultation" | BP/RP depths, per-transit check; [notes](docs/followup/5719121487212684288.md) |
| 5522127482121195264 | Young star in Vela with dust-disk dimmings (2015, 2017) | Gaia DR4 classifier: young stellar object (p = 0.85) | Nothing beyond the classification |
| 1211746751082986880, 5266565932888683904 | Two fading white dwarfs (2017) | [CraigVG/wd-fading-gaia-dr4](https://github.com/CraigVG/wd-fading-gaia-dr4) (2026-12-05) | Nothing new; [notes](docs/followup/1211746751082986880.md) |
| 4090666220147659392 | Microlensing event, 2015 | OGLE Galactic-plane survey (Mróz et al. 2020) | Nothing new |
| 16 objects | Dark companions in the neutron-star mass range | GAMS (Shahaf et al. 2026) | Independent mass estimates ([below](#dark-companions-no-new-black-holes-neutron-star-candidates-confirm-published-ones)) |

The full list of the 82 reviewed candidates, including the rejected ones, is in
[`docs/followup/verdicts.csv`](docs/followup/verdicts.csv).

## Lensing event 170329679884731008: unflagged 2017 event with a lens-mass measurement

![explainer](docs/figures/explainer.png)

> **Status: candidate, not peer-reviewed.** Analysis by the author with AI assistance;
> not yet checked by microlensing experts. Feedback is very welcome (open an issue).
> First posted 2026-12-13.

**Source:** Gaia DR4 170329679884731008 (RA 60.10738°, Dec +32.59095°, l = 162.8°, b = −15.3°),
a red giant (Teff ≈ 4820 K, log g ≈ 2.4) at ≈ 3.2 kpc, G = 14.03, RUWE 1.01.
Not in VSX, SIMBAD, TNS (where Gaia Science Alerts are reported) or the DR4 microlensing catalogue
(Wyrzykowski et al. 2026, 1,360 events), and not among the alert-based events of arXiv:2611.24561.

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
- Checks against the Gaia Alerts archive itself (unreachable so far), ATLAS and ADS full text.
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

## Dedicated microlensing search

[`src/lens_search.py`](src/lens_search.py) streams the G-band epoch photometry of all 33,470 DR4 bulk files and fits
single-lens (PSPL) models to every star brighter than G = 19.5 with significant brightening. Models are fit on the GPU
(batched grid plus gradient refinement). The Galactic plane is processed first. Finished 2026-12-16: all 33,470 files, 57.9 million sources, 62 lens candidates
passed the fit cuts. Validation: the lensing event above is recovered
(Δχ² ≈ 1.7×10⁶) and is the only candidate among the ~100k stars of its file.

The same fit runs over ZTF DR24 r-band light curves ([`src/ztf_lens_search.py`](src/ztf_lens_search.py),
[plan](docs/ztf_search_plan.md)), main survey fields first. It recovers the known event ZTF19aavnrqt; after the
first ~300 files (about 7 million objects) it has found no new lensing candidate. Running.

## Candidate details

> **Status: candidates, not peer-reviewed.** Listed here if they passed our artefact checks. Objects that others
> reported first are marked as such. Each row links to its notes. Feedback and pointers to earlier reports are very welcome (open an issue).
> Last updated 2026-12-16. The search of all DR4 data files is complete.

Every candidate the search raises is reviewed by hand. All verdicts, including rejected and already-known objects,
are in [`docs/followup/verdicts.csv`](docs/followup/verdicts.csv). As of 2026-12-16 there are 82 reviews: 41 artefacts or
ordinary variables, 15 doubtful, 21 known objects (6 of them found by our search independently), and 5 new candidates.

### Microlensing events not found in any catalogue we checked

| Gaia DR4 source_id | Position (RA, Dec) | Peak | Event | Confirmation | Notes |
|---|---|---|---|---|---|
| 170329679884731008 | 60.10738, +32.59095 | 2017-09-24 | ΔG 2.2 mag, tE 48 d, lens mass 0.14 M☉ | ASAS-SN V, Gaia astrometry | [section above](#lensing-event-170329679884731008-unflagged-2017-event-with-a-lens-mass-measurement) |
| 4143806609213044608 | 269.77087, −17.77351 | 2018-08-21 | ΔG 1.2 mag, tE 24 d, u0 0.25 | ASAS-SN V/g | [notes](docs/followup/4143806609213044608.md); just outside the OGLE and KMTNet fields |
| 4052231068882375296 | 274.53221, −27.62115 | 2017-05-13 | ΔG 0.9 mag, tE 5–10 d | ASAS-SN V (blended) | [Gaia light curve](docs/followup/4052231068882375296_gaia.png); no repeat in ASAS-SN 2018–2026 |
| 4052873291135325312 | 276.61870, −25.94473 | 2019-09-13 | ΔG 0.3 mag, tE ≈ 35 d | ASAS-SN g (clean, same shape) | [Gaia + ASAS-SN light curve](docs/followup/4052873291135325312_gaia_asassn.png); bright bulge giant (G 14.2) just outside the OGLE/KMT fields; flat 2016–2026 otherwise |
| 4051602393069905664 | 277.61095, −27.84399 | 2019-03 | ΔG 0.3 mag, tE ≈ 100 d (weak) | none (too faint for ASAS-SN) | smooth symmetric bump on 3 Gaia visits; no BP/RP epochs, so no colour test |

Checked for each event: the Gaia DR4 microlensing catalogue (Wyrzykowski et al. 2026), OGLE-IV EWS 2014–2019,
OGLE-IV Galactic-plane events (Mróz et al. 2020), KMTNet 2016–2025, TNS (where Gaia Science Alerts are reported), SIMBAD,
VSX, and the Gaia DR3, ATLAS, ZTF and ASAS-SN variable catalogues. The Gaia Alerts archive itself was unreachable.

### Long dimmings

A separate detector in the same pass ([`src/oddity.py`](src/oddity.py), review in [`src/nonlens.py`](src/nonlens.py))
looks for stars that fade for weeks and recover. A dimming is kept only if BP and RP fade too, and if the other stars
observed in the same scans are unaffected ([`src/same_scan.py`](src/same_scan.py)).

| Gaia DR4 source_id | Object | Dimming | Notes |
|---|---|---|---|
| 443453449168206464 | distant reddened star (Teff ≈ 5200 K, A_G ≈ 1.8), l 144.7°, b −3.0° | 0.8 mag 2017 (Gaia), **2.0 mag 2020 (ZTF)**, 0.15 mag 2023 | [write-up](docs/followup/443453449168206464.md), [Gaia + ZTF light curve](docs/followup/443453449168206464_gaia_ztf.png). Repeating deep dimmer, dips about 3 years apart; ZTF neighbours flat; no infrared excess; not in VSX/TNS. Likely a dusty companion or disk passing in front of the star. **Found earlier** by [Frostbyrne/gaia-dr4-fading-stars](https://github.com/Frostbyrne/gaia-dr4-fading-stars) (2026-12-07). |
| 5522127482121195264 | young star in Vela (G 17.9, 2.5 kpc, strong infrared excess; YSO probability 0.985) | 0.15 mag 2015 (~100 d), up to 0.66 mag 2017 (~310 d), irregular | Dust-disk "dipper", a known class. Gaia DR4's classifier already labels it a young stellar object (p = 0.85). |

The detector also found two white dwarfs that fade: WDJ151325.92+184027.05 (1211746751082986880; 0.45–0.67 mag for ≥ 52 days
in 2017, [notes](docs/followup/1211746751082986880.md)) and WDJ064634.62−710751.69 (5266565932888683904; 1.35 mag from
November 2016 to August 2017). Both were already published by [CraigVG/wd-fading-gaia-dr4](https://github.com/CraigVG/wd-fading-gaia-dr4)
on 2026-12-05, three days after the data release, so they are independent confirmations, not new findings.

### Dark companions: no new black holes; neutron-star candidates confirm published ones

[`src/dark_companions.py`](src/dark_companions.py) and [`src/bh_vet.py`](src/bh_vet.py) compute the mass of an unseen
companion for all 4.3 million astrometric orbits in DR4. The 25 black holes DPAC named are reproduced to within 1% (median).
Outside DPAC's black-hole table, 629 orbits need a companion heavier than 3 M☉. All but three could hide ordinary stars,
and those three have poorly measured orbits. **We find no black hole that DPAC missed.**

**Neutron-star range (1.4–3 M☉): no new objects, but an independent confirmation.**
- **Result:** 11,214 good-quality orbits need a companion above 1.4 M☉, and 61 of them pass the luminous-companion test.
  14 of these 61 have periods of 86–95 d (a quarter year): 23% of the candidates against 0.3% of all orbits, so this is a
  scanning artefact. Keeping periods above 200 d leaves [16 candidates](docs/ns_candidates.csv): K and M dwarfs
  (M_G 5–11) with companions of 1.6–3.1 M☉ (16% lower bound 1.41–2.2 M☉) in orbits of 1.2–4.7 years. Two of the 16 are flagged.
- **Already published:** all 16 are in the GAMS triage catalogue of DR4 orbits
  ([Shahaf et al., arXiv:2612.15890](https://arxiv.org/abs/2612.15890), queried through its TAP service on 2026-12-15).
  The 13 that have a primary mass there are classed as dark companions with the same masses as ours.
  Five of the 16 are also in the community list [gaia-dr4-dark-remnants](https://github.com/thedavidwilson/gaia-dr4-dark-remnants).
- **Validation:** 20 of the 21 neutron-star candidates of [El-Badry et al. 2024](https://arxiv.org/abs/2405.00089)
  (from DR3 plus radial-velocity follow-up) are in the DR4 orbit table. We recover their periods, and their masses within 2% (median).
  None of them is among our 16: their stars are bright and Sun-like, where our conservative test cannot exclude a hidden pair of stars.
- **Caveat:** each candidate needs radial-velocity follow-up. A close pair of massive white dwarfs is the main alternative to a neutron star.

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
