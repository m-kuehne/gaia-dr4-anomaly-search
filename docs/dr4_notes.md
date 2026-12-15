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
### Parallax fit (`src/parallax_fit.py`, geocentric, t0,par = 2458012.0)
- ASAS-SN V + Gaia G: χ² 838 → 259 with annual parallax (Δχ² = 579 for 2 extra parameters; χ²/dof = 259/308).
  Result: t0 = 2458012.85, u0 = ±0.126, tE = 48.6 d, πE = (N −0.149, E −0.546), |πE| = 0.566. fs: V 0.95, G 1.00.
- ASAS-SN V alone gives Δχ² = 291 and the same πE,E (−0.57). Dropping single Gaia points leaves it stable (Δχ² 507–585).
- Caveat: systematics in ground data at the start or end of the observing season can mimic parallax. ATLAS/ZTF-era data would help (ZTF only started in 2018).

### Astrometric microlensing (`src/astrometry_fit.py`, DR4 golden-sample epoch astrometry)
- 59 transits and 517 AL CCD centroids. Per-CCD error with a 0.1 mas floor gives χ²/dof = 0.62 for the 5-parameter fit, so the errors are if anything overestimated.
- Shift model with direction fixed by the photometric πE and only θE free:
  **θE = 0.683 ± 0.111 mas (6.1σ), Δχ² = 37.7 for 1 parameter** (u0 < 0; u0 > 0 gives 0.656, Δχ² 34.8).
- **Independent direction check:** with the trajectory direction free, the astrometry alone picks the axis 70°/250°, while the photometric πE axis is 75°/255°.
- Robustness: leave-one-transit-out θE ranges 0.65–0.72. Without the magnified epochs (BJD 2457950–2458030), θE = 0.75 ± 0.17 with Δχ² 19.6, so this is not a brightness-dependent centroid bias.
  The signal is carried by epochs months before and after the peak (as 1/u), as expected.
- **Lens:** M = θE / (κ πE) ≈ **0.15 Msun**, π_rel = 0.39 mas, π_L ≈ 0.70 mas → **D_L ≈ 1.4 kpc**, μ_rel = θE/tE ≈ 5.1 mas/yr.
  This is consistent with fs ≈ 1: an M dwarf of ~0.15 Msun at 1.4 kpc has V ≈ 25.
- Not yet propagated: a joint photometry + astrometry fit with full error budget (πE uncertainty, error floor choice).
- Skipped for now: the epoch XP/RVS spectra test, which adds little after the achromatic BP/RP check.

### Literature status
- Not in arXiv:2611.24561 (Wicker et al., A&A accepted; 56 Gaia-alert events with PSPL+parallax whose mass is "verifiable in DR4").
  Their sample is alert-based only and does not cover non-alerted events. Their best cases have similar parameters (e.g. Gaia19bcm: tE 32 d, |πE| 0.53).
- Related methods: arXiv:2611.40017 (photometry-constrained astrometric microlensing fits in DR4 simulations); arXiv:2609.10705 (predictions).

## Candidate directions
1. Bright (G < 15) strongly variable sources with no class or high `prob_other`.
   Cluster them on summary statistics and fetch light curves of the outliers.
2. Long-timescale oddballs (dippers, slow fades, outbursts): select on skewness, Abbe value and trimmed range.
3. Cross-match the leftovers with TESS, ZTF and WISE.
4. Later: astrometric wobble (high RUWE) without an NSS solution, using epoch astrometry.

## Review round 2 (2026-12-13, 80 slices downloaded: 49,417 sources, 22,564 new)
- Driver: concatenates `data/chunks`, then rank → VSX → diagnose into `data/round2/`. The 12 round-1 sources are skipped. Top 30 new sources (RUWE < 1.4, no specific VSX type) were plotted.
- 9/30 have a best period at the scan-law aliases (~0.083 d), so their periodograms are artefacts.
- **Dominant class: Be stars** (hot, Teff 15–40 kK). They show chromatic outbursts that redden when brighter (disc build-up), or slow fades that get bluer (disc loss).
  Examples: 465121941433605120 (= NSV 849), 2946383750160742400, 511264694938474368, 3033914530822194688. Expected and not novel.
  To do: add a hot-star/Be veto (Teff > 12 kK and reddening when brighter) to the anomaly review.
- Worth a second look:
  - **184254444894167680**: a red giant (Teff 4590, log g 2.0, G 14.6) with two dips: ~0.25 mag (~BJD 2457300) and ~0.6 mag (~2457800). It gets **redder when fainter**. Dust obscuration (disc occultation or a mild R CrB-like event)? To do: check ASAS-SN.
  - **1816846624497017856**: a hot star (bp_rp −0.07) with a single ~0.33 mag, ~60 d brightening in 2023 and slight reddening (+0.07). Most likely Be; a blended microlensing event is not excluded.
- Conclusion: generic anomaly ranking finds mostly known physics. A dedicated microlensing filter would be more efficient (single symmetric achromatic bump, flat baseline).

## Internal referee review (2026-12-13), `docs/review/2026-12-13_internal_referee_report.md`
- Verdict: the event is likely real and the parallax is likely real. θE and the mass are plausible but not proven (about 4–5σ depending on the noise model; was quoted as 6.1σ).
- Verified correct:
  - AL projection and parallax-factor convention (checked against the ephemeris).
  - Geocentric parallax formalism.
  - Achromaticity.
  - Signal timing: Δχ² at most 4.4 when the template's t0 is moved elsewhere.
  - Not a magnitude-dependent bias (θE 0.70 without the magnified transits).
  - Gaia G alone confirms the parallax (Δχ² ≈ 48).
- **Fixed:** the β sign in `astrometry_fit.u_vec` mirrored the trajectory. Rerun: θE = 0.659 ± 0.108 mas, Δχ² = 37.4, M = 0.143 M☉, D_L = 1.48 kpc.
  `parallax_fit.py` uses the same β form. That is harmless for photometry (it is equivalent to flipping the sign of u0), but it should be made consistent in a joint fit.
- Open:
  1. Transit-level noise (χ² 108.7/54 for 5 parameters) and same-day correlation → calibrate with 20–50 comparison stars (G 13.5–14.5, within 1°).
  2. A position step at t0 fits as well as lensing (Δχ² 28.4) → look for a common ~0.3 mas jump near 2017.7 in the comparison stars; run injection–recovery tests.
  3. πE,N is poorly constrained; test xallarap.
  4. Joint MCMC.
  5. Gaia alerts CSV, ATLAS, ADS, `vari_epoch_flags`.

### Comparison-star calibration (`src/comparison_astrometry.py`, 2026-12-13)
- Neighbours: the 2 row groups of the target's golden-sample file (region 0102). 6,839 sources; 4,400 with G 12.5–15.5 and ≥ 40 transits; 3,489 well-behaved (5-parameter transit χ²/dof < 3).
- Transit-level noise (CCDs combined, raw formal errors): median χ²/dof 1.17. Calibrated independent excess s_ex = 0.023 mas; same-day shared error s_day = 0.006 mas.
  So the referee's pessimistic noise models (0.03–0.05 mas same-day) are not supported.
- Target, calibrated GLS: θE = 0.655 ± 0.098 mas (6.7σ, Δχ² = 45.1). The 5-parameter χ² is 84.4/54, so the target has excess scatter that the lens term removes.
- Neighbours with the same template: z = θE/σ has mean −0.04 and std 1.12 (slightly wider than a Gaussian). 0/3,489 reach |z| ≥ 6.7. Scaling by the std 1.12 gives about 6σ.
- Step at BJD 2458013: neighbour mean E +0.001 ± 0.001, N −0.009 ± 0.001 mas; scatter 0.08 mas. The target's step (E +0.32, N +0.09; Δχ² 45.6) is exceeded by 1/3,489. **No common calibration jump.**
  A source-specific step still fits as well as lensing (the shapes are not distinguishable with these data). A permanent step is, however, physically unmotivated for a single star.
- Injection of θE = 0.655 into neighbours: recovered median 0.651 (16–84%: 0.53–0.77), z > 3 in 92%, unbiased.
- Remaining: xallarap, joint MCMC (πE,N), Gaia alerts CSV / ATLAS / ADS, `vari_epoch_flags`.

### Joint fit and xallarap (2026-12-13)
- `src/joint_fit.py`: emcee, 40 walkers × 10,000 steps (burn 3,000, autocorrelation ~160 steps). The 5 astrometric parameters are projected out exactly.
  The astrometric noise is calibrated (s_ex 0.023, s_day 0.006 mas). Source parallax: 0.279 ± 0.018 mas (catalogue plus zero-point allowance).
  - u0−, preferred (χ² 298.6 vs 302.6): θE = 0.654 (68%: 0.554–0.751), |πE| = 0.577 (0.537–0.620), PA 256°.
    **M = 0.139 M☉ (68%: 0.116–0.163; 95%: 0.094–0.188), D_L = 1.53 kpc (1.39–1.69)**, μ_rel ≈ 5.0 mas/yr. θE detection mean/std = 6.6.
  - u0+: same mass, 0.136.
  - The first run had stuck walkers (initialisation too tight), which showed up as a spike in the θE histogram. Fixed with a wider initialisation; all 40 walkers are kept.
- `src/xallarap_test.py`: circular source orbit, 5 parameters, periods 10–3000 d. Kepler gives the companion mass for M1 = 1.2 M☉. The predicted source wobble is checked against the AL data.
  - P < 35 d: Δχ² ≥ +280 vs. parallax.
  - 35–145 d: Δχ² +33 to +285, needs a 2–10 M☉ dark companion, and the wobble is disfavoured (Δχ² +11 to +300).
  - ≥ 160 d: photometric χ² equal to parallax (−3 for 3 extra parameters), but the companion would be 17 to > 1000 M☉ and the wobble of 0.5–18 mas is excluded (Δχ² > 900).
  - → Xallarap is excluded; annual parallax stands.

### Dedicated GPU lensing search (`src/lens_search.py`), started 2026-12-13 21:14
- Streams 4 columns of EpochPhotometry (about 20% of 7.2 TB) with 16 parallel reads at ~19 MB/s. The ETA for all 33,470 files is ~2.8 days. Order: increasing |b|.
- G < 19.5, ≥ 30 epochs. Prefilter: ≥ 3 epochs > 4σ above the median (MAD-based excess scatter), < 40% of epochs.
  Then a GPU PSPL grid (16 tE × 8 u0 × 9 t0 offsets), a 125-model refinement grid and 300 Adam steps. Fluxes are solved linearly.
- Candidate criteria:
  - Δχ² > 300 and χ²/χ²_flat < 0.1;
  - robust baseline χ²_ν < 3;
  - ≥ 4 magnified epochs, with ≥ 1 on each side of t0;
  - 0.05 < fs < 1.3 and 5 < tE < 1500 d.
  All fits with Δχ² > 50 are saved (data/search/fits), so the criteria can be retuned without downloading again.
- Validation: 170329679884731008 is recovered (Δχ² 1.7×10⁶, t0 2458014.8, tE 73 d G-only), the only candidate in its file.
- Progress: data/logs/status.log and data/logs/STATUS.md.

### Novelty check against the Gaia DR4 microlensing catalogue (2026-12-13)
- Wyrzykowski et al. 2026 (arXiv:2612.04044): "Gaia DR4. Microlensing events from all over the sky with photometry, astrometry, and lens masses". 1,360 events (482 new), 192 with lens masses. Their ancillary CSVs are in data/ext/dr4ml.
- **170329679884731008 is not in it**, neither by source_id nor by position. The nearest event is 20° away.
  Only 10 catalogued events lie at 120° < l < 240°, all fainter than G 15. Ours (G 14.0) would be the brightest anticentre event.
- ADS full-text search for the source_id and for J040025.77+323527.4: 0 hits. Gaia17ajg, cited by the referee, is a bulge event (17:57:50 −31:33:18), unrelated.
  The Gaia alerts server (gsaweb.ast.cam.ac.uk) is unreachable; the alert-based sample of arXiv:2611.24561 and TNS were checked earlier.

### Search triage (`src/triage.py`, runs automatically every 300 searched files with --watch)
- Known-event references: the Gaia DR4 catalogue above (by source_id), OGLE-IV EWS 2014–2019 (11,284 events, 2″), and VSX for known variables.
- Artefact flags:
  - signal in < 2 separate Gaia visits;
  - epoch clusters (Poisson p < 1e-3 in a ~7° cell);
  - more than 5% baseline outliers;
  - RUWE > 1.4.
- Colour test (relative): the G-band lensing shape must explain ≥ 80% of the variance in BP and in RP, and fs_BP/fs_RP > 0.7. An absolute χ² cut failed for bright stars.
- First run (1,500 files): 301 candidates.
  - 197 artefacts and 12 known: 10 in the Gaia DR4 catalogue (recovered: a good sign) and 2 OGLE.
  - Of the remaining 75, 5 pass the colour test, including 170329679884731008, which ranks #1.
  - New, notable:
    - **5313602357441637888** (G 12.0, l 272.5 b −0.5): smooth symmetric 0.15 mag, ~300 d, achromatic, flat 5-yr baseline.
    - **465934854183202560** (G 12.9, l 134.4 b 1.3): 0.1 mag, ~1 yr.
  - Both are long events, so possible heavy lenses. Being bright, they are also astrometric candidates.

### Follow-up of the first search candidates (2026-12-13)
Tools:
- `src/candidate_followup.py`: Gaia + ASAS-SN overview.
- `src/candidate_fit.py`: PSPL ± parallax fit to Gaia G + ASAS-SN V/g, with per-band blending.
- `src/candidate_astrometry.py`: Gaia epoch-astrometry lens test with a free lens direction, calibrated on all stars in the same Golden-sample row group.
- Verdicts are in `docs/followup/verdicts.csv`; the triage drops rejected candidates.

| Gaia DR4 | G | Verdict | Why |
|---|---|---|---|
| 5313602357441637888 | 12.0 | rejected | ASAS-SN confirms the 2017–18 hump, but it is a plateau with ~0.05 mag flicker. The PSPL fit needs fs > 1, and Gaia's in-event χ²/n is 12. Astrometry is noisy (χ²/dof 11); the lens template Δχ² 185 is typical of equally noisy neighbours (48% reach it). Likely a Be-type outburst. |
| 465934854183202560 | 12.9 | rejected | ASAS-SN confirms it, but the slow rise and abrupt drop are not fitted even with parallax (fs pinned at 1). No astrometric shift: θE = 0.02 ± 0.03 mas, while the fit (tE 140 d, πE 0.53) implies θE ≳ 1 mas for any stellar lens. |
| 5941145526631953280 | 13.5 | rejected | Gaia sees only a fading tail. ASAS-SN g varies by 0.25 mag over the years. |
| 4097551529423348864 | 11.2 | rejected | The 2016 hump is confirmed by ASAS-SN V, but repeats in 2021 in ASAS-SN g. |

**Lesson.** Bright, low-amplitude (≤ 0.2 mag), long (tE ≳ 100 d) disk candidates are dominated by intrinsic variables. They pass Gaia-only tests, including the colour test. Two automatic checks were added to the triage (`src/asassn_check.py`, G < 15.5): ASAS-SN Sky Patrol V3 2012–2026,
- `asassn_repeat`: an out-of-window brightening ≥ 50% of the Gaia amplitude and ≥ 5× the bin noise;
- `asassn_variable`: baseline scatter > 0.03 mag and > 30% of the amplitude.

Validation:
- Not flagged: the confirmed 2017 event and the bright DR4-catalogue events.
- Flagged: 9 of the remaining candidates at 2,030 files.
- An in-event χ² shape test was tried and dropped. It is informational only (`ev_chi2nu`): real events with parallax score up to 28 (our own event 22).

### More triage checks (2026-12-14)
- **G-only flag** (`g_only` in `src/triage.py`). In transits where G is > 0.3 mag above its median and BP/RP were measured in the same transit, the BP/RP brightening must reach ≥ 25% of G's.
  - Validation: all 25 known lensing events among the candidates have a ratio of 0.8–9, and the confirmed 2017 event has 1.0.
  - At 2,400 files it removes 49 candidates, including the former #2 (3470435627886095232, b = +32°: G +1.2 mag, BP/RP flat).
- **Follow-up of the faint top candidates** (verdicts in `docs/followup/verdicts.csv`): none survive.
  - The best is 5313169665247569920 (G 19, smooth 0.5 mag 2016 hump). It is asymmetric (fast rise, ~500 d decline); PSPL+parallax χ²/n 5.5. Doubtful.
- `src/wake_on_candidates.py` polls the triage every 10 min. It exits when an unreviewed, non-colour-inconsistent candidate appears (≥ 3 visits, colour-consistent, or G < 16), or when the search stalls or finishes.

### One pass, many analyses (2026-12-14)
The download is the bottleneck, so every analysis now runs on the same streamed data. Only the interesting parts are kept: the project uses 2.2 GB, and about 6 GB is expected at the end.

**In the stream** (`src/lens_search.py` → `src/oddity.py`, ~1 s CPU per file versus ~60 s download):
1. The lensing fit, as before.
2. A **non-lens pool**: single, large (> 1 mag), well-sampled brightenings on a flat baseline that are not lens-shaped. Their G light curves go to `data/search/lc_nonlens/`.
3. **Oddity statistics** for every kept star: skewness, von Neumann η, robust amplitudes up/down, and counts of 4σ deviant epochs. Only extremes are stored (~0.6%, ~22 kB per file) in `data/search/odd/`.
4. A **dimming detector**: G light curves of dimming events go to `data/search/lc_dim/`.

The first 5,686 files were searched before items 2–4 existed:
- `python src/lens_search.py --odd-only` re-streams them for items 3–4 after the main run (`done_odd.txt`).
- `src/nonlens_backfill.py` fetched the 300 largest pool brightenings from them.

**Analysis** (`src/nonlens.py`, run after each triage pass):
- **Shape features:** amplitude, episodes, rise/decline, plateau, ongoing, colour change at peak and in the late decline.
- **Rare-type rules:** FUor-like, merger-like, high-latitude burst, periodic bumps, big outburst.
- **Validation:** the rules found ASASSN-17el (WZ Sge dwarf-nova superoutburst) and PGIR20dwf (EXor) without being told. The first high-latitude "unknown" was SN 2018hom (SN Ic-BL, z = 0.036), so outbursts far from the plane must also be checked against TNS.
- **Dimming review:** a real dip must be contiguous (≥ 60% of the epochs in the dip window faint, ≥ 2 visits), ≥ 0.5 mag, ≥ 30 d, on a flat baseline. Dips in neighbouring stars (same ~1.8° cell) on the same dates are rejected as systematics; all strong dips in the first files were of that kind.
- `src/wake_on_candidates.py` also wakes on new non-lens flags and deep dimmings.

**New lensing candidates:** 5863499080621244928 (G 14.7, 0.3 mag 2017–18 hump) is rejected: the star is variable outside the event (ASAS-SN g bumps 2020–26), RUWE 1.58. It is the same kind of star as 5313602357441637888.

**Dimming review, first round (2026-12-14):** all 9 deep dimmings found so far were artefacts or known objects, so the review now also requires:
- **No duplicate transits:** two G values recorded for the same instant (Δt < 0.01 d) are excluded from the extremes. The spurious twin is typically several magnitudes faint and has no BP/RP.
- **BP/RP confirmation:** ≥ 3 dim G epochs must also be fainter in BP or RP by ≥ 25% of the G drop. A dip seen only in G comes from truncated windows or a blend.
- **Sustained dip:** ≥ 3 separate Gaia visits inside the dip, and a flat baseline outside it (robust scatter < 0.06 mag). This rejects slow variables, e.g. a quasar with PQSO 1.0.
- **No bright neighbour:** no star ≥ 2 mag brighter within 4″. One case had a G 15.0 star 0.85″ away.

Bright stars (G < 11) can show saturation dips; ASAS-SN rejected one at G 9.6.

### KMTNet event lists (2026-12-14)
- Triage now also matches the KMTNet 2016–2025 event lists (24,747 events, `listpage.dat` per year; data/ext/kmt). This caught 4042317292285530624 = KMT-2019-BLG-2322, which the alert-only page (1,368 of 3,303 events in 2019) had missed.
- The new events stay new: 4143806609213044608 (2018) has no KMT or OGLE event within 2.7°, 4090666220147659392 (2015) none within 48′ (KMT lists start in 2016), 170329679884731008 is far outside the bulge.

### New event 4052231068882375296 (2026-12-14)
- Bulge (l 4.69, b −5.58), G 16.0, RA 274.532210, Dec −27.621146. Gaia: achromatic +0.9 mag at BJD 2457880.6 (2017-05-14), rising from +0.23 at 2457866; tE ~10 d.
- ASAS-SN V (star 65342905, blended with a G 16.3 star 6″ away) confirms it: +0.4 mag from 2457873 to 2457891, peak 2457879; PSPL t0 2457879.0, tE ~5 d, Δχ² 102. No repeat in 912 g nights 2018–2026.
- Not in the Gaia DR4 microlensing catalogue, OGLE EWS (nearest event 593″), KMTNet 2016–2025 or TNS. Short and faint, so no mass.

### Stage A, black holes (2026-12-14)
- `src/dark_companions.py`: dark-companion mass from a0, parallax, period and the DPAC primary mass (nss_masses, matched by source_id) for 4.34M orbital solutions. Parallaxes are corrected by +0.058 mas (median `tentative_parallax_bias` of DPAC's BH table); without it masses come out ~25% high.
- Validation: the 25 named DPAC black holes in the orbit table come out at a median 1.01× DPAC's m2 (0.96–1.19).
- Outside DPAC's BH table, 629 orbits have m2 (16% lower bound) > 3 M☉.
- `src/bh_vet.py` luminous-companion test (an inner pair of two main-sequence stars of m2_lo/2 must be ≥ 2× brighter than the whole system after the maximum ApXp extinction): all 25 named BHs pass (margins 1.5–13.7 mag); of the 629, 626 could hide stars and the 3 that pass are OrbitalPoorlyConstrained with a0 S/N 1–5. **No new black hole in the DR4 orbit catalogue**: DPAC's table appears complete for massive dark companions.
- Next: the neutron-star range (11,214 good-quality orbits with m2_lo > 1.4 M☉).

### Neutron-star range (2026-12-15)
- **Input:** `src/bh_fetch.py` fetched GaiaSource and ApXp for all 11,214 good orbits with m2_lo > 1.4 M☉. `bh_vet` then finds 61 dark and good orbits.
- **Period artefact:** the dark candidates pile up at 70–78 d and 86–95 d (quarter-year alias). 23% of the dark candidates sit at 86–95 d, against 0.3% of all orbits. Cut: P > 200 d leaves 16, written to `docs/ns_candidates.csv`.
- **Validation against El-Badry et al. 2024 (arXiv:2405.00089), 21 NS candidates:**
  - 20 have DR4 orbits. Periods match, and m2 comes out at a median 0.98× their RV-based masses.
  - 5 of them have m2_lo > 1.4, and all 5 are "could_be_stars" in our test: Sun-like primaries with M_G about 4, where an inner pair of 0.7–0.95 M☉ dwarfs could hide.
  - The test is decisive only for faint (K/M) primaries. None of our 16 is in their 21 or their rejected list (Appendix A).
- **Flags:**
  - 5504913429290801280: GoF 7.9.
  - 3985781052856829440: M_G 13.2 with BP-RP 0.73 and logg 1.1 do not fit together, so the primary mass is unreliable.
  - 3214320405835578240: no DPAC m1.
- **Open:** radial velocities and SIMBAD/VizieR checks (CDS down). Compare with DPAC DR4 papers, which may have their own NS list.
- **Cross-match (same day):**
  - All 16 are in the GAMS catalogue (arXiv:2612.15890; TAP https://tap.gams-triage.org/tap, table gams_dr4.catalog_default; result in data/search/bh/gams_match.csv). The 13 with m1 have p_tr ≤ 0.021, i.e. class III (dark), with q_min·m1 = 1.57–3.08 M☉, which agrees with our m2. The 3 without m1 are in the catalogue as status no_m1.
  - 5 are also in thedavidwilson/gaia-dr4-dark-remnants: 3529448096281322368, 900892175138865280, 2820326936759269760, 3953192181044704896 (Gold) and 3985781052856829440 (Silver; WD primary, SDSS J1039+1739).
  - Conclusion: the NS range gives no new discovery, only an independent confirmation.

### Catalogue checks (2026-12-15)
- **Working mirrors:** CDS is still down. The Harvard mirrors work: SIMBAD TAP at https://simbad.cfa.harvard.edu/simbad/sim-tap/sync and VizieR asu-tsv at https://vizier.cfa.harvard.edu/viz-bin/asu-tsv. Gaia Alerts (gsaweb) is still unreachable.
- **4090666220147659392 is KNOWN:** OGLE GVS event BLG656.21.70501 (Mroz+2020, J/ApJS/249/16; t0 2457110.6, tE 92-99 d). It was removed from the README table. The lesson: the OGLE EWS lists do not cover the GVS plane fields, so we also check J/ApJS/249/16 for plane events.
- **All other open findings:** no SIMBAD object within 10" (only the white dwarf's catalogue entries). No match within 5" in VSX, Gaia DR3 vari classes, ATLAS, ZTF or ASAS-SN variable catalogues, or OGLE dwarf novae.
- **Marton+2019 YSO classifier:** 443453449168206464 has P(YSO) 0.17, so not a clear YSO. 5522127482121195264 has P(YSO) 0.985.
- **WD 1211746751082986880:** CatWISE W1 17.87, W2 17.53; G-W1 1.55 is roughly photospheric, so no significant IR excess.

## Download volume (2026-12-15)
- The 4 G-band columns we read are 43.5 MB of a ~223 MB EpochPhotometry file (19%). fsspec's default readahead cache with 16 MB blocks fetched ~100-140 MB per file instead (measured 97 MB/file on the network, 138 MB in a single-file test), so the first 22,800 files cost ~2.5-3 TB of downloads instead of ~1 TB.
- Fix: open bulk files with `cache_type="none"` (exact byte-range requests) and `pre_buffer=True`. Single-file test: 43.5 MB in 5 requests. Processing speed is unchanged (~870 files/h); the GPU, not the network, is the bottleneck.
