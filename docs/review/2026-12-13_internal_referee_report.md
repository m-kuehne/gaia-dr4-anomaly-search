# Referee report: Gaia DR4 170329679884731008, a candidate 2017 microlensing event with astrometric lens mass

**Verdict.** The microlensing event is likely real. The annual parallax is likely real. The astrometric θE, and therefore the lens mass, is plausible but not yet proven: it is about 3.5 to 5σ, depending on a noise model that has not been calibrated, not a solid 6σ. I found no fatal error. One sign-convention bug is minor and moves θE by about 4%.

_Internal review by an independent AI agent (Claude), run before any expert contact. Scratch analysis scripts were not kept in the repository. The `u_vec` sign fix it recommends has been applied in `src/astrometry_fit.py`._

## What I checked and found correct
1. **AL projection and units.** I recomputed the parallax factors from the JPL ephemeris for every transit. The stored `parallax_factor_al` matches Pα*·sinψ + Pδ·cosψ, with `scan_pos_angle` in degrees, to an rms of 0.004. The swapped convention gives an rms of 0.65. So the code's AL model `Δα* sinψ + Δδ cosψ + ϖ f_AL` is correct. The 5-parameter fit returns ϖ = 0.280 ± 0.018 mas, against 0.279 in the catalogue. The time conversion (ns TCB since J2010 → JD) is correct.
   - Note: swapping sin and cos leaves the 5-parameter χ² unchanged, because it only relabels α and δ. Only the ephemeris check settles the convention.
2. **Photometric parallax formalism.** The code uses δτ = πE·Δs, with Δs = the Earth→Sun vector projected on the sky in (N, E) components, after subtracting its value and its linear trend at t0,par. That is the correct geocentric (Gould 2004) form.
   - The sign convention for δβ does not matter for the photometry, because both signs of u0 are searched; the two fits give χ² of 259.4 and 259.5.
   - The u0 ± degeneracy is handled.
3. **Parallax robustness (re-fitted).** Format: Δχ² for parallax vs. no parallax, then πE = (N, E).

   | Data / error treatment | N | Δχ² | πE (N, E) |
   |---|---|---|---|
   | Author's setup | 317 | 579 | (−0.15 ± 0.10, −0.55 ± 0.05) |
   | V error floor 0.05 mag | 317 | 368 | (−0.17, −0.55) |
   | Nightly bins, floor 0.04 mag | 157 | 286 | (−0.17, −0.55) |
   | Strict quality == 0 | 207 | 447 | (−0.18, −0.55) |
   | ASAS-SN V only, nightly bins, floor 0.03 mag | 89 | 91 | (−0.09 ± 0.36, −0.57 ± 0.10) |
   | **Gaia G only** | 68 | 187 (floor 0.005 mag); 48 (floor 0.01 mag) | (−0.24, −0.62) |

   The Gaia-only fit is the most important new result. Gaia cannot have ASAS-SN season-edge systematics, and on its own it gives the same πE.
   - The asymmetry shows up in the Gaia wings. At −215 d the star is 0.026 mag brighter than baseline, and at +140 d only 0.008 mag brighter. Without parallax the Gaia residuals are +7σ at BJD 2457962 and −6σ at 2458152.
   - Conclusion: the parallax signal is not caused by underestimated ASAS-SN errors or season-edge effects. Its Δχ² is inflated by a factor of about 2 to 6, depending on the error floor, but it stays highly significant in every variant.
   - The fs < 1 bound has no effect: freeing it gives fs_G = 1.01 and the same πE.
4. **Event nature.** ΔG = 2.18 and ΔV = 2.21 agree. BP−RP stays the same within 0.01 mag. Gaia and ASAS-SN agree at the same epochs, so the event is achromatic. It is a smooth PSPL-shaped light curve with χ²/dof ≈ 0.84, and the baseline is flat for 15 years.
   - Finite-source effects are negligible: the source radius is about 12 R☉, so θ* ≈ 17 µas and ρ ≈ 0.026, against u0 = 0.126.
   - The alternatives are strongly excluded:
     - giant flare or outburst, symbiotic star, nova: these would change colour;
     - R CrB-type behaviour: RCBs fade rather than brighten (the DR4 classifier's "rcb" label has p = 0.05);
     - eclipses: an eclipse dims the star rather than brightening it;
     - artefact or neighbour blend: the same event appears in two independent instruments, including Gaia's 0.06″ windows.
5. **Astrometric signal is specific to the event time.**
   - I slid the same lensing template to 161 trial values of t0 at least 150 d away from the real one. Δχ² at those times is at most 4.4 (95th percentile 3.9), versus 28.2 at the real t0, both under the conservative noise model. The only higher values (≤ 12) come from t0 shifted 150–180 d, where the template still overlaps the real signal.
   - The sign of the shift is physically right. With the photometric πE axis, θE comes out positive, and the post-minus-pre displacement points toward position angle 75° (east), as lensing predicts.
   - The best-fit axis from the astrometry alone agrees with the photometric axis to about 10°, which is within both uncertainties.
6. **No magnitude-dependent centroid bias at the claimed level.** Dropping the magnified transits from 2017 Jul–Oct (G 13.6 → 11.85, one of them gated) leaves θE = 0.70 ± 0.18 (Δχ² 14.7, conservative noise). The transits that carry the most signal, at BJD 2457799 and 2458152–8390, are at baseline brightness.
7. **Physical consistency.** Using θE = 0.66 and |πE| = 0.566:
   - M = 0.143 M☉, π_rel = 0.374 mas, D_L ≈ 1.5 kpc for ϖ_S = 0.28 (this depends on the parallax zero-point);
   - μ_geo = 4.96 mas/yr, and μ_hel = 4.2 mas/yr toward PA ≈ 248°. The heliocentric correction is large, because v⊕,⊥ ≈ 2.4 AU/yr at t0.
   - The implied lens proper motion (N −3.1, E −5.1 mas/yr) differs from a co-rotating disk star at 1.5 kpc (N −2.1, E +0.6) by about 41 km/s, within ~1–1.5σ of old-thin-disk kinematics, so mild tension at most. The source's own peculiar velocity is about 20 km/s.
   - Optical depth toward l = 163°, b = −15° is ~10⁻⁸, so one bright A ≈ 8 event in an all-sky G < 15 search is a priori reasonable.

## Issues, ranked by how likely they are to change the conclusion

1. **MAJOR: the astrometric significance depends on an uncalibrated noise model.**
   - The CCD-level χ²/dof of 0.62 does not show that the errors are overestimated. It comes from the 0.1 mas floor being added to every CCD. With the raw CCD errors, the within-transit χ²/dof is 0.92, so the raw errors are fine *within* a transit.
   - What matters is noise at the transit level: attitude and calibration errors, which are common to all 8–9 CCDs of a transit. With raw errors, the 5-parameter fit to the 59 transit means gives χ² = 108.7/54 (2.0).
   - Results under different noise models:

     | Noise model | θE (mas) | Δχ² | Significance |
     |---|---|---|---|
     | Raw errors only | 0.66 ± 0.085 | 59.9 | 7.7σ |
     | Transit-level excess noise 0.046 mas, set so the 5-parameter χ²/dof = 1 (assumes no signal; conservative) | 0.66 ± 0.12 | 28.2 | 5.3σ |
     | Plus a same-day correlated term (59 transits fall on only 31 days) of 0.03 mas | 0.65 ± 0.15 | 19.7 | 4.4σ |
     | Same, with 0.05 mas | 0.64 ± 0.18 | 13.1 | 3.6σ |

   - One point in favour of lensing: the lensing model removes almost all of the transit-level excess (χ² 108.7 → 48.8 for 53 dof).
   - Still, "6.1σ" should not be quoted. The honest figure is "≈ 4–5σ, conditional on the DR4 noise model".
   - Needed: the empirical transit-level and same-day AL residual scatter for 20–50 comparison stars with G ≈ 13.5–14.5 and similar colour within ~1°. They see the same scans.
2. **MAJOR: a step function fits as well as lensing, and the signal rests on about 10 transits.**
   - A generic 2-parameter position step at t0 gives Δχ² = 28.4, the same as the 1-parameter lensing template. The step is 0.32 mas E, 0.09 mas N.
   - Dropping 2016–17 leaves Δχ² 9.1. Dropping 2017.5–2018.7 leaves Δχ² 3.0.
   - So the data say "a position change of ~0.3 mas along PA 75° around 2017.7". Its timing, direction and sign match lensing, but its time shape barely discriminates.
   - A calibration discontinuity in the AGIS or DR4 epoch astrometry around that time, or a regional systematic, must be excluded. Do this with the same comparison stars: look for a common step and check the DR4 known-issues page.
   - Also run an injection–recovery test: inject the template into comparison stars to check that θE is recovered without bias, and run the template on them as a false-alarm test.
3. **MAJOR: πE is effectively one-dimensional, and the direction check is weak.**
   - πE,E = −0.55 ± 0.05 is well measured. πE,N is ±0.10 jointly, and ±0.36 from ASAS-SN alone.
   - The Δχ² < 10 valley in the (πE,N, πE,E) grid runs from about (−0.5, −0.5) to (+0.2, −0.6), so |πE| ≈ 0.55–0.75 at 2σ, and the PA spans roughly 230–260°.
   - The astrometric axis agreement (70° vs 75°) is therefore only a ~1-bit sign test plus a ±10–20° axis match, with roughly a 10% chance of agreeing by accident. It supports the result but does not confirm it independently. It should not be presented as such.
   - A source-orbital (xallarap) signal could reproduce the annual-parallax light-curve shape, and it has not been tested. The source is a red giant, where binaries are common. The astrometric πE-axis match argues mildly against xallarap; a free-period xallarap fit should be reported.
4. **MINOR: sign-convention bug in `u_vec` (`src/astrometry_fit.py`).**
   - The code uses δβ = −πE,N Δs_E + πE,E Δs_N together with e⊥ = (−e_E, e_N). With that e⊥, the physically correct choice is δβ = +(πE,N Δs_E − πE,E Δs_N), the sign opposite to the code's.
   - As a result, the code's trajectory is the mirror image of the physical one about the motion axis. The parallax wobble is reflected, and the code's "u0−" is physically "u0+".
   - The overall minus sign (source minus lens, because πE ∥ μ_L − μ_S) is physically correct. The code comment, however, justifies it "empirically" by the sign of θE, which is choosing the sign from the data. That should be replaced by the derivation.
   - Corrected values: θE = 0.659 ± 0.108 mas (Δχ² 37.4) under the author's noise model, against 0.683 ± 0.111 (37.7).
   - Also the photometric code bounds fs ≤ 1; this has no effect here (checked).
5. **MINOR: the mass error budget is incomplete.**
   - Statistical error: M = 0.14 ± ~0.03 M☉. Under the realistic noise models (θE ± 20–27%) and the πE valley, the 2σ range is about 0.09–0.25 M☉.
   - D_L depends on the source parallax zero-point, which shifts it by ~0.02 mas, and on whether ϖ_S comes from the catalogue or from the fit that includes the shift.
   - The joint photometry + astrometry fit is still to do; it should be done with MCMC.
6. **MINOR: "dark lens consistent with fs ≈ 1" is not a test.**
   - fs_V = 0.95–0.96, so blend light of up to ~5% (V ≈ 17.7) is allowed. A 0.15 M☉ M dwarf (V ≈ 25.5 with A_V ~ 1 toward Perseus) is consistent, but so is any lens fainter than V ≈ 18.
   - The mass comes entirely from θE/πE.
   - The ~5% blend allowed in V would slightly dilute the astrometric shift; this is negligible.
7. **MINOR: novelty is not fully verified.**
   - I found no ATel, Gaia alert or ASAS-SN report at 04:00:25.8 +32:35:27. ATel #10677 is a different anticentre event (ASASSN-V J044558.57+081444.6, l = 190°). TCP J05074264+2447555 is also at another position.
   - The Gaia Science Alerts index (`gsaweb.ast.cam.ac.uk/alerts/alerts.csv`) refused my connection, so it must be checked directly.
   - It is odd that a 2.2-mag brightening of a G = 14 star in Sept 2017 was not alerted. A plausible reason is that the peak transit was a single one (no FoV pair) and was gated. Still, confirm this.
   - Also check ATLAS forced photometry (2017 coverage would test the ASAS-SN rise independently), the CBAT/TOCP lists, and DR4 `vari_epoch_flags` for the peak transit.

## Recomputed numbers
- Parallax Δχ² ranges from 91 (V only, nightly bins) to 579; Gaia-only Δχ² is 48–187; πE = (−0.15 ± 0.10, −0.55 ± 0.05).
- θE with the corrected convention is 0.659 ± 0.108 under the author's noise model. Under realistic noise models it is 0.64–0.66, with ±0.12–0.18.
- M ≈ 0.14 M☉, D_L ≈ 1.5 kpc, μ_rel,hel ≈ 4.2 mas/yr at PA 248°.

## Checks needed before contacting experts
1. Measure the transit-level and same-day AL noise empirically from comparison stars. Re-quote the significance with that noise model.
2. Look for a common ~0.3 mas step or residual pattern around 2017.7 in the comparison stars, and run injection–recovery and false-alarm tests on them.
3. Fix the δβ sign convention, replace the empirical sign choice with the derivation, and run a joint photometry + astrometry MCMC: (t0, u0, tE, πE,N, πE,E, θE, fs) plus the 5 astrometric parameters, with the noise from check 1.
4. Run a xallarap fit with free period, and report the πE valley and the 2σ mass range.
5. Complete the novelty checks: the Gaia alerts CSV, ATLAS forced photometry, and an ADS full-text search for the coordinates.
6. Rephrase the claims in the README:
   - "6.1σ" → "~4–5σ, noise-model dependent";
   - "independent direction check" → "consistent axis and sign";
   - "dark lens confirmed" → "lens light not required".
