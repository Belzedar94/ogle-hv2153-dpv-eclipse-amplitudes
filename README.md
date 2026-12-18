# HV 2153 loses too much of its long cycle at the two eclipses for a fixed pair of emitters

Private P2, 18 December 2026 UTC | Proposed S · E2 · [PHYS] | F2

**Result for review.** In the known SMC double-periodic binary HV 2153, the sum of the two eclipse-core amplitudes of the long modulation is only **0.710 +/- 0.033** times the out-of-eclipse amplitude in OGLE-IV I. A disjoint OGLE-III I time series gives **0.687 +/- 0.079**. Two fixed emitters that can each be eclipsed at only one conjunction, with constant aspect apart from eclipse, require at least 1. This eliminates a simple luminosity-only explanation even if the two intrinsic long cycles have different phases. The proposed impact is a transferable necessary test and a reference counterexample for interacting binaries. The evidence applies to this observable and model rejection in one system.

[See the HV 2153 profiles](replay/eclipses.png) and [the comparison with 25 other systems](replay/comparison.png). The object, both periods, and the existence of long-cycle changes in eclipsing binaries are established results. This is a physical test of an interacting population relevant to false compact-companion identifications. It does not identify a new dark object, prove a tilted disk, determine a mass-transfer rate or measure the orbital velocities. See [V0.md](V0.md).

## Why a fixed two-source model has a limit

Let X and Y be the long-cycle coefficient vectors of two emitting components outside eclipse. Each has two cosine and sine pairs in the same **linear flux scale**. Their phases, amplitudes and mutual correlation are arbitrary. Constant contaminating light drops out. Write Q = X + Y for the vector averaged over the two quadratures. During the primary eclipse let P = a X + Y, and during the secondary let S = X + b Y. The scalar transmissions a and b are fixed numbers between zero and one. They may include partial coverage. For ab below one,

    Q = [(1 - b) / (1 - ab)] P + [(1 - a) / (1 - ab)] S.

Each weight is between zero and one. If ab equals one the vectors are identical. In either case the triangle inequality gives

    R = (||P|| + ||S||) / ||Q|| >= 1.

The norm here is the square root of the sum of the four squared coefficients, proportional to the RMS of the fitted two-harmonic wave. This also applies to the signed projections p = P.Q / ||Q||^2 and s = S.Q / ||Q||^2, which must obey max(0,p) + max(0,s) >= 1. R uses the components perpendicular to Q as well. A small projected sum caused solely by a phase rotation would not suffice to explain the observed R. The algebra is elementary. The empirical counterexample is the contribution.

The restriction concerns the varying light. For finite windows it assumes constant mean visibility per window, a common linear projection, a fixed shape of each emitter and no change of the projected light with aspect except the specified eclipse. An arbitrary constant flux or a fixed additive orbital baseline is harmless for these harmonic vectors. Aspect-dependent variability, an extended emitter hidden at both phases, additional varying sources, changing coverage, absorption or a spatially nonuniform brightness change can evade the bound. Unequal sampling also matters in practice. The data reject the restricted model, not the general binary interpretation.

## Extraction and numerical results

The identifiers are OGLE-SMC-ECL-05637, OGLE-III SMC-ECL-5637, 2dFS 2780, Gaia DR4 4687452269504145024, TIC 402100057 and ASAS-SN V3 93349061. Adopt 5.6021574 d, 149.97 d, long maximum HJD 2459903.86139 (Mennickent, Table A.1), primary epoch HJD 2460005.0291 (OCVS). The earlier timestamps require adding 2450000 d. The camera series are fitted separately. The published ephemerides already used both campaigns, so this is repetition in separate data with shared periods.

Use I flux relative to the 15th magnitude percentile of each time series. Reject nonfinite or extreme rows and use both reported errors and a 0.008 relative floor. The windows are within 0.05 in phase of either eclipse and 0.09 of either quadrature. Each interval has a local Legendre orbital profile (degree four for OGLE-IV and two for the sparser OGLE-III), fitted simultaneously with the four long coefficients. Iterate the fit with residual dispersion and five-sigma clipping. Average the quadrature coefficient vectors equally. The formal measurement errors quoted below are jackknives, refitting after deleting each observed long-cycle group in turn.

|Statistic|OGLE-IV|OGLE-III|
|---|---:|---:|
|I visits|2345|655|
|Kept in primary / secondary|208 / 254|71 / 56|
|Kept at first / second quadrature|405 / 414|121 / 127|
|Long-cycle groups represented|29|19|
|Primary signed response|0.432 +/- 0.039|0.480 +/- 0.056|
|Secondary signed response|0.137 +/- 0.044|0.106 +/- 0.056|
|Signed sum|0.570 +/- 0.037|0.585 +/- 0.081|
|R including both quadratures of each Fourier term|0.710 +/- 0.033|0.687 +/- 0.079|
|Range of R deleting one group|0.697 to 0.730|0.656 to 0.732|

The mean light in OGLE-IV is still 70.5% and 71.3% of the quadrature mean in the two cores. A common varying screen acting on a fixed orbital waveform plus arbitrary unocculted additive light predicts that the two signed response deficits are proportional to the two mean depths. For mean light fractions f0 and f5 its determinant (1-p)(1-f5) - (1-s)(1-f0) would vanish. It is -0.092 +/- 0.023 and -0.115 +/- 0.022. This separate test assumes a common scalar multiplying the full orbital waveform and any additive light independent of orbital phase.

### Falsifiers and sensitivity

- The ratio is 0.678 / 0.632 with the fundamental alone and 0.753 / 0.731 with three harmonics. Half-widths 0.025 and 0.070 give 0.489 to 0.730 across campaigns. Using phases 0.14 and 0.64 as the reference gives 0.748 / 0.665. Using 0.36 and 0.86 gives 0.760 / 0.696. This limits the influence of a broad trend between quadratures and conjunctions.
- Allowing separate long-wave coefficients across each window, including odd terms sensitive to moving centers, gives 0.656 / 0.772. This uses a tensor product and takes the uniform orbital-window average. It weakens a simple wing-asymmetry explanation. Timing sensitivity, asymmetry and evolving eclipse shapes are still physically possible. The two time halves and two cycle-parity splits in each campaign all give R below 0.86.
- A local check bypasses an exact long ephemeris. Estimate the slow flux from the two quadrature series separately with a compact time kernel. For each core remove the orbital polynomial from the local estimates and actual core flux. Divide the mean of the two core-reference covariances by the covariance of the two references. At 0.08 long periods, the two reference estimates correlate at 0.965 and 0.942 and the signed responses are 0.428 and 0.202. At 0.12 periods they are 0.431 and 0.201. This diagnostic assumes the two references trace the same changing flux with independent errors.
- Gaia resolves an eclipsing source 0.064 arcsec from the OGLE position with RUWE 0.979 and no second DR4 entry within 3 arcsec. The median relative Gaia G fluxes are 0.687 and 0.740 in the two cores, with similar BP and RP depths. TESS sectors 1 and 2 give primary and secondary difference-image centers within 0.02 pixel of each other per sector. The absolute offset in sector 1 is 0.48 pixel. These checks localize the eclipses, without independently resolving the origin of the slow wave. A correlated variable blend remains possible. The R statistic cancels constant blending.
- ASAS-SN g projected onto the OGLE-IV slow template gives +0.0233 +/- 0.0103 mJy in the primary and -0.0085 +/- 0.0096 in the secondary versus +0.0429 and +0.0501 at quadratures. The secondary sine component is substantial. This is directional color context with a large aperture. There is no independent g-band norm rejection. Sparse OGLE V lacks enough HV 2153 primary visits. The two other stars in the color file have noisy or contaminated series. The main test is in I.
- The empirical control places a pair of completely occultable slow components at the boundary, 0.65 Q and 0.35 Q, on the actual timestamps and measured local orbital profiles. It multiplies fitted residuals by one independent random sign per observed long-cycle group, shared across windows. Refitting the same estimator, **0/999** R values were as low as observed, and percentiles 1/50/99 were 0.942/1.004/1.079. Injecting a 40% core amplitude deficit into the first matched realization changed 1.0104 to 0.6066, recovering 0.4037. This is one conditional boundary model, not a population-wide probability, coverage proof or universal calibration.

## Selection and limitations

After a separate Galactic check on ten strong double-periodic candidates, the two Magellanic batches used 16 LMC and ten SMC systems drawn from the 55 curated systems in Mennickent (2026). Exclude uncertain periods marked u. Rank separately by sqrt(minimum usable Q count for the two eclipses times the product of catalog depths) times 10^[-0.17(I-16)]. The replay reconstructs this selection from curated.csv. There are 106,562 OGLE-IV I observations, 5,599 V visits for sensitivity and 11,621 OGLE-III I observations in 21 exact legacy matches. OGLE-IV identified the three strongest signed deficits before opening the older light curves. Both signed and norm results were inspected before choosing the final physical scope. The historical notes in prior/ preserve this sequence. The restriction to HV 2153 and the norm test are exploratory. There is no claim of an independently preregistered p-value.

Five of 26 have R below unity in the newer data as point estimates only. LMC-09173 gives 0.786 +/- 0.058 and 1.189 +/- 0.249. SMC-02049 gives 0.793 +/- 0.103 and 0.833 +/- 0.446. Neither matches the two-campaign precision of HV 2153. Across the 21 matches, Spearman correlation of R is 0.806. The two raw signed projections have no common primary-versus-secondary ordering across all systems. These numbers characterize this selected sample, not the class frequency of violations.

## Reproduction

Copy only input/ and verify_offline.py to an empty working directory. Set OPENBLAS_NUM_THREADS, OMP_NUM_THREADS and MKL_NUM_THREADS to 1, and PYTHONHASHSEED to 0. Use the project Python with `-B -W error::RuntimeWarning verify_offline.py`. The two clean runs, versions, input hashes and output hashes are recorded in COLD_REPLAY.json. The environment also uses pandas 3.1.2 and pyerfa. All measurements and both figures regenerate in replay/. The code uses local archives only. PROVENANCE.json records retrievals. Source and priority details are in V0.md.

The main table is replay/ratios.csv, with p and s projections, total signed sum, positive sum, norm R and cross determinant. Columns with prefix e are long-cycle deletion errors for the three scrutinized systems. Split columns are even, odd, earlier and later groups in order. The main quantities use the measured quadrature vector directly. The initial screening floor of 0.015 only affects weak cases, not the two HV 2153 results. The exploratory V table retains that floor. Tables vectors and tensor give the actual coefficients. In profile.csv the point errors condition on the common reference. Overlapping display bins are correlated. The norm uncertainties use disjoint windows and recompute the reference for each deletion.
