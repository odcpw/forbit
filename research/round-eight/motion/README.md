# Can the third night expose a false link?

**Development only, 15 December 2026.** A third visit helped separate simulated crossing orbits when the relevant pixels existed. Only **one** of 14 new Pan-STARRS fields supported three usable visits. That leaves no basis for a general recovery claim or deployment.

## What survived

We requested 152 images covering 42 disjoint dates. We received 137. Sixty failed the finite-pixel requirement and two failed timing checks. Eleven fields lacked an early visit and another two lacked the last visit. Within the remaining field the first two nights were four days apart and the third night followed one day later.

We searched 739,891 supported paths out of 970,218 proposed. Of 16 ordinary bright injections, all 16 passed on the first two nights. Only **one** had coverage for both forecasts on the third night. The orbital prediction recovered it and rejected the corresponding impostor. The line rejected both. The other 15 pairs were untestable. Seven faint injections triggered early alerts and none had a testable forecast. Neither unchanged cell triggered an early alert.

### Separate experiment conditional on coverage

After seeing the sparse coverage, we ran a second development experiment. For each of the existing two cells we generated 256 additional paired trajectories. We required valid pixels for both injected paths at all nine measurements and took the first eight eligible pairs per cell, or fewer if necessary. We used only binary masks for this placement. Of 512 draws, 52 qualified and ten entered. The orbital search, threshold and prediction rule stayed unchanged.

| Case | Planted | First two nights accepted | Both forecasts observable after acceptance | Orbit accepted | Line accepted |
|---|---:|---:|---:|---:|---:|
| Bright | 10 | 10 | 10 | 9 | 0 |
| Faint | 10 | 4 | 4 | 1 | 0 |
| Crossing impostor | 10 | 10 | 10 | 0 | 0 |
| Absent on night three | 10 | 10 | 10 | 0 | 0 |

Across the ten bright positives the average maximum third-night error was 0.356 arcseconds for the orbit and 2.068 for the line. All nine accepted bright orbit paths and the one faint acceptance also passed the positional test. The straight line rejected every impostor at the cost of losing every testable positive.

These repeated draws share one image sequence. Conditioning on visibility can select easy or unusual cases. Keep both experiments out of validation. The clear next step is to measure detector coverage across many independent three-night fields before allocating a fresh test sample.

## Design and limitations

[Acquisition](gather.py) drew 128 proposals over the same declination range as [round seven](../../round-seven/motion/README.md), uniform in solid angle. The ecliptic cut is |latitude| ≥12°. We required more than 2° from previous pointings and other proposals, including the station snapshot, format checks and both prior PS1 proposal lists. This is a smaller buffer than in round seven. We excluded dates from previous motion observations and prior PS1 attempts. An independent Astropy check confirmed these exclusions and the latitude cut even at shifted cutout centers.

Use three distinct dates with successive gaps up to nine days and a total span up to 16 days. Rank them by total days plus 1.25 times the second gap divided by the first gap, subtracting 1.5 per night with four listed visits. Take the lowest scores first, allowing neither shared dates nor repeated fields. We froze this selection before fetching the [single-exposure PS1 warps](https://outerspace.stsci.edu/spaces/PANSTARRS/pages/298812337/PS1%2BWarp%2BImages). Each 896-pixel cutout is centered on the prediction of one nominal prograde orbit at 40 AU. This keeps appreciable motion inside the image. Catalogue overlap does not guarantee [usable sky coverage](https://outerspace.stsci.edu/spaces/PANSTARRS/pages/298812251/PS1%2BImage%2BCutout%2BService).

[Linkage](linkage.py) uses [the existing FITS and image cuts](../../round-seven/motion/reduction.py), including three usable epochs spanning at least 30 minutes per night. We check astrometry at 36 separate projection points per frame to 0.001 pixel. Filtering, normalization and subtraction of stationary light run separately within each night. A usable aperture requires all three samples clear of bad pixels by at least 18 pixels. This can attenuate slow sources. The train stage has no access to residuals, noise estimates or coverage from the third visit.

1. Use a training anchor halfway between the first and last of six measurements. Generate [circular orbit templates](../../round-seven/motion/orbits.py) across 35–46 AU with velocity tilts ±0.35 radians. If the training span is D days (minimum one), use 1 + floor(28D) evenly spaced inverse distances and 1 + floor(13D) tilts. Use training masks to choose up to two search cells at least 48 arcseconds apart. Search a 9 × 9 grid in each, at 0.5-arcsecond spacing.
2. Clip each standardized pixel response to ±6. The night score is the sum over three visits divided by √3. Select one track maximizing the weaker of the two training scores. Require at least six on both nights. This threshold is an empirical rule. It makes no calibrated significance claim.
3. Extend that one orbit with the same anchor, gravity, observer motion and differential light travel. For the comparator extrapolate the line joining the fitted first and last training positions in the same tangent plane. Neither forecast gets an extra search. Use just its predicted pixel per exposure, with the same threshold on night three. Compare only when both forecasts have complete coverage. A correct recovery also requires agreement within one arcsecond at **all nine** exposure times.

We plant eight orbits per cell with inverse distances sampled between 1/44 and 1/37 per AU, tilt ±0.25 radians, offsets ±2 arcseconds, speed factors 0.97–1.03 and radial factors ±0.04. Faint and bright peak responses of 5 and 8 use the previous Gaussian trail simulation. Neither is a calibrated magnitude. For a hard false link, the source on night one is replaced on nights two and three by a different bound orbit at 85% of its distance. We solve for the impostor's offset so that the tracks cross within 0.001 arcseconds at the middle of night two. This is an adversarial identity switch. Its frequency bears no relation to how often astronomical objects cross. Other controls retain the first two bright nights but omit the third object, or use untouched data throughout.

The [aggregate ledger](summary.json) counts all first-stage alerts. A test requires support at both predicted locations. A comparable case further requires all planted source centers to be observable. Matched cases pair a bright positive and an impostor with comparable tests on both. The error sum accumulates the maximum third-night position error per correctly linked comparable case, rounded to milliarcseconds. Counts, including repeated and masked examples, are descriptive. Do not treat draws on a shared sky as independent evidence.

We cross-checked 400 predicted injection positions on all 14 nominal third-night schedules with a separate DOP853 integrator and more light-time iterations. The maximum discrepancy was below one microarcsecond under the same force and observer assumptions. In the first usable field we also zeroed all third-night residuals and confirmed the same ordinary training decision digest. Neither check addresses model error on real objects.

## Reproduction

Use the [scientific Python environment](../../round-four/README.md) and the three original private motion directories. Replay reads their earlier metadata, exposure receipts and newly acquired images offline.

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
python -BI linkage.py --base "$FIVE/motion" --earlier "$SEVEN/motion" --root "$EIGHT/motion" | cmp - summary.json
```

For another development sample, place a new station snapshot from the [read-only helper](../../round-five/motion/history.py) in an empty private folder as `recent.json`. With the prior two private archives, use `gather.py` with the same arguments and `--fetch`. The random seed, selected fields and receipts stay with the operator. For any future blind trial expand prior exclusions to include this study, including failed attempts. A new random sample alone cannot establish independence.
