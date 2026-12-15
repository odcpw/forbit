# What can six ground timing series tell us?

**Development only, 15 December 2026.** On six known planet systems, a clock fitted to early ground transits predicted all 121 later measured times to within ten minutes. **A clock running twice as fast did just as well.** Positive transit times alone leave this ambiguity. Observations at the extra predicted transits, adequate phase coverage and independent measurements of the source of lost light can help resolve it. No new object, independently adjudicated case or production change is claimed.

## Real ground observations

[Archive replay](archive.py) · [Aggregate counts](coverage.json)

We used only direct ground entries marked `exoclock` from the [ExoClock IV release](https://doi.org/10.17605/OSF.IO/WPJTN), excluding duplicate observation IDs. We required explicit BJD-TDB reference solutions from the [NASA Planetary Systems table](https://exoplanetarchive.ipac.caltech.edu/docs/API_TD_columns.html) using [the previous timing checks](../../round-six/physical/bridge.py). We excluded prior fields, reserved TICs and the broad Kepler footprint, required more than 35° absolute ecliptic latitude and more than six arcminutes from known positions and other selected hosts. We used periods of at least one day and at least 12 observed cycles. The six most densely covered systems were frozen as development controls. Their private positions belong in future exclusions.

We used the median published period rounded to 0.0001 day for cycle numbering and retained the earliest measurement per cycle. We fitted an epoch and period by weighted least squares on the first two thirds of cycles per system, rounded down, with a one-minute uncertainty floor added in quadrature. For each later **observed event**, compare the measured time with the nearest predicted transit, also trying half and double the fitted period at the same epoch.

| Training cycles | Later cycles | Within 10 min at P | At P/2 | At 2P |
|---:|---:|---:|---:|---:|
| 235 | 121 | 121 | 121 | 59 |

The median absolute error at P was 1.630 minutes and the 90th percentile was 4.585 minutes. These are pooled timings on six targets. An unobserved epoch carries no negative evidence. Coverage selection used the full timetable and catalogue periods may have incorporated the same measurements. This is a retrospective exercise on well-observed systems. It neither estimates discovery precision nor measures blind generalization.

## Joint source and orbital hypotheses

[Model](joint.py) · [Synthetic experiment](development.py) · [Diagnostic results](demo.json)

Following the model-comparison approach of [Díaz et al.](https://doi.org/10.1093/mnras/stu601), the model sums four restricted physical explanations over half, nominal and double period. The source can be the target or one catalogued neighbor. Its companion can be a planet or a low-mass star. For each explanation we average three fixed mass–radius pairs and four impact parameters with equal weights. Three-node Gaussian quadrature in both epoch and period propagates a common independent clock prior. All channels share the same source and clock.

* The [circular transit geometry](https://arxiv.org/abs/1001.2010) predicts first-to-last and full-contact durations from mass, radius, period and inclination. An opaque disk crossing a uniform star gives a mid-event depth scaled by that star's share of total flux. Duration errors come from separate photometry.
* The [difference images](https://arxiv.org/abs/1303.0052) must be calibrated to total out-of-event flux with known point response and independent pixel errors. We propagate position and proper motion through each plate rotation. One linearized sky error is shared across rolls. Each roll also has its own translation and flux-scale errors. Gaussian marginalization uses the full low-rank covariance, retaining its determinant. This model expects mid-event snapshots. An averaged pipeline image requires its own temporal response.
* Each velocity instrument measures the target. The companion mass and inclination predict the target's velocity amplitude. A neighbor event leaves the target's orbital term zero. We project out a weighted offset and linear drift for each instrument. The ground likelihood uses timing residuals at the nearest predicted cycle, conditional on targeted observing windows. Inputs must have independent provenance and consistent clocks. Missing data contribute no likelihood and trigger holds.

The diagnostic holds for unresolved stars, deficient timing or duration coverage, insufficient rotation, weak velocity phase support under the [date-deletion check](../../round-six/physical/README.md), or a leading family and period with less than 95% joint model weight. It also holds if the best grid point has a channel cost above d + 6√(2d), where d counts data values after removing velocity trends. These are exploratory thresholds. Conditional model weights depend on the grid and prior. They are uncalibrated for the sky. The model omits eccentricity, grazing events, secondary light, limb darkening, activity, coexisting companions, unresolved sources and many instrumental failure modes.

| Synthetic scenarios | Leading family and period correct | Held | Correct and unheld | Incorrect and unheld |
|---|---:|---:|---:|---:|
| 96 within the grid | 88 | 49 | 47 | 0 |
| 96 perturbed | 80 | 62 | 34 | 0 |

The generator projects displaced images directly. Perturbations change mass by 3.5%, radius by 2.5%, impact parameter by 0.025 and response width by 2%. Giving the target-planet explanation 70% prior weight, versus 25% initially, changed the leading family in three regular and one perturbed scene. The simulator and scorer share assumptions. Zero unheld errors here supplies no survey error bound.

## Borrowing an actual observing schedule

Exactly one previously linked reference had ground timing support, a unique matching Gaia anchor, two rotated sector windows and usable velocity sampling together. We borrowed the published clock, velocity dates, relative plate angles and observed cycle numbers for four further synthetic alternatives. The target binary cleared the checks. The target planet was held for uncertain astrometry. Both neighbor cases were held as ambiguous, including one with an incorrect leading family. No real velocity amplitudes or image pixels were fitted. The velocity table specifies BJD without a confirmed time scale and the ground times may have contributed to published reference solutions.

## Reproduction

Use the [scientific Python environment](../../round-four/README.md) with single-threaded numerical libraries. In this directory the first command works on a public checkout. The second requires the original private round-five and round-six archives, a frozen station snapshot at `$SEVEN/history.json` and the six stored positions at `$SEVEN/physical/spent.json`.

```sh
python -BI development.py | cmp - demo.json
python -BI archive.py "$FIVE" "$SIX" "$SEVEN/physical" | cmp - coverage.json
```

The initial private acquisition used `--freeze` with an existing empty output directory. It refuses to overwrite the positions. The chronological replay used real observed times. All joint classifications used synthetic measurements. The [registered physical trial](../../round-four/physical/plan.json) remains blocked until new independently adjudicated cases and sufficient power are available.
