# Can an observed absence distinguish a period from half that period?

**Development study, 15 December 2026.** In [round seven](../../round-seven/physical/README.md), the fitted period *P* and the shorter period *P*/2 predicted all 121 later ground transit times equally well. We have now measured what happened **between** predicted transits on those same six known systems. Later TESS observations favored *P* on five. We withheld judgment on one because its earlier depth calibration was too uncertain.

At the fitted period we observed 216 transit-like dips. Halfway between, TESS covered 215 windows well enough to test for a repeat of comparable depth. All 215 were quiet. **This result tests the equal-depth alias.** A shallower signal, an eclipsing binary, a second planet or another source inside the aperture could remain. No new object or change to the live detector follows.

[Acquisition](data.py) · [Forecast and photometry](forecast.py) · [Experiment](study.py) · [Results](summary.json)

## What the telescope could see

We fitted 235 early [ExoClock](https://doi.org/10.17605/OSF.IO/WPJTN) observations and calibrated depth and duration with one earlier [TESS two-minute light curve](https://archive.stsci.edu/missions-and-data/tess/) per system. We tested 20 later light curves across 11 sectors. For each star, its first test observation followed training by at least 278 days and the end of its complete ground sequence by at least 11 days. Model fitting used only early observations. These stars had already been selected for dense timing coverage. This is a retrospective check on previously studied systems.

| Prediction in later TESS observations | Expected windows | Calibration held | Inadequate coverage | Dip | Quiet |
|---|---:|---:|---:|---:|---:|
| Even cycles of *P* | 160 | 8 | 47 | 105 | 0 |
| Odd cycles of *P* | 165 | 7 | 47 | 111 | 0 |
| Extra cycles required by *P*/2 | 326 | 14 | 97 | 0 | 215 |
| Quarter- and three-quarter-period controls | 650 | 29 | 200 | 0 | 421 |

A clock with period 2*P* misses either the odd or the even cycles. Both sets showed repeated dips. For the comparison we require at least three dips of each parity, no quiet nominal transit and no dip at either quarter phase. With these checks met, three or more quiet half-cycle windows with zero dips favor *P*. Three or more dips there with zero quiet windows favor *P*/2. Other cases stay unresolved. Each system has one vote. Repeated windows share stars, instruments and timing fits.

## Attempts to break the result

* Removing the transit centers made all 310 nominal windows on the five calibrated stars count as gaps. This includes the 94 already lacking coverage. None provided evidence of absence.
* Adding the calibrated transit shape at every extra half-cycle prediction made all 215 covered windows show dips. All five systems then favored *P*/2. The injected profile matches the detector and preserves the observed error bars. This checks the decision logic under favorable assumptions.
* Adding **one quarter** of that depth left 209 of 215 quiet and six uncertain. Here “quiet” specifically means that the fitted dip is safely smaller than half the reference depth. A veto based on this test could miss smaller companions.
* Repeating calibration and testing with uncorrected aperture flux (SAP) reproduced the main counts obtained with corrected flux (PDCSAP). Both series come from the same photons. Doubling the predicted timing uncertainty left 184 nominal dips and 32 uncertain windows. Four systems still favored *P*.
* An independent calculation used the earlier ground cycle numbers and the median direct SAP flux within 21 minutes of each forecast. The reference was the average of flank medians 100–175 minutes on either side. We required ≥17 central cadences and ≥27 per flank and used the median early depth on each star. This different coverage check found 213 of 213 nominal windows deeper than half the early depth and zero of 215 extra windows that deep on the same five systems.

## What was fixed before each forecast

The input controls reproduce the previous [ground timing list](../../round-seven/physical/archive.py). Merging measurements within six hours of each retained time independently recovered the same list without using a catalogue period. For each star, the clock fit receives the first two thirds of the distinct observed events, rounded down. It tries integer cycle counts across their span for periods of 0.5–10 days. Each trial rounds the intermediate counts, rejects duplicates and removes common integer factors. This chooses a representative of the timing aliases. It leaves the half-period hypothesis open. Weighted least squares fits the origin and period, adding a minute in quadrature to each reported timing error. We require residuals within 0.1 period and separation from the next admissible cycle map by more than 25 times the larger of one and the reduced chi-square.

For a possibly fractional cycle *n*, the predicted variance is

```text
[1, n] C [1, n]ᵀ + jitter²
```

Here *C* is the formal origin-period covariance inflated by at least unity using reduced chi-square. Jitter is the larger of one minute and the scaled median absolute deviation of early residuals. This assumes a linear ephemeris. Timing variations can invalidate it.

For depth calibration, fit the same early samples at durations from 40 minutes to the smaller of four hours and 0.1 period, in four-minute steps. Minimize the median excess chi-square relative to each event's best duration. The reference depth *D* is the median measured depth. Its event scatter and the off-phase noise floor must each be less than *D*/6. The floor uses the larger of the scaled scatter and the absolute median at quarter phases.

For each later prediction, fit a local straight baseline and a trapezoid with 15% ingress and egress averaged over a two-minute cadence. The depth is relative to the fitted continuum at the trial center. We check nine fixed time offsets spanning ±3 predicted timing errors. Hold if that range extends over a quarter duration from center. Require ≥85% of the central cadences and ≥65% on each flank between 0.7 and 1.4 durations at every offset. Count predictions inside each sector's time span, including internal gaps. We assign no evidence to intervals between sectors.

The margin is three times the quadrature sum of early depth scatter and the largest of formal measurement uncertainty, a correlated-noise estimate and the early off-phase floor. The correlated estimate uses leverage-adjusted regression residuals and overlapping ten-cadence blocks, keeping temporal gaps. At every offset the depth plus or minus this margin must lie fully inside either (0.5*D*, 1.5*D*) for a dip or (−0.5*D*, 0.5*D*) for quiet. Otherwise the result is uncertain. These are exploratory tolerances without a calibrated false-alarm probability.

## Reproduction

Use the [scientific Python environment](../../round-four/README.md) with the original private archive roots from rounds five through seven and this study's 26 light curves and 69 compressed manifests. The following runs offline from this directory.

```sh
set -o pipefail
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
python -BI study.py "$FIVE" "$SIX" "$SEVEN" "$EIGHT/windows/raw" | cmp - summary.json
```

To acquire the products in a separate private directory, add `--fetch`. The [MAST bulk lists](https://archive.stsci.edu/tess/bulk_downloads.html) are parsed as text. We use each host's first listed product in sectors 14–26, 40–41 and 47–60 combined, then every listed product in 70–109. The result binds the snapshot by SHA-256. A different archive revision stops the comparison. We check original FITS bytes including header and padding, target identity, sky separation, cadence and [barycentric time conventions](https://archive.stsci.edu/files/live/sites/mast/files/home/missions-and-data/active-missions/tess/_documents/EXP-TESS-ARC-ICD-TM-0014-Rev-F.pdf). Only finite quality-zero samples with positive reported errors enter. The original observations and identities remain private.

During development we tightened coverage from the nominal center to every trial offset and evaluated the continuum at each shifted center. Two quarter-phase windows moved to the gap category. Main period and half-period counts stayed unchanged. Numerical integration independently checked the exposure profile, and dense covariance calculations verified the block-based errors. A future decision rule needs fresh systems, shallower signals and independent truth.
