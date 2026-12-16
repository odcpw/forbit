# 05 · Can the measured velocities recover an orbital clock?

**Two previously studied stars passed this check. Neither resolves an
earlier disagreement.** We used the two velocities from each Gaia visit
to estimate the period without providing an eclipse period. Both stable
fits agreed with the prior Kepler period to 0.1%. A control also found
that the search could miss an exact circular signal on sparse visits.
Stop this estimator as a source of independent reference labels.

## What qualified

The [design](Protocol.md) appeared in `e933f42` before scoring. The
[forecast digest](lock.json) in `39f729c` preceded comparison to the
Kepler periods. Both files were under the same operator's control.
The 437 Kepler stars, the original disagreements and some individual
velocities were already known. This is retrospective development work.

* The prior three-arcsecond match table contained 21 Gaia counterparts
  with double-line records. Two failed association requirements, four
  lacked measured motion and one carried a pair flag. These exclusions
  are sequential. A unique match in that table does not rule out blends.
* Fourteen hosts supplied 211 usable paired-velocity transits in 195
  visit groups. Only **one** of 15 earlier disagreements had eligible
  data. That case failed stability and the held prediction comparison.
  The other 14 disagreements lack a test here.
* Six of the 14 initial broad searches agreed with Kepler. Eight chose
  other frequencies, including zero at exactly half or twice the prior
  period within tolerance. Eleven agreed between search ranges. Only two
  kept their periods when each third of the visit groups was omitted.
  Those same two beat both aliases and a constant prediction. This
  comparison does not add new observations to Gaia's own orbital fits.

| Eligible star by number of visit groups | Held separation MAE | At half period | At twice period | Constant | Midpoint MAE | Constant midpoint |
|---|---:|---:|---:|---:|---:|---:|
| Stable, 20 groups | 6.03 | 36.14 | 32.65 | 32.44 | 1.22 | 1.56 |
| Stable, 19 groups | 6.48 | 39.56 | 40.42 | 39.07 | 4.14 | 11.18 |
| Eligible dispute, 14 groups | 211.89 | 98.18 | 166.78 | 44.27 | 136.32 | 21.21 |
| Median across all 14 stars | 47.40 | 36.03 | 38.13 | 29.38 | 11.65 | 11.47 |

Errors are in km/s, averaged within each visit group then equally across
groups. Each fold fits a period on its own training visits. The half and
double alternatives use that fold's estimate. They may differ across folds.
The signed midpoint beating a constant on five stars is a check on these
same spectra, with no extra independent votes.

## Why this can work and why it failed

For a circular orbit write the two velocities as γ + K₁ cos θ and
γ − K₂ cos θ, with θ = 2πt/P + φ. The squared separation is
(K₁ + K₂)²(1 + cos 2θ)/2. It repeats at twice the orbital frequency,
regardless of which component is assigned first. The signed midpoint is
γ + (K₁ − K₂) cos θ/2. It loses its modulation at equal amplitudes.

The [search](scan.py) fits a free offset, cosine and sine to the squared
separation. It refines only the strongest sampled peak in each frequency
band. This permits more flexible shapes than the exact circular relation.
Negative squared predictions are clipped at zero before scoring. Squaring
amplifies the effect of noisy separations. We used equal group weights,
with no uncertainty or covariance correction. The archive selects
double-line transits. Closely blended phases can be missing.

**Post-result check.** At the actual visit times, [replace both velocities](window.py)
with exact cosines of amplitudes +100 and −50 km/s at the prior Kepler
period and zero phase at the first retained visit. This is one artificial
phase per star. All 14 full windows recovered that clock in both bands.
Only **31 of 42** broad searches on the reduced training windows did,
with nine stars passing all three. For all 11 misses, a direct fit at
the injected frequency produced a smaller residual than the selected
peak. This proves a search failure on those artificial cases, without
identifying the cause of any particular real mismatch. The 42 overlapping
fits are dependent. These results motivate testing multiple competing
peaks on development simulations before any independent orbital trial.
The original real-data decisions remain fixed.

**Size of the misses.** After counting those failures, we compared their
[relative residual gaps](window.json). For each missed training window,
subtract the residual sum of squares at the injected period from that at
the selected period, then divide by the sum of squares around the weighted
mean. All three sums use the squared line separation and the same group
weights. The injected fit left at most 10⁻¹² of this baseline power in
each case. None of the 11 gaps was a numerical tie (≤10⁻¹²). Five were
near ties at up to 0.1% of baseline power. Six were larger by that
descriptive convention. The gaps ranged from 0.0143% to 1.357%, with a
median of 0.108%. Even the worst missed alias explained over 98.6% of
the variation in squared separation. These small gaps have no calibrated
meaning in noisy real data. The 0.1% cut describes fit quality and was
chosen separately from the registered period tolerance.

## Data provenance

The starting point is the 15 December Kepler disagreement audit. The
[private extractor](prepare.py) checks its original match and decision
digests, including the three archived ESA non-single-star advisory lists
in the decisions. The input is the [Gaia DR4 public archive](https://www.esa.int/articles/about-us/directorates/science/gaia/gaia-unveils-two-billion-star-map-of-our-galaxy-and-beyond).
We used [double-line epoch measurements](https://gea.esac.esa.int/archive/documentation/GDR4/Data_processing/chap_cu6spe/sec_cu6spe_intro/ssec_cu6spe_epochdataprod.html)
with both velocity validity flags. The solver consumes only relative
observation times and the two velocities. Published orbital periods and
component ordering are unnecessary. An orbit fit in the same release
can reuse these spectra.

On 16 December all 14 cached epoch files matched [ESA's bulk checksums](https://cdn.gea.esac.esa.int/Gaia/gdr4/Spectroscopy/RvsEpochParametersDouble/_MD5SUM.txt).
The three cached lists for excluded combined orbits, swapped components
and spurious constrained RVS fits also matched the [current ESA downloads](https://www.cosmos.esa.int/web/gaia/dr4-known-issues)
byte for byte. Those lists concern catalogue solutions. They cannot
guarantee each epoch velocity is reliable. The SHA-256 digests are in
the forecast record.

This work uses data from the European Space Agency mission [Gaia](https://www.cosmos.esa.int/gaia),
processed by [DPAC](https://www.cosmos.esa.int/web/gaia/dpac/consortium),
funded by national institutions participating in the Gaia Multilateral
Agreement. [Gaia credits](https://www.cosmos.esa.int/web/gaia-users/credits)
and [licence](https://www.cosmos.esa.int/web/gaia-users/license) apply.

## Replay

The public [host decisions](votes.json) include counts, the period match
class, the three-fold stability count and the six errors in table order.
No individual period or identity is needed for the public arithmetic.
Use Python 3.11 or newer from this directory.

```sh
python -BI score.py | cmp - summary.json
```

A custodian can reproduce the velocity fits with Python 3.13, NumPy
2.5.5 and SciPy 1.18.1. Use a new private working directory. The
`prepare.py` step requires DuckDB 2.0.1, the two original audit JSON
files and the 14 Parquet tiles. Skip that step with an existing packet.
Only open `periods.json` for comparison after reproducing the velocity
prediction digest. The window control uses the comparison periods too.

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
python -BI prepare.py "$ARCHIVE" "$PACKET"
python -BI scan.py "$PACKET/lines.json" > "$PACKET/forecast.json"
python -BI score.py "$PACKET/forecast.json" "$PACKET/periods.json" | cmp - votes.json
python -BI window.py "$PACKET" | cmp - window.json
```
