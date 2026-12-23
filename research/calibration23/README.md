# How much information could a new visit add?

A peak from a search over many periods needs a different check from a prediction made **before** opening a new observation. We keep the full search and all acceptance rules unchanged. This study tests the mathematics of one possible additional check. It cannot promote a target.

## Why the current controls run out of resolution

The station uses one maximum per control host and the most conservative tail among inversion, block resampling and scrambling, within the same search grid and cohort. With `m` controls in the smallest group, its best possible empirical tail is at least `1/(m+1)`. Let `N` be the total stars screened and `H_N` the harmonic sum through N. The current Benjamini–Yekutieli cutoff at rank i is `0.05 i/(N H_N)`.

For the December 23 audit snapshot of 163,787 stars and 800 scores the smallest feasible control counts were 41,220,407 at the strictest rank and 51,525 even at rank 800. The latter is optimistic since it would require enough simultaneous crossings. A larger sample of control hosts improves resolution. Duplicating noise draws on the same few hosts can exaggerate the information gained. See [the held-out calibration audit](../synthesis/Calibration.md).

`python -B station/calibration_plan.py` reads the current station database. It also checks how many reviewed clocks have enough well-timed future slots in their saved forecast window, using the existing timing precision and separation criteria. This is an **upper bound**. A clock slot is only an opportunity to observe the target. A visit can need multiple cycles, daylight or gaps can erase coverage and several slots may share noise. The count with zero exceedances uses the matching period, limited resolution and at least 100 controls in each surrogate family. It ignores the other holds and confers no eligibility.

## A fixed number of independent visits

Freeze one host and clock, the detector and its parameters, the full screened family size and every reserved observation before examining follow-up flux. Use the [matched phase comparison](../reserve23/Protocol.md) with one forecast and equally spaced controls. The number of phase slots K is capped at eight and restricted by the duration. Each block contributes **one** rank. A group of exposures sharing instrumental effects belongs together. A source with unaccounted aliases, a nearby binary, a phase-dependent observing window or persistent stellar variability can violate the assumptions below.

A larger score means a deeper dip. The rank R counts the scores at least as high as the forecast, so ties are conservative. A missing visit or a nonpositive forecast takes rank K. For B blocks the statistic is the sum of `R−1`. Under exchangeability of phase labels within each block conditional on the frozen selection and past blocks, each rank is uniform or worse. Therefore an upper bound on the null probability of a sum no larger than s is the sum of coefficients through degree s in

```
(1 + x + ... + x^(K−1))^B / K^B
```

[The scorer](ranks.py) computes the numerator and denominator with integers. It also removes the best block and repeats the calculation with B−1. The remaining sum is the largest among all one-block deletions. Its tail bounds the result for any fixed, possibly unknown subset of B−1 valid blocks. This check cannot repair common bias affecting several visits.

At the first-rank reference threshold of 2.426 × 10⁻⁸, ten perfect eight-phase blocks give 1/8⁹ after dropping the best. Even one second place makes that bound 10/8⁹ and exceeds the threshold. Two-phase blocks need at least 27 visits. If instead all visits repeat a single latent uniform phase rank, the chance of ten first places is **1/8**. A long run of apparent wins can therefore be spurious. [Exact scenarios](sensitivity.json) are analytic examples, not survey performance.

## Replay

From the repository root run

```sh
python -BI research/calibration23/sensitivity.py | cmp - research/calibration23/sensitivity.json
python -BI research/calibration23/ranks.py single research/reserve23/results.json
```

The second command recounts one held-out visit per known host when that file is available. No evidence is pooled across stars and no survey tail is reported. Validate the original checksums with the reserve study before interpretation.

For a future fixed-horizon experiment, run `ranks.py seal plan.json` and retain its digest independently before fetching any test data. The JSON plan contains a stable string `host`, integer `stars`, `period_days`, `duration_hours`, `forecast_sha256`, `detector_sha256` and `blocks`. The last is an ordered list of 10–128 nonempty lists of unique archive product IDs. Include every selection choice in the plan or the hashed forecast and detector. Do not revise the horizon or restart a failed test.

Run `ranks.py score plan.json DIGEST batch.json` once the whole series is complete. The batch provides `seal`, the two matching software and forecast digests, and ordered `rows`. Each row has `host`, `products`, `source_sha256` for each product in order, `pairs` (number of common cycles, at least two for a usable visit), and `scores` with the forecast first. Use `scores: []` for a missing block. Identity, digest reuse, order, completeness and score geometry are checked. The scorer accepts derived measurements. An independent replay must still verify the raw products, actual timing, score extraction, source separation and absence of shared exposures or prior access.

The reference threshold is a sizing calculation. Repeated analyses, competing clocks or cherry-picking among procedures would require their own error allocation. Before any operational proposal, test untouched known positives, binaries, off-target eclipses, shared drift and blank fields at the same review budget. Current calibrated holds, the prospective tests and human review remain in force.
