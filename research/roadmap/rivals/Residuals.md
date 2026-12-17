# Three ordinary failures and one real binary

**Post-reveal work, 17 December 2026.** All three failures count in
the decision. These diagnostics explain where a next test could help.
Choosing a remedy with these stars and scoring it again on them would
give an optimistic estimate.

## What supplied the excess?

[The code](diagnosis.py) reruns the previous [linear
decomposition](../lattice/Failures.md) on both ordinary controls.
Hold fixed the submitted period, duration, shape, weights and timing
projection, then split the fitted excess into the original measurements
and the contribution of the simulated short train. A negative
contribution is possible because the contrast subtracts intervening
eclipses. Results below are in ppm for constant-depth controls.
The [full output](diagnosis.json) also includes variable-depth cases.

| Anonymous host | Early background | Early simulated | Late background | Late simulated | Decision |
|---:|---:|---:|---:|---:|---|
| 14 | 1,055 | 6 | 264 | 8 | Survived |
| 185 | 1,945 | 82 | 1,720 | 8 | Alternating depths |
| 216 | 59 | 131 | −15 | 708 | Survived |
| 230 | 1,343 | 23 | 1,303 | 20 | Rival short period |
| 380 | 1,743 | −23 | 1,532 | −278 | Survived |

These are zero-based rows in the [votes](votes.jsonl). The two
successfully held cases also triggered the varying-depth control.
Both were held there as well. On 185 the assigned shorter period was
within 0.02% of half the catalogue period. On 230 both a short rival
and a background oscillation held the variable version.

## Clock error or background?

For the surviving pure cases the assigned shorter period agreed with
the simulated one to within 0.02%. Agreement at that tolerance can
still let individual eclipses drift across the profile.

Let $s$ be the true simulated step, $\hat s$ the fitted step and
$\hat h$ the submitted epoch. Translate the simulated epoch by an
integer number of short steps to the center $h_0$ nearest $\hat h$.
The displacement of the fitted center at short cycle $j$ relative
to the nominal unperturbed train is

$$
\Delta t_j=(\hat h-h_0)+j(\hat s-s).
$$

Replace the selected long period by $ns$ and the epoch by $h_0$,
retaining the selected divisor $n$, profile and duration. Refit both
blocks, including their weights. This uses simulation truth, which
is unavailable in a survey. For variable timing it restores the
linear ephemeris, without correcting the simulated oscillation in
the actual event times.

* **14.** The original observations alone also produced an extra
  call with a shorter period near half the period in the [Kepler
  Eclipsing Binary Catalog](https://keplerebs.villanova.edu/about).
  On the injected series a rival repeated, but its typical effect did
  not meet the materiality criterion. The background correction left
  64% of the early excess and 23% of the late excess. Both blocks
  must fall to 50% or less for that component to qualify. Most excess
  here comes from the original photometry. A catalogue match cannot
  identify the source of each dip.
* **216.** The injection had no timing variation. Alignment drifted
  from +3.5 to −28.7 minutes across the observations. Restoring the
  simulated linear ephemeris changed the late excess from 693 to
  148 ppm. The standardized early and late scores changed from
  2.839 and 4.297 to 3.145 and 1.591. Their equal-weight combination
  fell from 5.046 to about 3.35, below the original 3.5 cutoff. This
  suggests a failure of clock accuracy. It does not establish that
  an estimator using only early observations could fix it.
* **380.** The excess came predominantly from original observations
  and persisted after correcting the nominal clock. The background
  correction retained 61% early and 29% late. Repeating the original
  fit after removing one quarter at a time gave late scores ranging
  from 0.43 to 4.32. Some omissions fall below the 1.25 minimum.

## Why the real extra call stays internal

One historical Kepler binary produced an extra call at three times
its assigned shorter period. The shorter period matched the catalogue.
No independent label in this panel establishes a second source.

Its early standardized excess was 1.263, barely above the required
1.25. The measured early excess of 284 ppm was smaller than the
490 ppm bound on possible timing leakage. The later excess was
1,273 ppm. When omitting one quarter at a time, the early score
ranged from 1.026 to 2.146. The standard joint score passed on the
full series. Its two blocks do not make a compelling independent case.

The omission checks hold the selected clock, shape and divisor fixed
and refit noise, weights and drift within the affected block. They
measure sensitivity to observing coverage. They are not independent
reobservations. No catalogue or diagnostic above changes any vote.
There is no basis here for a new companion claim or specialist contact.
