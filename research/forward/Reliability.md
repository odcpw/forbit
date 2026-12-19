# Does the two-band probability map survive loss of the second visit?

This is an intentionally difficult **Kepler-only transfer test**. The station
doesn't have another 4,096 independent Kepler + TESS pairs. Repeating the 640
pairs with different signals would leave the same stars, sampling gaps and
noise in every trial. Here we freeze a separate set of 4,096 measured Kepler
backgrounds and inject one fresh source per host, in 1,024 groups of four.
There is no new TESS photometry, centroid measurement or claim about actual
objects. The station previously screened the backgrounds. Only the injected
signals and their grouping are new.

## Selection and exposure

Use metadata only for enrollment. Require a retained single-link stitched
screen file, either plain or losslessly packed, from a nonpromoted or audit
screen. Exclude the complete 942-host joint archive (including all 640 in the
prior transfer study), every blind or comparison host in the two reservoir
tables, sealed tests, predictions, watchlist, visits and pending confirmations.
Keep stars over one arcminute from every other eligible position and every
excluded position with a known KIC coordinate. This reduces shared apertures
but cannot remove shared detector or field noise. Sort by SHA-256 of
`k-only-19/` followed by the KIC number, take the first 4,096 and group
consecutive rows. Require unique KICs, screen identifiers and input digests.

Freeze this private roster before prediction. Report the size of the pool
before and after isolation, the number of audit rows and how many hosts
already have Kepler measurements in the reservoir. The live inventory can
rotate, so replay uses the saved roster. No substitutions. Check reservations
again, KIC, original byte length, SHA-256 and both FITS checksums. Changed
identities or corrupt data abort. A missing file is recorded as rotated.
Reduce observed Kepler flux through the pinned transit and joint reduction.
Take up to 22 entire seven-day blocks spaced across the baseline exactly as
in the previous transfer study. Fewer than 300 samples, under 365 days of
coverage span or fewer than four quarters count as sparse. Any missing or
sparse member excludes its entire queue for both arms. Report these queues
separately from complete queues with no nominations.

## What gets measured

Use the unchanged [physical injection law](../physical/population.py), with
a distinct seed and domain. The detector receives only the injected series
and the five proposed periods. Its eligibility and period choice are identical
for the baseline K rank and the K-only physical rank. No bank expansion.
Each arm gets one review per filled queue, highest rank first with opaque
host ID breaking ties. The sealed forecast includes both choices and the
physical winner's probability from the unmodified [training map](../physical/Calibration.md).
A hit requires the injected target and a period drifting at most half a
duration in 1,400 days. We count paired replacements, false reviews, wrong
periods and faint recoveries. A real signal in the background does not earn
credit. In one band, injected blends and artifacts can look identical to
targets. The map was trained with extra information unavailable here.

Estimate the conditional probability of a hit per filled review, using the
four frozen training bins. Report count-weighted absolute calibration error,
Brier and log losses, Brier skill and paired loss reductions against the
fixed training prevalence. These probabilities refer to the injected mixture
and selected queue size. They cannot be used as planet probabilities.

For uncertainty, condition on the fixed backgrounds and each queue's realized
bin or abstention. Independent injected draws on disjoint queues still factor
after this queue-local conditioning. Hit probabilities can differ across
queues. For a mean of independent bounded terms with respective range widths
$w_i$, use the two-sided Hoeffding radius

$$r=\frac{\sqrt{\log(2\cdot6/0.05)\sum_i w_i^2/2}}{n}.$$

A union bound covers all four bin rates and both paired gains simultaneously.
For bin hits the width is one and an empty bin gets the full unit interval.
For gain in squared loss, subtracting the two binary losses gives
$2(p_i-c)y_i+c^2-p_i^2$, hence width $2|p_i-c|$ for forecast $p_i$ and
reference $c$. Log-loss gain has width
$|\operatorname{logit}(p_i)-\operatorname{logit}(c)|$. These bounds quantify
injection uncertainty conditional on this archive and realized bins. They
say nothing about transfer to new sky fields. The injected cohort is
descriptive only. **No promotion or refit**, even with positive gains.

## Reproduce under private custody

Run from the project root. Use a private directory and a single numeric
library thread per worker. On the station, stream the JSON roster to the
custodian as `$PRIVATE/reliability-roster.json` with one command.

```sh
.venv/bin/python -BI research/forward/reliability.py roster "$D"
```

Locally, run the following and commit its two seal lines alongside the distinct
combined seed in `research/forward/seals.sha256`.

```sh
.venv/bin/python -BI research/forward/reliability.py prepare "$PRIVATE"
```

With the committed code and seals deployed, pipe the exact 32 seed bytes
followed by the roster JSON to the following station command. Capture stdout
byte-for-byte locally as `$PRIVATE/reliability-forecasts.json`.

```sh
.venv/bin/python -BI research/forward/reliability.py predict "$D" --workers 5
```

Commit that file's SHA-256 as `reliability-forecasts` and the paired synthetic
study's `combined-forecasts` before scoring either. Locally run

```sh
.venv/bin/python -BI research/forward/reliability.py score "$PRIVATE"
```

The station streams the study without writing curves, modifying survey state
or opening prior transit solutions. The scorer needs only the sealed private
files and the frozen code and model. Hashes check identity. The custodian must
keep seeds and labels private through forecast commitment.
