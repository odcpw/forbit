# How well can we predict an actual transit?

**19 December 2026.** Measuring individual dips and fitting a straight
line gave roughly one minute of error per star on selected, known
transiting systems. The elaborate noise model has no demonstrated
advantage over simple regression. [Nineteen future event times](sector112.csv)
were published before the start of TESS sector 112. No production
ranking, discovery or confidence claim follows from these results.

## The historical test

[Protocol](Transits.md) · [early predictions](forecasts.json) ·
[held-out measurements](timing.json) · [per-planet errors in minutes](diagnostic.csv)

We enrolled 27 known planets using pre-TESS publications and modern
pointing metadata. The second training visit for WASP-92 b failed
the sampling requirements. WASP-105 b yielded only one acceptable
later measurement. That left 25 hosts with 165 measured dips in 15
distinct test sectors. The median gap from training end to a host's
central test event was 1,129 days. Some apertures can contain other
sources. The measurements are timing references, not independent
confirmation of each event's stellar origin.

The first two columns summarize **hosts**. Calculate each host's median
absolute time error, then the median and 90th percentile across hosts.
The last column counts individual events outside a ±15 minute window.

| Frozen method | Median, min | 90th percentile, min | Misses / 165 |
|---|---:|---:|---:|
| Box fit around a historical period | 18.34 | 78.54 | 91 |
| Refine period only | 8.28 | 21.94 | 25 |
| Refine period and epoch | 8.02 | 21.69 | 23 |
| Fit individual centres with correlated errors | **0.99** | **3.14** | **3** |

All four predeclared historical contrasts passed. The individual fit
beat the joint refinement on 23 hosts and lost on two (one-sided
paired sign p = 0.00000972 under independent fair signs). Against the
box it improved 23 with two fallback ties. Repeated transits are
correlated. Common observing sectors may also correlate different
stars. Against the box, all 15 test sectors contained at least one
improvement and no host loss. The design favours detectable, short
period planets. It says little about faint signals or blind discovery.

WASP-8 b had a single qualifying event in the first visit. HAT-P-37 b
failed the integer-cycle consistency check. Both reverted to the
baseline. For the 23 successful regressions the nominal 90% intervals
covered 159 of 159 measured centres, with median half-width 5.01
minutes. That suggests excess width or dependence. There were no
regression intervals on the fallback cases, which include all three
misses. Reporting these intervals as reliable overall would be misleading.

### What earned the improvement?

Linear ephemerides and centring the reference epoch are established
methods. [Deeg (2015)](https://doi.org/10.1051/0004-6361/201425368)
discusses prediction errors for continuous timing sequences. Our [fit](Transits.md)
retains the intercept–period covariance across separated visits and
allows a common shift per sector.

After opening the historical results we also fit [ordinary and
inverse-variance least squares](diagnostic.py) to the same event
centres, with the same fallbacks. Their medians were 0.97 and 0.90
minutes. That places the benefit in timing the events directly.
These retrospective comparisons cannot select a winner. The two
[simple models](straight.json) are now fixed for descriptive comparison
on future visits. They do not change the four original predictions.

### One aperture deserves caution

All three misses came from HAT-P-37 b. The four sector 82 timings
spanned 78.43 minutes in residual phase at the historical period.
[Published work](https://doi.org/10.3847/1538-3881/ac416d) reports
binary contamination. A [later workshop poster](https://nexsci.ipac.caltech.edu/workshop/2025/posters/Poster_RachelHuchmala_113.pdf)
names a nearby variable and quotes about 0.47 day.

We [checked the flux](interference.py) after scoring. A narrow search
near twice the frequency implied by 0.45–0.49 day gave weak, inconsistent
peaks. A wider 0.2–11 cycles/day search found a strong 0.21774-day
modulation in all three sectors. Twice that period is about 0.43548
day. We cannot resolve the discrepancy or localize the signal to a
specific star from this test.

As a diagnostic, subtracting a six-harmonic fit at twice the measured
photometric period in each visit gave nine centre estimates in sector
82 with a [6.37 minute phase range](interference.json). That changes
the reference measurements themselves. The original four and all
misses stay in the primary score. Pixel localization and an independent
aperture are needed before attributing these dips to the planet.

## Two detector tests

The [combined method](Combined.md) and [activity model](Competition.md)
shared a fresh 4,096-system simulation, with one review per group of
four. Correct means the right injected target and period.
[See all comparisons and gates](combined.json).

| Ranking and timing | Correct / 1,024 | Faint correct | Controls reviewed |
|---|---:|---:|---:|
| Previous selective ranking | 395 | 31 | 411 |
| Physical ranking | 424 | 56 | 391 |
| Physical ranking with period refinement | 464 | 61 | 391 |
| Expanded bank with refinement | 502 | 55 | 395 |
| Revised smooth-activity model | 441 | 51 | 381 |
| Same revision with binary term removed | 406 | 42 | 396 |

Expansion with refinement gained 78 correct reviews against the
physical ranking but reviewed four more controls and recovered one
fewer faint target. The revised activity term gained 17, below the
required 32, with five fewer faint recoveries. Both failed. Removing
binary evidence cost 35 correct reviews in this draw, consistent with
its value in the [previous study](../physical/). The omission was
a diagnostic.

## Can a confidence score transfer to Kepler alone?

We lacked a second large sample with both telescopes. The
[transfer study](Reliability.md) used fresh injections on 4,096
previously screened Kepler backgrounds disjoint from the earlier
joint archive. Two sparse inputs made two groups incomplete. Another
91 were empty. The physical score recovered 357 correct decisions
versus 322 with the Kepler ranking on 931 filled reviews.

The frozen probability map improved the Brier score from 0.2403 to
0.2082. Its weighted absolute calibration gap was 5.83 percentage
points. In the lowest group it predicted 22.3% and observed 13.5%.
Only 13 reviews reached the highest group. [Full uncertainty bounds](reliability.json)
are wide. A better score does not establish accurate probabilities
for discovery. Keep these values out of public confidence displays.

## Verification

[Eligibility and methods](https://github.com/odcpw/forbit/commit/2b7ec28)
preceded the draws. [Transit forecasts](https://github.com/odcpw/forbit/commit/c1d1591)
were pushed before requesting the last visits. [Both injection
predictions](https://github.com/odcpw/forbit/commit/5089e98) were committed
before joining labels. A single operator controlled these steps.
Public hashes establish content and order, without independent custody.
The 3090 reproduced the early clocks, held-out measurements, simulated
results and the Kepler score recount.

From the repository root, use a fresh directory for the 81 public
two-minute products (about 150 MiB). The first two commands below
require no network. Exact numerical hashes can depend on library versions.
The Kepler recount starts with [anonymous forecasts](anonymous.json)
and regenerates all queue choices and labels. It excludes private
roster metadata and cannot verify raw extraction.

```sh
set -eo pipefail
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
z=research/forward
python -BI "$z/reliability.py" recount
python -BI "$z/combine.py" recount --workers 4 | diff - "$z/combined.json"
work=$(mktemp -d)
python -BI "$z/transits.py" forecast "$work" --download | diff - "$z/forecasts.json"
python -BI "$z/transits.py" test "$work" --download | diff - "$z/timing.json"
python -BI "$z/diagnostic.py" --freeze "$work" | diff - "$z/straight.json"
python -BI "$z/diagnostic.py" | diff - "$z/diagnostic.csv"
python -BI "$z/interference.py" "$work" | diff - "$z/interference.json"
```

The optional [weekly follow-up](Transits.md#prospective-panel)
is a separate user timer. Its terminal summary compares new measurements
against the original forecasts and records the two simpler fits separately.
There is no automatic promotion.
