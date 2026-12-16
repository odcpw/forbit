# 05 · Do alternating dips repeat?

**Eight stars showed the predicted alternating depths on two later TESS
visits. Only one of the eight had a catalogue period near twice our early
clock.** Seven were already listed eclipsing binaries. The eighth was a
planet candidate whose result was sensitive to the timing assumption.
Keep the photometric test as a diagnostic. Do not double periods or veto
planet candidates from this vote.

## What was fixed and when

We reused all 179 targets from the [earlier timing test](../../../round-eleven/timing/README.md).
Their first two sectors supplied the original clock P and the forecast
of how much deeper even-numbered dips would be than odd-numbered dips.
The previously inspected third sector was skipped. We used the same
SPOC target lists as the earlier test and the same 26-minute extraction.

* [First comparison](Protocol.md) · Commit [66a1a20](https://github.com/odcpw/forbit/commit/66a1a20)
  fixed the file plan, forecast and code before later downloads.
* [Persistence](Persistence.md) · After the first vote, commit
  [473b921](https://github.com/odcpw/forbit/commit/473b921) fixed the next
  visit for **all** stars before acquiring it. No clock was refitted.
  An independent least-squares implementation reproduced every recorded
  first-visit gain before scoring the second.

These are new measurements for the comparison on known stars. The same
team handled both steps. Catalogue construction may already incorporate
these exposures. The second test follows inspection of the first. These
are reasons to withhold independent discovery and promotion claims.

## Evidence per star

For a pair with measured depth difference d, compare the prediction a
to zero by the reduction in absolute error. Dividing by |a| gives a
score bounded by ±1. Zero amplitude gives zero. Replacing one pair can
decrease a positive sum by at most its largest score plus one. A robust
win must still be positive after that change. The symmetric criterion
applies to losses. It does not cover a clock error affecting a whole visit.

| Outcome | First later visit | Second later visit |
|---|---:|---:|
| Original enrollment | 179 | 179 |
| File listed | 167 | 157 |
| Visit passed sampling | 166 | 157 |
| Training available and at least three later pairs | 64 | 65 |
| Robust preference for alternating depths | 18 | 10 |
| Robust preference for constant depth | 11 | 21 |
| Undecided with sufficient pairs | 35 | 34 |

The first comparison's 18 positive decisions consisted of 14 eclipsing
binary hosts, three candidate hosts and one known or confirmed planet host.
On the second visit, **eight repeated, four favoured constant depth, five
were undecided and one lacked support**. The other two second-visit positives
had not passed the first test. A missing outcome never counts as a win.

### Same-host controls

Reversal predicts the opposite ordering at the original phase. The shift
control learns another contrast one quarter-period later. Real variability
can make this a nonempty control. Each row compares only the stars usable
for both tests on the relevant visits. A host may support both.

| Required visits and rival | Matched hosts | Primary positive | Rival positive | Smallest net gain after omitting any one sector |
|---|---:|---:|---:|---:|
| First, reversal | 64 | 18 | 4 | +9 |
| First, shifted | 60 | 18 | 7 | +6 |
| Both, reversal | 60 | 8 | 2 | +4 |
| Both, shifted | 54 | 8 | 3 | +3 |

The planned checks found an excess over both comparisons. There is evidence
for a forecastable photometric pattern in this selected sample. One-sector
omission is a sensitivity check. Sectors recur, nearby observations can
share systematics and neither control supplies a population error rate.
The [first report](report.json) includes all group, visit-gap, early
agreement and intervening-event diagnostics. The [persistence report](persistence.json)
keeps the two-visit decisions separate.

## After scoring, does the longer period identify an orbit?

Compare with the frozen [catalogues](../../../round-eleven/timing/README.md)
within 1% in the same target group. Of the eight repeats, one matched 2P,
three matched P and four matched neither, including no P/2 match. These
are comparisons against published periods. They do not identify the source
of the measured light. A signal can be a higher harmonic or a different
object in the aperture.

**Where did the four apparent mismatches go?** After inspecting the
period ratios we widened the lookup to [one through eight catalogue cycles](multiples.json).
For each listed period Q and early clock P we checked |2P/(nQ) − 1| ≤ 0.01.
Among the eight repeating stars, n was one on one star, two on three stars,
five on two stars, six on one star and eight on one star. All eight have
a plausible known-period explanation. The broader check also found a match
on **49 of 60** stars with adequate paired coverage on both visits. The
range was chosen after inspection. A match is common under this generous
lookup and proves neither a specific alias nor a physical identification.
For example, an observing window centered every five true cycles can
reproduce the shape while failing to explain the four events in between.

We repeated the local depth measurements at two-minute cadence with both
ordinary and corrected aperture flux. We required at least 26 baseline
points on each side and the equivalent of 1.5 long bins of template
energy. **Five of eight** retained the positive vote across both visits
in both reductions. These reductions share exposures.

For the sole repeating candidate host we also checked the
[NASA Exoplanet Archive TOI timing and duration](https://exoplanetarchive.ipac.caltech.edu/docs/API_TOI_columns.html).
The recorded disposition was PC. Using the early forecast the median
center was 40.1 minutes early in one visit and 44.2 minutes early in the
other. The early box half-width was 39 minutes. Keeping parity anchored
at the early epoch, the post-result checks gave the same decisions in
both reductions.

| Assumption | First | Second |
|---|---|---|
| Original clock and width | Alternating | Alternating |
| Catalogue clock only | Constant | Alternating |
| Catalogue width only | Undecided | Alternating |
| Catalogue clock and width | Constant | Undecided |

These variants kept the original predicted contrast, so they measure
sensitivity to extraction assumptions. They do not retrain a competing
model. The candidate's apparent repeat is too fragile to interpret as a
new period. The existing disposition stands. See [native-cadence measurements](native.json).

## Reproduce

Public recounts use Python 3.11+, NumPy, SciPy and Astropy. Use this directory.

```sh
python -BI score.py | cmp - report.json
python -BI persist.py | cmp - persistence.json
python -BI context.py
python -BI native.py
```

The [first](votes.json) and [second](follow.json) ledgers contain the
early-sign agreement bit, twice the unsigned forecast in 0.001 ppm units,
and the signed reductions in error in those same doubled units. The
[context labels](catalogue.json) are the multiplier of P at the match.
Object identities, target lists, light curves and clock files stay private.

For an operator replay with original files and the saved TOI row, set
`WORK` to the private directory, `PRIOR` to the prior timing archive and
`ROW` to the retained CSV. Verify the digest of the one-row catalogue
response before using its midpoint, period and duration. The query selected
`tid, toi, tfopwg_disp, pl_orbper, pl_orbpererr1, pl_tranmid, pl_trandurh, pl_trandep, toi_created, rowupdate`
from `toi` by the single candidate host's numeric TIC identifier.

```sh
python -BI observe.py "$WORK" | cmp - votes.json
python -BI persist.py "$WORK" | cmp - follow.json
python -BI native.py "$WORK" "$ROW" | cmp - native.json
python -BI context.py "$PRIOR" | cmp - catalogue.json
python -BI context.py "$PRIOR" --multiples | cmp - multiples.json
```

The acquisition order was `observe.py "$WORK" --freeze "$PRIOR"`, commit
the [first seal](lock.json), `observe.py "$WORK" --fetch`, release votes,
`persist.py "$WORK" --freeze "$PRIOR"`, commit the [next seal](next.json),
then `persist.py "$WORK" --fetch`. Use a new private directory for a
reconstruction. Selection checks that later products are absent from the
earlier reserves. The original commitment and the raw FITS checksums
are required for exact replay.
