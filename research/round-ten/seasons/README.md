# How precisely can we schedule the next pair of transits?

**Development replay on the spent [Round 9 TESS archive](../../round-nine/trial/README.md).** Refining the periods with the early photometry alone put both predicted transit centers within five minutes of their planted times on **566 of 1,050 stars**, up from 183. The wider original discovery criterion stayed at 712 correct pairs. The precision improvement is relevant to follow-up scheduling. There is no new detection, blind validation or production change here.

[Southern timing transfer on new stars](Transfer.md)

[Private ledger tool](ledger.py) · [Timing model](orbit.py) · [Study](study.py) · [Anonymous measurements](results.tsv) · [Counts](summary.json)

## What changed

The [previous multi-season study](../../round-nine/multi/README.md) supplied periods and simulated a period error. Here the initial clock comes from the **sealed search** of the first two TESS sectors. The local fit receives the proposed periods, epochs and durations and the observed flux. No planted parameters enter that fit. A private SQLite file stores the proposal, ordered visit hashes, cycle numbers and measured timing likelihood summaries. The next visit uses the earlier fit to center its search windows. The original cycle numbering stays fixed, so the full timing solution can be reconstructed at any previous visit.

The joint search proposed 729 pairs across 1,050 planted backgrounds and 48 more pairs on controls. This study processes all 777 proposals without using either later veto. Each clock needs at least three useful event times for refinement. Unsupported clocks retain the search estimate in the all-host comparison. All 321 stars without a proposed pair count as misses.

| Both periods within 0.1%, both events near day 65 | Original search | Early refit | After adding sector three |
|---|---:|---:|---:|
| Within half the true duration, original rule | 712 | 712 | 712 |
| Within five minutes, exploratory | 183 | 566 | 665 |
| Five-minute gains / losses against original | — | 397 / 14 | 486 / 4 |

The score uses the true events nearest day 65 and permits either assignment of the two clocks. Day 65 lies within the third sector. The early refit makes a forecast. The last column includes measurements around that day, making it retrospective. The five-minute criterion was chosen during development.

Two usable early fits were available on **602 of 729** planted proposals. Adding the third sector increased that to 678. The next comparison holds fixed the original 602 hosts, matches by original period order and counts both clocks per host, including any erroneous proposals. Each timing error compares the predicted conjunction nearest the specified day with the nearest true event.

| Median absolute error on 1,204 clocks | Search | Early refit | Updated |
|---|---:|---:|---:|
| Period, seconds | 24.654 | 3.384 | 1.739 |
| Day 65, minutes | 4.974 | 0.675 | 0.293 |
| Day 120, minutes | 11.437 | 1.598 | 0.702 |

Day 120 is an extrapolation against known synthetic clocks. We have no day-120 observations in this study. A pilot held all later search windows fixed on the initial search estimates. It achieved 666 retrospective five-minute hits and a 1.763-second median updated period error. We chose recentering to accommodate drift in later visits. These results do not establish that recentering improves accuracy.

Among the matched controls, both clocks were measurable early on 14 of 29 primary-only proposals, six of 17 binary proposals and neither of two untouched proposals. After updating, counts were 20, nine and zero. A precise timing estimate can still describe the wrong object or an alias. The model does not promote or clear a candidate.

## Measuring individual events

All offsets are in 26-minute exposures. Convert the visit times and both proposed clocks to these units. Exclude the other train within its half duration plus two exposures. Require the central samples to span the nominal duration with no gap over 1.1 exposures and at least three baseline samples on each side outside the largest candidate profile. Search 101 center offsets from −2.5 to +2.5 and seven durations from 0.65 to 1.55 times the proposed duration, with uniform discrete weights. Integrate the trapezoid with 18% ingress and egress over each exposure. For background on exposure smearing see [Kipping](https://arxiv.org/abs/1004.3741).

Project out a constant and slope from the negative flux and every profile. Denote the projected vectors by $y,x$ and the residual dimension by $n$. Assume Gaussian residuals with unknown scale $s$, prior $p(s)\propto 1/s$ and a positive half-normal transit depth with scale $32s$. Write $k=1/32^2$, $v=x^\top x+k$ and $z=x^\top y/\sqrt{v y^\top y}$. Completing the square in depth and integrating scale gives the likelihood ratio relative to no dip

$$
B(x)=\sqrt{k/v}\,(1-z^2)^{-n/2}\,2 F_{t_n}\!\left(z\sqrt{n/(1-z^2)}\right).
$$

The Student CDF factor enforces a dip. The common improper nuisance priors cancel in the ratio. Keep an event when the average ratio is at least 20. Normalize the ratios over centers and widths, then store the center mean $d_i$ and variance $v_i$, adding the center grid spacing squared divided by twelve for discretization. These are local timing summaries selected using the observed light curve. The threshold is an exploratory measurement rule.

## Learning a clock and its uncertainty

For cycle $j_i$, use $d_i=\delta h+j_i\delta P+\epsilon_i$ relative to the original proposal. The working independent timing errors have variance $a^2v_i$. Use a flat prior on the two corrections and $a^2\sim\mathrm{InvGamma}(2,1)$. Let $A_i=(1,j_i)/\sqrt{v_i}$ and $b_i=d_i/\sqrt{v_i}$. Compute the weighted least-squares solution $m$ by QR. For $N$ event times, the marginal corrections follow a Student distribution with $N+2$ degrees of freedom, location $m$ and scale matrix

$$
S=\frac{2+\lVert b-Am\rVert^2}{N+2}\,(A^\top A)^{-1}.
$$

The two fitted parameters consume two degrees of freedom. For cycle $j$, a 90% interval radius is $t_{N+2,0.95}\sqrt{u^\top S u}$ with $u=(1,j)$. This includes the covariance between epoch and period. See [Deeg on ephemeris prediction errors](https://arxiv.org/abs/1503.05368). For a noisy new timing with measured variance $v_*$ add $v_*$ inside the square root. If the earlier fitted radius exceeds the ±65-minute measurement window, skip that cycle. If there is no earlier fit, use the original local proposal. The method cannot resolve unknown cycle counts or recover distant aliases.

### Calibration

Of 1,204 early clocks, **1,046** included the true day-65 time in the nominal 90% interval and 1,050 included the true period. The timing intervals were too narrow. A separate comparison to noisy later measurements found 4,842 of 5,220 selected later event centers inside the larger observation intervals. That count pools events from clocks with an early fit, even if their partner lacks one. It conditions on successful measurement and can favor agreement because windows are centered on the prediction.

We also tried a [split conformal](https://arxiv.org/abs/2411.11824) adjustment after inspecting the aggregate results. For each star take the maximum absolute error divided by the model radius over both periods and both day-65 times. This keeps the two clocks together. Among 275 eligible stars from sector groups starting at 14, 17 and 20, rank $\lceil0.9(275+1)\rceil=249$ gave a multiplier of 1.464461. On the other 327 stars, joint coverage increased from 233 to **297**. Applying the same factor to updated day-120 projections changed joint coverage from 228 to 296.

This is an exploratory partition of already used groups. Exchangeability across sector groups is uncertain. Correlated stellar activity, fixed injected periods and event selection can invalidate model assumptions. The CLI reports unscaled intervals. Testing the adjustment requires new stars and real later visits.

## Using the private ledger

Use the [scientific Python environment](../../round-four/README.md) and a private directory outside the checkout. Each NPZ file must contain ordered 26-minute sample centers as `t` in relative barycentric days and normalized flux deviations as `y`. Use one time origin for every visit. Set `CLOCKS` to the detector output as a JSON array of two `[period, epoch, duration]` rows in days. Use a local opaque tag for an object. From this directory run

```sh
python -BI ledger.py "$DB" "$TAG" 65 --visit "$EARLY" --clocks "$CLOCKS"
python -BI ledger.py "$DB" "$TAG" 120 --visit "$LATER"
python -BI ledger.py "$DB" "$TAG" 65 --through 1
```

The requested relative day selects the nearest predicted center. A result without a period means fewer than three timing measurements. A false `in_window` indicates uncertainty wider than the local search. Repeated files, overlapping visits, duplicate measured cycles and changed timing code stop the update. The ledger stores no raw photometry. Protect it alongside the observation files.

## Reproduction

Run `python -BI study.py` to verify the original prediction commitments and recompute counts from the public rows. Each row uses a previously published anonymous case tag and component index. Timing estimates and interval radii are in relative days. Control predictions remain private and unavailable entries use a dash.

With the original Round 9 anonymous archive in `ARCHIVE` and a new private working directory in `WORK`, replay the measurements offline.

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
python -BI study.py early "$ARCHIVE" "$WORK/ledger.sqlite"
python -BI study.py later "$ARCHIVE" "$WORK/ledger.sqlite"
python -BI study.py report "$WORK/ledger.sqlite" "$WORK/output"
cmp "$WORK/output/results.tsv" results.tsv
cmp "$WORK/output/summary.json" summary.json
```

Independent checks used piecewise exposure quadrature, least-squares residuals and direct scale integration on 24 synthetic events. The largest absolute discrepancy in log evidence was below $5\times10^{-13}$. Centered weighted regression reproduced the published clock estimates to their rounding precision. Replaying the first visit after appending the second restored the original forecast. A duplicate visit was rejected without altering the stored prediction.
