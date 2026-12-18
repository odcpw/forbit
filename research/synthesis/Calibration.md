# How much do 291,584 noise searches tell us?

**A few stars produced most of the extreme scores.** The station's
[experiment](../../station/nullsearch.py) generated 64 noise realizations
per star by each of two methods, quarter shifts and moving blocks.
Each realization was searched across both period ranges. Of 2,400
enrolled stars, 122 were skipped. Of the 2,278 processed, 550 were
held out. This audit used the completed study on 18 December 2026.

## Two different risks

* **Before vetting** we compare the predicted and observed chance
  that the largest early search score beats a training threshold. A
  generalized Pareto tail was fitted above the training 95th percentile
  in each group. Its prediction at the training 99th percentile is
  fixed for this check. Any statement here stops at that threshold.
* **After vetting** two randomly designated realizations per host
  went through the [full replay](../../station/null_audit.py). None
  of 4,556 passed any branch, including conditional masking and the
  longer-period search. Neither did 8,798 additional replays chosen for
  extreme scores. Those extra replays cannot estimate the average rate.
  For a held-out host, count a failure if **either** random realization
  passes. Zero in 550 gives a one-sided 95% upper bound of **0.543%**
  under independent hosts. This is a limit on that two-draw test
  with these artificial controls. It cannot be converted into the
  chance a real alert is a planet.

## How sensitive are the early estimates to one star?

Each of four eligible cohorts contributes four checks, from two noise
methods and the 0.7–60 and 60–300 day searches. The comparison and
gap cohorts had only 30 and two held-out hosts respectively, below
the required 40. The original calculation resampled entire stars,
which preserves dependence among all 64 draws. But it cannot produce
a positive value when all observed values were zero.

| Group | Training / held out | Hosts crossing at least once, shift short / long | Block short / long | Predictions outside original intervals | Outside simultaneous bounds |
|---|---:|---:|---:|---:|---:|
| deep | 1,070 / 326 | 9 / 6 | 16 / 8 | 0 / 4 | 0 / 4 |
| long | 180 / 71 | 0 / 5 | 2 / 5 | 4 / 4 | 0 / 4 |
| outside2 | 167 / 66 | 2 / 2 | 3 / 3 | 0 / 4 | 0 / 4 |
| red | 165 / 55 | 0 / 0 | 1 / 1 | 4 / 4 | 0 / 4 |

All eight exceptions were predictions **above** the observed intervals.
Three intervals had two zero endpoints. In the first deep check, 296
crossings came from nine stars. Five of them contributed 287. In the
outside2 long-period shift check, two stars supplied all 96 crossings.
Counting every draw as a fresh star would give misleading precision.

For a deliberately conservative sensitivity check, write $X_i=K_i/64$
for the fraction of exceedances on host $i$. Conditional on the training
data assume independent rows, allowing unequal means and arbitrary
dependence inside a row. Convexity gives
$E[\exp(t X_i)]\le 1+(e^t-1)E[X_i]$.
Multiply over rows and apply the arithmetic–geometric mean inequality
to obtain the binomial moment bound $(1-p+p e^t)^n$ for their sum,
where $p$ is the average row mean. Minimizing its exponential tail bound
over $t$ gives $\exp[-n\,D(x\Vert p)]$ in each direction. With
$x$ the observed mean, invert the inequality

$$
n\left[x\log\frac{x}{p}+(1-x)\log\frac{1-x}{1-p}\right]
 \le \log(2\cdot16/0.05).
$$

A union bound covers both tails of all 16 cells under those assumptions.
It needs no independence between cells. At zero the upper endpoint is
$1-(0.05/32)^{1/n}$, or 8.70% at 71 hosts and 11.08% at 55.
**Inconclusive.** All predictions fit inside these wide bounds. This
retrospective check cannot certify calibration, undo the original
discrepancies, or protect against other analyses chosen after inspection.

## More stars or more resampling?

Sample $d$ of a host's 64 recorded draws uniformly without replacement.
For $k$ actual crossings the probability of retaining at least one is
$1-\binom{64-k}{d}/\binom{64}{d}$. Sum across host and check pairs
using the [histograms](calibration.json). This gives an exact
subsampling expectation on the recorded draws.

| Draws retained per method | 1 | 4 | 8 | 16 | 32 | 64 |
|---|---:|---:|---:|---:|---:|---:|
| Expected host and check pairs with a crossing | 20.9 | 35.2 | 42.2 | 49.2 | 56.3 | 63 |

One star can occur in four checks. These are neither unique stars nor
new discoveries. The last doubling yielded only 6.7 more affected
pairs on average. For the next calibration, measure the cost of
acquiring new independent hosts versus repeating the same hosts.
Keep random full replays and targeted stress tests distinct. Preserve
enough repeats to measure variation within a star. This analysis alone
cannot choose an optimal allocation or change the running survey.

## Recount

Run `python -BI nulls.py | cmp - calibration-report.json` here. The
[public calculation](nulls.py) uses anonymous histograms and the
archived predictions. It checks counts, measured rates and the new
[bounds and subsampling results](calibration-report.json). Rebuilding
the input with the optional local `--station PATH` argument requires
the original null-search directory and NumPy. That step verifies every
completed record against its digest and version, recomputes the
training thresholds, original 2,000 host bootstrap means and audit
counts, and retains the archived tail forecasts. No photometry or
identifiers are exported.
