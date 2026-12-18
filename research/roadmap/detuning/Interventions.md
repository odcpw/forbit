# Two new pairs on the same star

The original [seven versions](../joint17/Protocol.md) and [three adverse
controls](../rivals/Methods.md) remain unchanged. The following four
versions have separate keyed random streams for each pair and star.
They cannot enter the main review queue. This tests constructed failure
modes. It says nothing about their frequency in nature. Earlier work on
[multiple transit signals in Kepler](https://arxiv.org/abs/1901.00196)
also illustrates why the recovery of a signal in isolation need not
predict its recovery in a more complex system.

Use the [existing limb-darkening and exposure integration](../joint17/inject.py)
and [paired generator](pairs.py). Each new geometry has radius ratio
0.25–0.30, impact parameter 0–0.60 and quadratic coefficients 0.20–0.50
and 0.05–0.25, drawn independently. Each pair uses a long period $P$
uniform on 61–100 days, a uniform epoch $h$ within the cycle, and a
depth $A$ log-uniform from 0.003 to 0.014. Use uniform draws on other
ranges unless specified. Multiply both original flux series by one
minus the summed fractional losses. Require the sum of implied dilution
fractions to be at most one.

## A drifting overlap, with and without a real addition

Choose an integer $n$ from 16–46 and $m$ from 6–31 coprime to $n$.
The broad train repeats at $P/n$ with depth $A$. Choose its width
$D=\min(0.47,(P/n)/U(4.3,8.5))$ days. Draw the other train's width
$d=\max(0.055,D\,U(0.18,0.46))$ days and step
$s=(P-\epsilon)/m$, where $\epsilon/d$ has random sign and magnitude
0.04–0.26. Its depth is $A\,U(0.6,1.35)$. Center this train within
0.25 narrow durations of the long-cycle center nearest a time drawn
uniformly from mission days 500–1200.

The offset at successive alignments changes by $P-ms=\epsilon$.
The train can contribute substantial apparent depth to a broad window
for many cycles before the overlap disappears. Setting $\epsilon=0$
or assuming a shared width would remove the effect under study.

* **drift** contains only those two trains. Count any approved extra
  call as an error on this version.
* **drift_plus** adds a pulse at $h+jP$, width $D\,U(0.80,1.15)$
  and depth $A\,U(0.20,0.50)$. Require the original acceptance and
  extra-depth criteria, true divisor $n$, period within 0.02% and
  first and last nominal centers within $D/2$ to credit recovery.

### Paired evidence

Let $X_i=-1$ if the challenger introduces an extra call on the
negative version **or** loses an incumbent correct positive. Otherwise
let $X_i=1$ if it removes an incumbent call on the negative version,
and zero in every other case. A new positive alone earns no credit.
A harmful change takes precedence on the same star. Keep unsearchable
versions as no calls. The coverage and zero-loss requirements apply
separately.

Condition on the fixed observed backgrounds and assume independent
keyed draws between stars. Within a pair allow arbitrary dependence.
If $\sum_i E[X_i]\le0$, independence and the arithmetic–geometric mean
inequality give

$$
E\left[\prod_i(1+X_i/2)\right]
=\prod_i(1+E[X_i]/2)
\le\left(1+\frac{\sum_i E[X_i]}{2N}\right)^N\le1 .
$$

With $W,L$ the numbers of wins and losses, the product is
$1.5^W 0.5^L$. Its probability of reaching 40 under this null is at
most 0.025 by Markov's inequality. Even with zero losses it requires
ten wins. Also give the [conservative paired interval](../uncertainty/Increment.md).
These are per-experiment guarantees under the randomization assumptions.
A failure to reach the threshold may simply mean too few differences.

## Exact two-to-one alias versus displaced shoulder

Use another independent $P,h,A$. Both versions have the same short
train of step $P/2$ and width $D$ from 0.12–0.22 days. Add light
loss of depth $A\,U(0.40,0.65)$ once per $P$.

* **twins** uses exactly the same center, width and shape. This is
  observationally equivalent to a single alternating train.
* **shoulder** uses a different geometry, width $D\,U(0.38,0.55)$
  and offset $D\,U(0.65,0.83)$ with random sign.

Measure repeated incompatibility with the [single symmetric profile
family](Ratio.md). A shoulder can still look symmetric after sampling.
Report the blind result for expanded extra calls at divisor two and
also count how many of those resolved cases have the assigned period
and phase. The diagnostic never changes eligibility or the queue.

After the seal, supply the operator with $P,h,D$ for both versions
whenever the initial search ran, even if it chose an unrelated period.
This measures shape sensitivity separately from finding the clock.
No true depth, offset or geometry enters the diagnostic. Compare paired
resolved flags for all assigned stars, coding missing or unsupported
versions as no flag, and report measured denominators separately.
The interval for the difference is descriptive. Neither a resolved
shoulder nor an ambiguous profile establishes a physical source.
