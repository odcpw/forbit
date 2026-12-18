# When two short periods briefly line up

On [retired row 338](../uncertainty/Failures.md), the apparent long dip
was large even though only a short train had been added. A different
train already in the light curve crossed the added one. The shorter
dips can be narrower than the submitted template, and their centers
can move from one side of the long window to the other.

[This check](slip.py) asks whether the intervening data predict enough
of that coincidence to flag an ambiguity. It cannot propose a replacement
clock. The six earlier diagnostic outcomes are ignored. A negative
result can simply mean poor coverage.

## Find one prediction away from the overlaps

Write the submitted long period, epoch and width as $P,h,D$, with a
short eclipse every $P/n$. The anchors are every $n$th short eclipse.
Exclude **every** incumbent window within $1.7D$ of a short center,
matching [the original fit](../joint17/model.py). Select all new
parameters on remaining data through quarter 11. The test on later
quarters is conditional on the previously submitted geometry.

1. Find narrow local losses with three adjacent groups of $k=3,5,7$
   retained observations. Subtract the average flank mean from the
   middle mean. Require one quarter and a span below $(4k-0.6)c$,
   where $c$ is one exposure. Center each scale by its median and divide
   by the larger of its scaled MAD and the white noise floor
   $\sigma\sqrt{1.5/k}$. Keep up to 256 local maxima above or equal
   to 2.5, separated by at least five retained samples. Cap weights at 12.
2. For each integer $m$ from 2 to 128, skip nested clocks where either
   integer divides the other. Require $P/m\ge\max(20c,1.8D)$. Assign
   peaks to the nearest date $u=h+jP/m$. With $t_0$ the midpoint of
   the early span $T$, fit

   $$t-u=a+b(u-t_0)/T.$$

   Thus the rival epoch is $h+a+b(h-t_0)/T$ and its period is
   $s=(P/m)(1+b/T)$. This is a constant period with phase slip
   $P-ms$ per long cycle. It needs no physical period derivative.
3. Search offsets to about $\pm0.8D$ and drifts to about $\pm1.5D$,
   in steps of $c$. For each drift, bin the implied offsets with
   nearest-bin weights and smooth by $(1/2,1,1/2)$. For smoothed
   weight $K$ and uniform-phase reference $\mu=2cm\sum v_i/P$,
   rank by $K\log(K/\mu)-K+\mu$ when $K>\mu$ and zero otherwise.
   The reference discounts short periods with many chance intersections.
   The mask, correlated peaks and parameter search preclude a significance
   interpretation. Take only the maximum. Regress the peaks within $1.5c$
   by weighted least squares with weights $v_i^2$, requiring six peaks
   spanning at least 40% of the early baseline.

## Remove local trends and refine the times

Use actual exposure times within $8c$ of each prediction. Require one
quarter, two points within $1.7c$ and two on each flank beyond $2c$.
Project out an independent quadratic in time per event with projector
$M$. For an exposure-averaged trapezoid $H$ with ingress fraction 0.25,
write $u=MH$, $U=u^Tu$, $A=u^Ty/U$ with positive loss $y$. Keep
$U>0.15$. Choose a width $w$ from 2 to 9 exposures in half-exposure
steps by maximizing the median of $u^Ty/\sqrt U$.

To refine timing without fitting away depth, remove the depth direction
from the projected derivative with respect to center time,

$$g=(I-uu^T/U)M\partial H/\partial h,\qquad
  \delta t=g^Ty/(A g^Tg).$$

Fit $\delta t=\delta h+j\delta s$ once using at least six events with
$w^2 g^T g>0.5$ and $A\sqrt U\ge3\sigma$. Weight by inverse squared
timing scale, downweighting shifts beyond 2.5 scales in inverse proportion
to their absolute size. The scale is the larger of the scaled MAD of
shifts and $\sigma/(A\|g\|)$. Reject fitted corrections above one
exposure on those events. The refined period must exceed $16c$.

## Predict and challenge the excess

Use the robust event score

$$Z=\frac{\operatorname{median}(A)\sqrt{2N/\pi}}
{\max(\operatorname{MAD}(A),\sigma\operatorname{median}(1/\sqrt U))}.$$

MADs include the factor 1.4826. The noise floor uses adjacent differences.
The normalization approximates the median's precision for equal, independent
Gaussian errors. Gaps, correlations and selection make this a screening
score only.

* Require eight events across four quarters with $Z\ge8$ before and
  after refinement. Freeze the model. Later disjoint data must give
  four events across two quarters with $Z\ge4$. In each block at least
  75% of depths must be positive, and removing any quarter must leave
  at least half the full median.
* The late median must be 0.6 to 1.6 times the early median $A_0$.
  At least two thirds of late events must improve over zero when
  predicted at depth $A_0$. The reduction in squared error is
  $U A_0(2A-A_0)$, so this requires $A>A_0/2$.
* Only then subtract the early prediction at depth $A_0(1-2/Z_{early})$.
  This shrinks the amplitude heuristically. Refit nuisance coefficients
  and robust weights at the original geometry and noise. Subtraction
  on anchors alone must reduce the fitted excess by at least 25% in
  each block. Full subtraction must leave less than half the original
  excess in absolute value in each block. These are refit sensitivities,
  so the changes need not add linearly.
* Preserve the original call if both residual scores reach 3, or if
  both reach 1.25 and their sum divided by $\sqrt 2$ reaches 3.5
  and exceeds the original model's recomputed timing bound. Otherwise
  flag ambiguity when all the preceding requirements hold.

The returned width is in units of $D$ and slip in units of $w$. A
positive slip means the rival arrives earlier on the next long cycle.

## Development checks and failure boundary

On the retired packet this check flagged both ordinary versions of 338.
It found $m=18$ in each, with 20 early and ten later disjoint events.
Anchor-only subtraction reduced early and late excesses by 64% and 60%
on the constant control, 70% and 63% on the varying one. Replacing
late observations with Gaussian noise left the early nomination and
score unchanged on the constant control and failed replication. The
check withheld none of the 429 faint or strong cases recovered at the
injected clock and divisor before the previous six checks. Mean local
runtime was 22 ms over 1,082 submitted fits including stress cases,
excluding loading and the incumbent fit.

A separate development simulation used 128 draws on retired sampling
times, Gaussian noise, two injected short trains with coprime divisors,
and a known long geometry. Half the draws randomly dropped 20% of
samples on top of existing gaps. Counts below condition on clearing
the original excess score and timing thresholds at the supplied
geometry. They do not measure end-to-end search performance.

| Added long depth relative to incumbent | Flags on original times | Flags with extra gaps |
|---|---:|---:|
| None | 38/40 | 42/46 |
| 5% | 7/47 | 6/51 |
| 10% | 0/54 | 0/57 |
| 20% | 0/58 | 0/58 |

**A real, weak third pulse can be lost.** A competing train can explain
most of the excess while leaving a faint residual below the decision
threshold. Thin coverage, changing eclipse shapes, nested divisors,
large phase drift and periods outside the search range can also hide
rivals. All examples above were available during development. Only
a fresh trial can assess whether the check helps.
