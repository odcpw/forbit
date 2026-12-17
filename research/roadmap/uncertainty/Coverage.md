# Does one quarter carry the extra dip?

Dropping a quarter can weaken a perfectly steady signal just by
removing observations. The [coverage check](coverage_guard.py) asks
how much depth disappears **beyond that loss of information**. It
can hold a proposed extra dip for insufficient support. A hold alone
cannot identify an instrumental effect.

Use the submitted period, epoch, width, divisor and shape throughout.
Treat quarters through 11 and quarters after 11 separately. Also
group observations by [Kepler roll season](https://archive.stsci.edu/kepler/manuals/archive_manual.htm).
The same detector orientation recurs every four quarters. Season
$S=(\max(Q,1)-2)\bmod 4$ puts Q2 in season 0 and
[commissioning Q0 with Q1](https://nexsci.caltech.edu/workshop/2012/keplergo/ContributedSoftwareKeplerFFI.shtml).
Variations by season have been measured even in [a known transiting
planet](https://arxiv.org/abs/1307.6959).

## A deletion with unchanged geometry

Reconstruct the [joint fit](../joint17/model.py) within a time block.
Keep the local line and timing projections, robust event weights,
drift knots and reported uncertainty scale fixed. Refit the amplitudes
after each deletion. Fixing the weights isolates influence in the
submitted contrast. It means an omitted event can still have affected
the original weights or choice of clock.

In coordinates multiplied by the square roots of the weights, let
$y$ be the projected light loss, $g$ the extra template on long
eclipses, and $X$ the short template times the drift basis. For
retained events $A$, write

$$
v_A=(I-X_A X_A^+) g_A, \qquad
J_A=v_A^\top v_A, \qquad
d_A=\frac{v_A^\top y_A}{J_A}.
$$

The code evaluates these using small event cross-products. The
all-event result $F$ must reproduce both recorded information $J_F$
and extra depth $d_F$ to relative tolerance $2\times 10^{-6}$,
allowing for published rounding. Require two or more long events and
three or more intervening eclipses, each group spanning at least two
quarters. Skip unidentified fits. Require retained information
$r=J_A/J_F$ of at least half, and skip negligible changes
$1-r\le10^{-8}$. Losing most of the ability to measure depth says
little about an individual quarter.

## Subtract the loss expected from sampling

Use a reference model with fixed design, independent Gaussian noise
of common variance $k$ in an orthonormal basis of the weighted,
projected subspace, and constant extra depth within each block.
Take $k=J_F s_F^2$ with $s_F$ the submitted block error including
its quarter inflation. Extend $v_A$ by zeros on omitted events. Then

$$
v_F^\top v_A = g_F^\top v_A = J_A, \qquad
\operatorname{Cov}(d_F,d_A)=k/J_F=s_F^2.
$$

The first equality holds because the extended vector is orthogonal
to every column of $X_F$. Thus the difference $d_F-d_A$ is
uncorrelated with $d_F$ and has variance $s_F^2(1/r-1)$. Under
the reference Gaussian model its standardized version is independent
of the full score. Define

$$
Z=d_F/s_F, \qquad Z_A=\sqrt r\,d_A/s_F, \qquad
D_A=\frac{\sqrt r\, Z-Z_A}{\sqrt{1-r}}.
$$

For example, retaining 64% of the information gives an expected
score of $0.8Z$ conditional on $Z$. A further decline of 0.6 score
units is a one-standard-deviation shift.

## When to hold

* **Quarter.** A deletion must have $D_A\ge1$, leave at most half
  the fitted extra depth and retain support $Z_A\le1.25$, the
  original block threshold. Any qualifying quarter in either block
  triggers the check.
* **Season.** Omit all quarters of one orientation. Require an
  eligible deletion and $D_A\ge1$ in **both** blocks for that same
  season, with the two additional conditions above in at least one.
  This asks whether the direction of influence repeats.

Missing comparisons abstain. The reported examples maximize the
minimum margin over their required inequalities, in shift units,
with ties going to the lower quarter or season number. Decisions
precede rounding. The original fit and submitted clock always stand.

## How often could this happen by chance?

Conditional on the two full scores, the three criteria for a
single deletion reduce to $D_A\ge c_A$ with

$$
c_A=\max\left(1,\frac{\sqrt r\, Z}{2\sqrt{1-r}},
\frac{\sqrt r\,Z-1.25}{\sqrt{1-r}}\right).
$$

In the reference model $p_A=\bar\Phi(c_A)$ is the probability
of satisfying all three. For a season with early and later
probabilities $p_e,p_l$, independent time blocks give probability
$\bar\Phi(1)(p_e+p_l)-p_ep_l$ by inclusion and exclusion.
Sum the quarter and season probabilities and cap at one. This
union bound allows dependence among deletions. Report it rounded
up to a millionth with a floor of one millionth, or leave it empty
when no comparison is supported.

The bound describes a diagnostic under a working noise model.
The survey selects clocks, learns weights and estimates the noise
from the data. Stellar variability can correlate the errors. These
effects prevent interpreting the bound as a calibrated survey
probability. Near the minimum support requirement, even a real
signal can frequently trigger a hold.

## Retired development evidence

On the [previous comparison](../rivals/Residuals.md), a support
threshold of 1.25 alone after any eligible quarter or season deletion
would have lost 13 correct faint and one correct strong recovery. We
examined depth fractions and several influence thresholds on those data.
Requiring repeated seasonal influence protected three injected
signals that a single-block season rule would have held. These
choices need a new blind comparison.

Of 1,084 eligible expanded calls the final check held five, all by
quarter. Three already had holds. The two additional holds were
ordinary control 380 and alternating-depth control 213. All 161
correct faint and 243 correct strong recoveries survived. One
alternating case lacked eligible comparisons. Median time on a local
CPU was 6–12 ms per eligible call across two passes, excluding file
access.

Removing Q12 on 380 retained 65.4% of later information but only
42.6% of the apparent depth. Support fell from 1.584 to 0.546,
a shift of 1.249 after accounting for lost information. The union
bound was **0.424**. As a check, we formed the unit residual
vectors $u_A=v_A/\sqrt{J_A}$ by dense least squares. We sampled
Gaussian shifts with covariance given by the Gram matrix of
$(\sqrt r\,u_F-u_A)/\sqrt{1-r}$, independently in each block,
holding both full scores fixed. Across 200,000 simulations about
**39.6%** triggered this check under the steady-depth reference.
The evidence is fragile. Its cause remains open.
