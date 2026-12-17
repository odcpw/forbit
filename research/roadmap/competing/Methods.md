# Which period explains the deeper eclipses?

Suppose a star dims every five days. An 80-day train and a 120-day
train can both fit those dips. Some of the projected times coincide,
and some are missing. Which clock predicts an *extra* loss of light
that the other proposals cannot explain?

The [selector](selector.py) compares the **same observed short
eclipses** across all compatible proposals. It can switch the original
box least squares (BLS) choice once, before seeing later quarters.
One selected period per policy receives the usual follow-up checks.
The selector has no authority to reject a star or declare a companion.

## One set of measurements

Use only quarters through 11. Take the first highest BLS signal-to-noise
ratio among the six refined clocks. Let its period, epoch and duration
be $P_0,e_0,D_0$. Infer a shorter step $s=P_0/n_0$ from intervening dips
with the [previous estimator](../joint17/Methods.md). It searches integer
divisors 2 through 64 subject to $s\ge4D_0$. Keep the original winner
if fewer than 3,000 early samples, no supported step or no adjacent
noise estimate are available.

Index short events by integer $j$ with center $e_0+js$. Using the same
event windows, support rules and integrated trapezoids as the previous
estimator, learn the shape on intervening cycles. Remove a local line
from each event. Project its template off the similarly detrended timing
derivative unless the squared derivative norm is at most $10^{-12}$.
Write the resulting template as $h_j$ and detrended loss as $f_j$ in
parts per million. Keep only events with $L_j=h_j^\top h_j>0.3$. Use

$$
d_j=\frac{h_j^\top f_j}{L_j},\qquad
\sigma_j=\frac{\sigma_{\rm cadence}}{\sqrt{L_j}}.
$$

The first-order timing direction cancels in this contrast. Finite
shifts, shape changes and an incorrect step can still bias it.

Require at least three original anchor events ($j=0\bmod n_0$) and
three intervening events. Let $a$ and $b$ be the respective median
depths. Require $0.35a\le b\le1.8a$, and at least two thirds of
intervening depths above $a/4$. On the intervening set require
$b\ge6\max(\operatorname{median}\sigma_j,\operatorname{MAD}d_j)$.
MAD includes the factor 1.4826 throughout. This last condition requires
individually informative eclipses. It limits switches on isolated long
dips and on weak patterns that only look regular after folding.

Compute one set of working errors across *all* kept events. With
$[x]_+=\max(0,x)$, use

$$
v_j^2=\sigma_j^2+
\left[(\operatorname{MAD} d)^2-\operatorname{median}(\sigma^2)\right]_+,
\qquad
y_j=\frac{d_j-\operatorname{median}d}{v_j}.
$$

This variance floor can absorb real depth changes. Its purpose is
to avoid letting a single very precise exposure pattern dominate.

## Map each period onto actual events

For trial $i$ round $P_i/s$ to $n_i$ and $(e_i-e_0)/s$ to $r_i$,
using nearest even on ties. Require $2\le n_i\le64$ and
$s\ge4D_i$. For the trial cycles $k$ nearest each endpoint of the
early data span require

$$
|e_i-e_0-r_i s+k(P_i-n_i s)|\le\tfrac12\max(D_i,D_0).
$$

The offset is affine in $k$, so the same bound holds between these
cycles. This tests agreement of the *phase* as well as the period.
Use the mask $m_{ji}=1$ if $j=r_i\bmod n_i$ and zero otherwise.
Both the masked and unmasked sets must have at least three observations
of distinct events spanning at least two quarters apiece. A gap has
no row in this calculation.

Build a common piecewise linear basis $B$ on the observed event times.
Use the smaller of one segment per full 90 days of span and one per
three unmasked events in the sparsest reference set. Space the knots
evenly. Zero segments means a constant. Set $V=\mathrm{diag}(v_j)$,
$X=V^{-1}B$ and

$$
g_i=(I-XX^+)V^{-1}m_i,\qquad u_i=g_i/\|g_i\|.
$$

The least squares solve drops singular directions at a relative cutoff
of $10^{-10}$. The intercept makes the median subtraction immaterial
for an unclipped score. Every retained clock now competes against the
same allowed baseline drift on the same rows.

## The strongest linear contrast immune to rival mixtures

Work conditionally on the design, weights and unit vectors just
constructed. Allow **any nonnegative combination** of rival extra dips.
For each $i$, collect all other $u_k$ in a matrix $U_{-i}$. Solve

$$
c_i=\mathop{\mathrm{argmin}}_{c\ge0}\|u_i-U_{-i}c\|^2,
\quad p_i=U_{-i}c_i,\quad r=u_i-p_i,\quad w_i=r/\|r\|.
$$

The nonnegative least squares solution projects $u_i$ onto a closed
convex cone. The projected vector is unique even if the coefficients
are ambiguous. Optimality gives $U_{-i}^\top r\le0$ and $p_i^\top r=0$
([Moreau decomposition, theorem 1.1 in Soltan](https://doi.org/10.1016/j.laa.2019.01.006)).
Thus no allowed mixture can increase $w_i^\top y$ in this fixed linear
model. For **any** vector $w$ with norm at most one and
$U_{-i}^\top w\le0$,

$$
w^\top u_i=w^\top p_i+w^\top r\le\|r\|,
\qquad
w_i^\top u_i=\|r\|.
$$

This proves optimality for response to a unit target with no positive
response to the rival cone. In an ideal unit-covariance noise model,
norm bounds the standard deviation. The squared distance from a pure
target of extra depth $A\ge0$ to the nearest combination of rival
signals, allowing drift, is $A^2\|g_i\|^2\|r\|^2$. A small gap means
even a well-measured depth might carry little information about
*which period* caused it. A mixture comparison is conservative when
only one rival can physically occur.

With one rival and correlation $\rho=u_i^\top u_k>0$, the contrast
reduces to $(z_i-\rho z_k)/\sqrt{1-\rho^2}$ for $z_i=u_i^\top y$.
For $\rho\le0$ it reduces to $z_i$. With several rivals, testing each
separately can miss a combination that reproduces the whole target.

## Selection and safeguards

Clip each $y_j$ to $[-6,6]$ to give $\tilde y$. Score each clock by

$$
S_i=\min(u_i^\top y,\ w_i^\top y,\ u_i^\top\tilde y,\ w_i^\top\tilde y).
$$

A rival wins only with a unique largest score of at least 3. Otherwise
keep the original BLS winner. The marginal contrast requires a positive
pattern in its own right. Clipping can only lower this minimum relative
to requiring both raw scores. The projection theorem applies to the raw
linear contrast. It does not calibrate the clipped, data-selected score.

Keep BLS when the original clock is unsupported, fewer than two clocks
can compete, or a matrix solve fails. Abstain from switching the whole
set if any projected mask norm is at most $10^{-4}$ of its original
weighted norm, any cone residual norm is at most $10^{-4}$, or a score
is nonfinite. Check that no rival has inner product above $10^{-8}$
with $w_i$ and that $|p_i^\top w_i|\le10^{-8}$. Unscored clocks carry
a null entry. No other clock is tried if later verification fails.

## What the mathematics cannot guarantee

[Period ambiguity](https://doi.org/10.1111/j.1365-2966.2012.20788.x)
and cone projection are established ideas. Here they apply to a selected
family of short-eclipse masks. The six clocks, shape, step and noise
weights are learned from the same early photometry. Timing errors and
quarter-correlated noise can change the working geometry. Signals that
are offset from the short train or missing from the six trials may
never compete. A switch threshold of 3 has no assumed Gaussian tail.
Only a fresh full-search comparison can measure its effect.

We explored direct ranking of separate early fits, per-event strength
cuts, pairwise partial scores, the cone projection, clipping and switch
cuts from 2 through 5 on [retired data](../joint17/). We chose one shared
fit to keep comparisons on identical rows and limit computation.
Direct maximization also switched some isolated long signals. The cone
and pairwise checks had similar recovery on development data. The cone
has the additional guarantee against simultaneous rival mixtures under
the fixed design. No development count contributes to blind validation.
