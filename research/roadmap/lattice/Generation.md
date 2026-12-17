# Searching for periods and phases that the six peaks missed

Suppose a star dims every five days. Every sixteenth dip might be
deeper, starting at cycle three. That proposes an 80-day clock whose
epoch is 15 days after cycle zero. A peak at 80 days can miss the signal
by choosing the wrong starting dip. The [generator](generate.py)
searches the repeat interval **and** the starting dip, then hands at
most one clock to the usual checks.

## A shared set of early measurements

Only quarters through 11 enter the proposal. Start from the strongest of
the six refined box least squares (BLS) peaks. Use the unchanged
[short-train estimator](../competing/Methods.md) to obtain the step $s$,
epoch $e_0$, and duration $D_0$. A measured eclipse with cycle number
$j$ has center $e_0+js$, loss $d_j$, working error $v_j$ and standardized
loss $y_j=(d_j-\operatorname{median} d)/v_j$. These are the same early
measurements used by the [six-peak selector](../competing/selector.py).
Keep that selector's choice, called the incumbent, if the short train
lacks support or its incumbent cannot be mapped to the train.

For each integer $2\le n\le64$ with $60\le ns\le300$ days and each
$r=0,\ldots,n-1$, define

$$
m_{n,r}(j)=\mathbf{1}\{j\bmod n=r\},
\qquad (P,e,D)=(ns,e_0+rs,D_0).
$$

Use the actual cycle numbers, including negative ones. A gap contributes
no row and never shifts the phases after it. Both the selected and the
remaining cycles must each contain at least three measured eclipses in
at least two quarters.

Expanding the search changes the alias problem. For example,
$m_{n,r}=m_{2n,r}+m_{2n,r+n}$ exactly, even with gaps. Projection
preserves this identity. When both children survive, any linear test
insensitive to positive mixtures of these two rivals also loses its
positive response to the parent. Applying the old cone test to the full
family would therefore make many parents impossible to select. Here
we compare **one** extra clock at a time. A mixture can still fool it.

## Common drift and a one-event stress test

Use the same piecewise linear drift basis $B$ for all masks. Take the
smaller of one segment per full 90 days of observed event span and one
per three events outside the largest supported mask. Use equally spaced
knots and a constant if there are no segments. Let $W=\operatorname{diag}(1/v_j)$,
$U$ be the left singular vectors of $WB$ retained above $10^{-10}$
times its largest singular value, and $R=I-UU^\top$. For each mask $i$,

$$
x_i=Wm_i,\qquad g_i=Rx_i,\qquad a_i=g_i/\|g_i\|.
$$

Discard masks with $\|g_i\|^2\le10^{-4}\|x_i\|^2$. For each input
$b$ in $\{y,\operatorname{clip}(y,-3,3)\}$, the signed score
$z_i(b)=a_i^\top b$ compares the mask with a smooth variation of
ordinary eclipse depths. In a fixed unit-variance Gaussian model, fitting
a nonnegative additional depth improves the residual sum of squares by
$[z_i(b)]_+^2$. The clipped score is a robustness check.

Could any **one event**, inside or outside the mask, be carrying the
score? Remove row $j$ while holding the measured losses, weights, basis,
clipping and original normalizer fixed. Refit the drift on the remaining
rows. If $h_j=\|U_{j,:}\|^2$, the retained design has Gram matrix
$I-U_{j,:}^\top U_{j,:}$. Its inverse is
$I+U_{j,:}^\top U_{j,:}/(1-h_j)$. Substitution into the residual
cross product gives the exact deletion formula

$$
z_i^{(-j)}(b)=z_i(b)-\frac{a_{ij}(Rb)_j}{1-h_j}.
$$

We keep the incumbent when a leverage slack $1-h_j\le10^{-8}$ makes
the deletion unreliable. The deleted mask's residual norm can only
decrease, since dropping a nonnegative term cannot increase a minimum
sum of squares. Keeping the original denominator thus penalizes a clock
that depends on one event. A positive deletion score also lower-bounds
the score normalized on the remaining observations when that norm is
nonzero.

Maximize the worst score over both inputs and every deletion, including
no deletion,

$$
S_i=\min_b\left[z_i(b)-
\max\left(0,\max_j\frac{a_{ij}(Rb)_j}{1-h_j}\right)\right].
$$

This stresses the fitted contrast. Removing an event **before** step
estimation, centering or learning the shape could give a different
answer. A whole quarter can still affect multiple events together.

## How much separates the winner from an alias?

Let $M$ be the number of masks after the support and information cuts.
Require a unique largest $S_i$ of at least
$\max(3,\Phi^{-1}(1-0.05/M))$, where $\Phi$ is the standard normal CDF.
For a fixed design with $y=U\beta+\epsilon$ and
$\epsilon\sim N(0,I)$, each raw $z_i(y)$ is standard normal. Since
$S_i\le z_i(y)$, the union bound for crossing this threshold under
that model is at most 0.05 without any independence assumption between
masks. **This is a reference scale only.** The step, events, weights
and masks depend on the same search data, and actual stellar noise can
be correlated. No survey false-alarm probability follows from this cut.

For the winning $i$ and clipped input $c$, also require

$$
\min_{k\ne i}
\frac{z_i(c)-z_k(c)}{\sqrt{2-2a_i^\top a_k}}>0.5.
$$

Each ratio is the signed distance from $c$ to the hyperplane on which
the two unit directions tie. By Cauchy-Schwarz, perturbing the clipped
vector by up to half a unit in Euclidean norm cannot overturn **any**
of these pairwise full-score comparisons. Moving parallel to the
difference of the directions realizes the bound. This protects the
clipped marginal ranking with the design fixed. It does not certify
the deletion ranking or distinguish blended sources. Keep the incumbent
if any such denominator is at most $10^{-5}$. The margin check is
vacuous for a single surviving mask.

If the winning mask selects the same observed events as the incumbent,
leave the incumbent's continuous BLS fit untouched. Otherwise propose
the exact clock above with no further phase or width tuning. There is
no second try after seeing later quarters.

## Computation and development

Each observation enters one bin per modulus. Folding the squared
weights, the weighted columns of $U$ and the weighted residuals suffices
to compute all full scores. In particular,
$\|g_i\|^2=\|x_i\|^2-\|U^\top x_i\|^2$. Visit masks in descending
order of $\min_b z_i(b)$ and stop only when the next upper bound falls
below the best deletion score. One last fold computes all winner
correlations from $a_i^\top a_k=a_i^\top x_k/\|g_k\|$. This avoids
fitting a model separately at every period, phase and missing event.

On [retired development data](../competing/) we compared raw scores,
clipping at three or six, a largest-contribution subtraction, exact
deletions, several switch thresholds, alias margins and alternative
durations. We kept the original duration to isolate the effect of
proposing a clock. The search remains conditional on the strongest
peak revealing a short train. It will miss some displaced, drifting
or unrelated signals. Development recoveries cannot count as validation.
