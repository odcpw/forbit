# Can a small error in the short period imitate an extra dip?

A few seconds of error on each short orbit can accumulate over years.
The [existing fit](../joint17/Methods.md) removes the linear effect of
moving each eclipse and bounds leakage for moves up to 0.09 durations.
The [previous study](../rivals/Residuals.md) found a control whose
displacement grew to about twice that limit. The [new check](ephemeris.py)
asks whether **early eclipses away from the long events** predict both
the drift and the apparent extra depth. It never moves the submitted
long signal, changes the divisor or promotes a different period.

## Estimating the drift

Keep the submitted long period $P$, epoch $h$, duration $D$, divisor
$n$ and early shape. Event $j$ is at $h+t_j$ with $t_j=jP/n$. Call
multiples of $n$ anchors. Let $c$ and $B$ be the mean and range of
$t_j$ on early intervening events. Predict a displacement in durations

$$
\delta_j=X_j b,\qquad X_j=(1,(t_j-c)/B).
$$

In days the implied epoch correction is $D(b_0-cb_1/B)$ and the
short-period correction is $D(P/n)b_1/B$. The two errors are coupled.
For covariance $C_b$, timing variance at cycle $j$ is
$D^2 X_j C_b X_j^\top$, including the cross term.

Fit only quarters through 11. At each event remove a separate line from
the observed loss $y$, the exposure-averaged short profile $H(x-\delta)$
and its shift derivative $-H'(x-\delta)$. Here $x$ is time relative to the
submitted event in units of $D$. For the resulting profile $u$ and
derivative $v$, write

$$
a=\frac{u^\top y}{u^\top u},\qquad
g=v-u\frac{u^\top v}{u^\top u},\qquad
r=\frac{g^\top y}{a g^\top g}.
$$

This is a local timing step after fitting a separate depth $a$.
Projecting out $u$ removes changes explained by depth alone. The
[finite-exposure timing calculation of Price and Rogers](https://arxiv.org/pdf/1408.4124#page=3)
motivates keeping the integrated derivative even for very sharp dips.

Use intervening events with both squared norms $u^\top u,g^\top g>0.3$
and $a\|u\|>3\sigma$. The differenced noise scale $\sigma$ excludes
anchor windows of radius $1.7D$. For each event set $s$ to the larger of
$\sigma/(a\|g\|)$ and the scaled median absolute deviation of the timing
steps across events. Set $w=\min(1,2.5s/|r|)/s^2$, with full weight at
zero. From $b=0$, repeatedly solve

$$
(X^\top W X)\,\Delta b=X^\top W r.
$$

Cap each update at 0.1 durations in maximum fitted displacement on
used events. Stop for a proposed change below 0.0001 durations there.
Abstain if this takes more than 12 evaluations, fitted moves exceed
0.35 durations, fewer than six events or four quarters support an
update, or any timing normal matrix has condition number above $10^6$.

## Carrying uncertainty into the extra depth

Take the joint estimate $\theta=(b_0,b_1,\ell)$ with $\ell$ the median
of $\log a$. At the last step freeze support and weights and repeat
the linear solve deleting one early quarter at a time. Propagate each
deleted step $\Delta b$ into the remaining log depths **before** taking
their median, using the derivative

$$
\frac{\partial\log a}{\partial\delta}
=\frac{g^\top y/a-u^\top v}{u^\top u}.
$$

From the $K$ resulting three-vectors form the jackknife matrix $J$
as $(K-1)/K$ times their centered sum of outer products.
Use a noise floor $F=LL^\top$ with blocks $(X^\top W X)^{-1}$ and
$\pi s_a^2/(2m)$ for $m$ events. The latter uses the Gaussian median
approximation with $s_a$ the larger of the scaled log-depth deviation
and median $\sigma/(a\|u\|)$. Diagonalize
$L^{-1}JL^{-\top}=V\Lambda V^\top$ and set

$$
R=LV\sqrt{\max(I,\Lambda)}V^\top .
$$

The maximum acts on diagonal entries. Then $C=RR^\top$ dominates both
$F$ and $J$ in every direction. Its leading block is $C_b$. Quarter
deletion captures some coherent variation but can miss changes
correlated across quarters.

Evaluate $\theta+Rz$ at 13 points. Give the center weight $2/5$.
Give each of the 12 vertices of a regular icosahedron of radius
$\sqrt{5}$ weight $1/20$. The directions are cyclic permutations
of $(0,\pm1,\pm(1+\sqrt{5})/2)$ normalized to unit length. Symmetry
cancels odd powers. The second moments are one, the marginal fourth
moments three and mixed square moments one. Thus the rule integrates
all polynomials through degree five under a standard trivariate
Gaussian. Robust fits and support cuts can be nonlinear beyond this
approximation. Abstain if any point moves a retained event by more
than 0.4 durations, changes amplitude by more than a factor two,
or leaves a block unsupported.

At each point subtract only the **difference** in predicted short loss

$$
e^\ell\,[H(x-\delta_j)-H(x)]
$$

from the photometry. Refit both blocks with the original templates,
timestamps, local lines, timing projections and noise scales. Recompute
event weights and slow depth drift. This estimates how much of the
extra would remain if the short train followed the early prediction.
The center depth estimate is shared across events for this correction.

Let $d_k$ hold the two fitted excesses and $s_k$ their conditional
standard errors at point $k$ with weight $w_k$. Use the same points in
both blocks so correlated clock errors are preserved.

$$
\bar d=\sum_k w_k d_k,\quad
A=\sum_k w_k(d_k-\bar d)(d_k-\bar d)^\top,\quad
T=A+\operatorname{diag}\left(\sum_k w_k s_k^2\right).
$$

Report $z_i=\bar d_i/\sqrt{T_{ii}}$. For context also report
$(z_1+z_2)/\sqrt{2+2\max(0,\rho)}$ with $\rho$ from $T$, giving no
bonus for negative correlation. This is a sensitivity calculation.
The early measurements inform both timing and depth, the clock was
selected from competing peaks, and the shapes remain fixed. These
scores have no assumed false-alarm probability.

## When to hold

Require **all** of the following.

* At the last usable event in the late block, the absolute predicted
  shift minus three timing errors exceeds the old 0.09-duration bound.
* The center shift improves the fit at two thirds or more of late
  intervening eclipses. Compare $\max(0,u^\top y/\|u\|)$ before and
  after shifting, equivalent to comparing residual sums of squares
  with free nonnegative depth. Require at least three comparisons
  across two quarters with both squared profile norms above 0.3.
* The late excess plus twice its variation from timing and amplitude,
  $\bar d_2+2\sqrt{A_{22}}$, is below half the submitted late excess.
* The late score falls below the original 1.25 minimum.

These conditions can withhold a review in the experiment. They cannot
establish that an individual star has only one physical signal.

## Check on the closed sample

On [retired row 216](../rivals/Residuals.md), the final retained event
was predicted to arrive 0.199 durations later than submitted. All nine
late intervening events fit better. On the pure control the fitted late
excess fell from 693 to about 14 ppm and the late score to 0.13.
On the version with a faint added signal, the same predicted shift
left about 442 ppm and a late score of 3.90. Only the pure version
received a hold. Substituting a five-point Gauss–Hermite rule on each
of three axes gave scores of 0.13 and 3.87 and the same decisions.
This is a numerical check on an example used to develop the method.
