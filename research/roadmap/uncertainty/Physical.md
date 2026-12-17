# How much of the extra dip survives a joint fit?

Three separate tests can miss a mixture. For example, an oscillation
can explain some of the extra depth while another eclipse train
explains the rest. Subtracting fitted curves one at a time can also
count the same light twice. The [joint check](physical_fit.py)
estimates their amplitudes together with the putative extra signal.
A hold only requests more scrutiny of that signal. The submitted
periods and depths stay fixed in the original search.

There is precedent for [fitting nuisance components and transits
together in K2](https://doi.org/10.1088/0004-637X/806/2/215).
Here the alternatives are specific to the eclipse problem. We also
need the uncertainty in the **difference** between two fits of the
same light curve.

## One model selected early

Keep the submitted long period $P$, epoch, duration, divisor $n$
and short eclipse shape. Freeze the following alternatives using
quarters through 11.

* Allow a depth difference between even and odd short cycles whenever
  $n>2$. For $n=2$ the equal-shape parity contrast is
  [unidentifiable](../rivals/Parity.md). Omit that term. A pass at
  $n=2$ leaves this ambiguity open.
* Include the best [separate train](../rivals/Short.md) of period
  $P/m$ if its early contrast score reaches 3. This admits weaker
  rivals than the standalone hold rule. Use the submitted epoch,
  duration and short eclipse shape. The off-anchor events also
  constrain its amplitude.
* Reconstruct the [early frequencies](../rivals/Background.md) from
  the samples outside all short windows, including harmonics under
  the same rule. Use a sine and cosine at each retained frequency.

Fit the same model in each time block. Amplitudes can differ between
blocks, and oscillation amplitudes can change each quarter. There is
no search of late frequencies or late choice between explanations.
If there are no alternatives, abstain.

## Which rows contribute?

Use the [previous event windows](../joint17/model.py) within 1.7
durations of short centers. In each usable window $j$, remove the
local intercept, slope and first timing derivative from the
exposure-averaged short template to get $b_j$. As in the original
projection, ignore a detrended derivative with squared norm at most
$10^{-12}$. Keep $\|b_j\|^2>0.3$. Require at least two anchor events
($n$ divides $j$) and three other events in each block.

Apply $L_j(v)=b_j^\top v/\|b_j\|$ to the data and every predictor.
It removes the same local trends from both. Under independent
equal-variance errors the projected noise retains the variance of
one exposure. Compression discards shape information orthogonal to
$b_j$. In particular the gross estimate below can differ from the
original robust measurement.

At the event rows fit

$$
L_j(y) = D g_j + \|b_j\|
   \left[B_j^\top c + a(-1)^j\right]
   + r L_j(H_m) + L_j(F)^\top u_{q(j)} + \epsilon_j .
$$

Here $g_j$ is the projected fixed extra template (unit width,
ingress fraction 0.20) on anchors and zero elsewhere. $B$ interpolates
a common depth linearly in time, with equally spaced knots and
the smaller of $\lfloor\mathrm{span}/90\,\mathrm{days}\rfloor$
and one segment per three non-anchor events. Zero segments means a
constant. $H_m$ is the second train and $F$ the Fourier basis.
Remove terms absent from the early model.

Append all samples **outside** the short windows in quarters with at
least 100 such samples when a Fourier or second train term is present.
These rows see only a quarter intercept, $r H_m$ and $F^\top u_q$.
For median-centered side flux loss $y_i$ in ppm, use weight
$\min(1,6s/\max(1,|y_i|))$ with $s$ the quarter's scaled median
absolute deviation floored at 1 ppm. Give all rival pulse samples
and all normalized event rows weight one. No cadence appears twice.

Center the side data and predictors by weighted means, scale by square
root weights and compress the sides by a thin QR factorization of
predictors **and response**. Keeping the triangular factor preserves
all inner products. Stack them with that quarter's event rows.
Project the local Fourier columns out of the stacked response and all
remaining columns. Omit those local tones if the side count falls
short, the largest singular value is zero or the smallest is below
one tenth the largest. Fitting the global columns to these residuals
solves the simultaneous least-squares problem because each quarter's
tone coefficients minimize its own residual sum of squares at any
fixed global amplitudes.

## Paired uncertainty

In the compressed coordinates before profiling the tones write $g$
for the extra template, $X_0$ for the common depth basis and $X_1$
for that basis plus every included alternative. Extend event-only
columns by zeros on side rows. With $M_X=I-XX^+$ define

$$
u_i=\frac{M_{X_i}g}{\|M_{X_i}g\|^2},\qquad
D_i=u_i^\top y,\qquad
\Delta=D_0-D_1=(u_0-u_1)^\top y .
$$

$D_0$ is gross excess, $D_1$ the remaining excess. The solver uses
relative singular cutoff $10^{-9}$. Abstain if the profiled template
energy is at most $10^{-5}$ of its input energy in either solve
(after tone elimination for the joint solve), or a fit fails.

For fixed full-rank models $u_1$ is orthogonal to $X_0$ and
$u_1^\top g=1$. Hence $u_0^\top u_1=\|u_0\|^2$ and

$$
\|u_0-u_1\|^2=\|u_1\|^2-\|u_0\|^2 .
$$

Under white errors in these coordinates, multiplying by $\sigma^2$
gives the variance of the change. Adding independent variances would
miss their covariance. The reported variance ratio
$\|u_1\|^2/\|u_0\|^2$ measures the precision cost of allowing the
alternatives. A perturbation exactly along $g$ changes both estimates
by the same amount, leaving $\Delta$ fixed at fixed design and weights.

For $v=u_1$ or $u_0-u_1$, use the joint residual $e$ and group
whole quarters in a second scale estimate,

$$
s(v)^2=\max\left(
10^{-12},\ \hat\sigma^2\|v\|^2,\
\sum_q\frac{(v_q^\top e_q)^2}{\max(0.1,1-\ell_q)}
\right),\quad
\ell_q=\frac{\|v_q\|^2}{\max(10^{-20},\|v\|^2)}.
$$

The adjacent-difference estimate $\hat\sigma$ is the original block
noise scale. The last term increases the allowance for quarters with
high influence. QR operates within quarters, preserving these inner
products. Both $u_1$ and $e$ are already orthogonal to fitted tones.
$u_0$ still acts on the original event rows.

## Decision and limits

A hold requires all the following, before rounding. Combine paired
early and late scores by their sum divided by $\sqrt 2$.

1. In each block $D_0$ exceeds half the original fitted extra depth.
2. Both retained fractions $D_1/D_0$ are at most $2/3$ and their
   mean is at most $1/2$. Nonpositive gross depth is ineligible.
3. Both changes $\Delta/s(u_0-u_1)$ reach 2 and their combined
   score reaches 4.
4. The residual lacks replicated support. Preserve it if both
   $D_1/s(u_1)$ reach 1.25 and their combined score reaches 3.5.

These are diagnostic scores. Selection, data-dependent weights,
unmodeled timing changes and a small number of quarters preclude
a calibrated tail probability. Amplitudes are signed linear
coefficients. A good fit cannot establish a physically admissible
orbit, isolate a source in blended light or eliminate a genuine
additional eclipse. This calculation propagates amplitude
uncertainty conditional on the chosen clocks, shapes and frequencies.

## Development on the closed sample

On the [retired trial](../rivals/) this check assessed 1,064 of 1,084
expanded extra calls. It abstained on 20 cases at $n=2$ and held
664 calls. All 404 correct faint and strong recoveries remained.
It held both ordinary control calls on row 14 and 39 of the 40
remaining stress calls, including all three overlapping trains.
Row 380 retained support after adjustment. The surviving alternating
case retained only about 8% of the excess in both blocks, yet its
residual scores of 3.51 and 2.08 preserved it. These outcomes informed
development. They cannot provide independent validation.

A separate numerical check used all five pure-control failures and
four stress examples. Across their 18 blocks the compressed solver
and an explicit fit with per-quarter intercepts and sine and cosine
columns agreed to within $10^{-8}$ ppm in both estimates and both
error scales, applying identical conditioning rules.
