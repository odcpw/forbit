# How much shape information survives a 2:1 ambiguity?

Suppose an eclipse repeats at $P/2$ and every second event is deeper.
[Comparing odd and even eclipses](https://arxiv.org/pdf/1710.06758#page=51)
can detect the difference. Its cause is ambiguous. The extra signal
at period $P$ always coincides with one parity, so [depth alone](../rivals/Parity.md)
cannot separate it from a deeper primary eclipse.

The [shape diagnostic](ratio.py) asks a narrower question. Do the
measurements repeatedly contradict **one symmetric pulse per event**?
It can detect a displaced shoulder. It never changes a vote or
attributes the light to a particular source.

## A family with an exact blind interval

Use positive flux loss. Within each [accepted event window](../joint17/model.py)
let $x$ be time in submitted durations from the predicted center.
Allow a separate model for every eclipse,

$$
y_i=a+b x_i+f(|x_i-c|),\qquad |c|\le0.75,
$$

where $f$ is nonnegative and nonincreasing with distance from the center.
Depth, duration and ingress are free. This permits many shapes that
would have different impact parameters in a physical fit. It also
allows profiles that no pair of stars can produce. A constant exposure
average preserves this ordering. For a symmetric pulse $h$ and positive
$x$, the derivative of its box average is proportional to
$h(x+w/2)-h(x-w/2)\le0$ for exposure width $w$.

**Two pulses with the same center add to a member of the same family,**
even with different durations. A finite set of samples hides some
displaced pulses too. The distance order of $x_i<x_j$ flips only at
their midpoint $m_{ij}=(x_i+x_j)/2$. If no midpoint lies strictly
between two centers in the allowed range, both profiles obey the same
weak ordering about an interior center. Ties at either endpoint give
equal values for that pulse. Any positive mixture respects the common
ordering, so a single radial profile can interpolate all the samples.

For each anchor (the event at the long period), take the closest
strictly negative and positive pair midpoints, clipped at $\pm0.75$.
Intersect those intervals over anchors in a block to obtain
`blind_interval`. With a short pulse centered at zero, offsets in
that interval are **guaranteed** indistinguishable under this family.
Larger offsets can also be indistinguishable.

Even outside that interval, sensitivity can deteriorate rapidly. Let
two identical profiles $h(x)$ and $h(x-\delta)$ have depths $A,B>0$,
with both centers in range and $h'$ Lipschitz with constant $L$.
Compare with one pulse of depth $A+B$ centered at $B\delta/(A+B)$.
First-order terms in the two Taylor expansions cancel. The absolute
difference anywhere is bounded by $LAB\delta^2/[2(A+B)]$. For $m$
independent Gaussian samples of common noise scale $\sigma$, the
minimum Kullback–Leibler divergence to a single pulse thus satisfies

$$
K_*\le \frac{mL^2 A^2 B^2\delta^4}{8\sigma^2(A+B)^2}.
$$

The quartic bound requires smoothness. A sharp unaveraged box, for
example, lacks that guarantee.

## Exact fit with an arbitrary local baseline

Measure the smallest uniform change $\rho$ to the samples that makes
them compatible with the family. Subtracting a fitted line first
leaves this distance unchanged. For fixed $c,b$, order the values
$z_i=y_i-bx_i$ by increasing distance from $c$. A nonincreasing fit
within error $r$ exists exactly when every nearer sample obeys
$z_i+r\ge z_j-r$ for all farther $j$. Sufficiency follows by taking
the running maximum of the lower endpoints from far to near.
A free intercept can make the resulting profile nonnegative.

For each pair in time order define $d_{ij}=(y_j-y_i)/(x_j-x_i)$
and $w_{ij}=2/(x_j-x_i)$. The inequalities give one interval for
the unknown slope,

$$
\max_{m_{ij}>c}(d_{ij}-r w_{ij})\ \le\ b\ \le\
\min_{m_{ij}<c}(d_{ij}+r w_{ij}).
$$

Sort the midpoints once and check every distinct split intersecting
the allowed center range with suffix maxima and prefix minima. A tie
at the center requires both inequalities and can only restrict a
neighboring solution. Thus checking open intervals suffices. Event
selection already requires two samples beyond 0.8 durations on each
side, so both extrema exist. Test zero first, then bisect 40 times
between zero and half the data range. A constant is feasible at the
upper endpoint. The lower bracket determines decisions.

## How strong is a contradiction?

Use the block's [adjacent-difference noise estimate](../joint17/model.py)
to express each radius in noise units. For $M$ total samples in the
block's retained events take $u=-\Phi^{-1}(0.025/(2M))$. Under fixed
windows and Gaussian errors of known marginal scale, the union bound
puts every error within $\pm u$ simultaneously with probability at
least 97.5%. Distance to any set is 1-Lipschitz in its own norm.
Consequently the true radius for event $e$ lies between
$(l_e-u)_+$ and $h_e+u$ on that event of simultaneous coverage, where
$[l_e,h_e]$ brackets the measured radius.

For independent Gaussian errors, summing over anchors only, the
closest single-pulse model in each event obeys

$$
\frac12\sum_e (l_e-u)_+^2 \le K_* \le
\frac12\sum_e m_e(h_e+u)^2
$$

by the inequalities between Euclidean and maximum norms on $m_e$
samples. The reported `kl_min` and `kl_max` are working bounds in
nats. Upper bounds can be very loose. Estimated noise, correlated
errors and selection of the clock from the same data prevent any
survey-level confidence claim.

Require two or more distinct quarters of each parity in each block.
An anchor contradicts the family when $l_e>u$. Require contradictions
in at least two different anchor quarters and none in the intervening
events, **both through quarter 11 and again on
the later block**. No late period, template, width grid or threshold
is selected. The free center and line are nuisance parameters within
the same fixed family in both blocks. `resolved` means only that this
family failed repeatedly. Asymmetry, time-dependent contamination,
a center outside the window or correlated noise could also explain it.

## Development checks

On the [retired cohort](../uncertainty/), all 45 eligible 2:1 versions
(19 faint, 26 strong) had coverage. None resolved the ambiguity.
On faint rows 72 and 140 the largest later radii were 2.83 and 3.20
against cutoffs of 3.75 and 3.79. These observations cannot settle
whether a second source supplied the depth.

A separate pilot supplied the clock on 116 retired backgrounds. Of 115
usable pairs, none of the co-centered twins triggered and 47 displaced
shoulders did. The latter had offsets of 0.65–0.83 durations, widths
of 0.38–0.55 and depths of 0.40–0.65 relative to the main eclipse.
This bypassed the period search and measures conditional sensitivity.

An independent linear program enumerating radial orders on 32 small
windows agreed with the radius to within $10^{-8}$. Reflections and
arbitrary added lines preserved the answers. The upper bracket stayed
below $10^{-8}$ for 1,000 noiseless mixtures of three concentric
exposure-averaged trapezoids and 500 different-width pairs shifted
inside their guaranteed blind intervals.
