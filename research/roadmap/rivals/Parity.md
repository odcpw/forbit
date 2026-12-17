# Could alternating eclipse depths explain the extra dip?

A binary can look like one short train if its two eclipses occur half
an orbit apart. A longer period that selects only the deeper eclipses
can then appear to carry an extra dip. Comparing odd and even depths
is standard in [Kepler vetting, Appendix A.4.1.4](https://arxiv.org/pdf/1710.06758#page=51).
Here the question is narrower. Can eclipses **away from the proposed
long times** predict that pattern, and is there still extra depth when
we compare like eclipses?

The [guard](parity.py) only places a hold on an existing extra call.
It cannot choose another period or identify a binary by itself.

## When the observations cannot settle it

Let $j$ count steps of the inferred short period $P/n$ from the long
epoch. Call $j$ an anchor if $n$ divides $j$. Missing eclipses retain
their cycle numbers. Write $s_j=(-1)^j$ and consider the depth model

$$
d_j=b(j)+s_j a(j)+D\,\mathbf 1\{j\bmod n=0\}+\epsilon_j.
$$

Here $b$ is the common component, $2a$ the local gap between primary
and secondary depths and $D$ an extra loss at anchors. For $n=2$,
the anchor column is exactly $(1+s_j)/2$. With identical shapes any
$D$ can be absorbed by adding $D/2$ to both $b$ and $a$. Even
perfectly sampled depths cannot distinguish them. Record
`identified=false` and abstain. For larger divisors, actual coverage
still determines whether both comparisons are possible.

## Two local comparisons

Keep the frozen [joint fit](../joint17/Methods.md) divisor and early
shape. Use its exposure-averaged short template projected off a local
line and the first timing derivative. For projected template $h_j$,
loss vector $y_j$ and block noise scale $\sigma$, take

$$
d_j=\frac{h_j^\top y_j}{h_j^\top h_j},\qquad
e_j=\frac{\sigma}{\|h_j\|}.
$$

Keep template energies above 0.3. For each center find the nearest
earlier and later **non-anchor** events of the requested parity, at
most eight short cycles in either direction. Both must lie in the
same early or late block as the center. With indices $l<j<r$ set

$$
w=\frac{r-j}{r-l},\qquad C_j=d_j-wd_l-(1-w)d_r.
$$

These weights reproduce every affine trend at $j$, even with unequal
spacing. Under locally affine $b$ and $a$, ignoring noise,

* Opposite-parity neighbors give
  $C_j^{\rm opp}=2s_j a(j)+D\,\mathbf 1\{j\text{ is an anchor}\}$.
* Same-parity neighbors give
  $C_j^{\rm same}=D\,\mathbf 1\{j\text{ is an anchor}\}$.

The second comparison removes both the trend and alternating component.
If the interpolated curve $b\pm a$ has second derivative bounded by
$K$ per cycle squared, its interpolation error is at most
$K(j-l)(r-j)/2$. This is why the bracket span is limited. Quarter
jumps, changing shapes and phase offsets can break the smooth model.

Use $\sqrt{e_j^2+w^2e_l^2+(1-w)^2e_r^2}$ for a working error. Overlapping
brackets reuse observations. No independence or calibrated false-alarm
probability is claimed.

## A prediction locked on early controls

Summarize each quantity by its median within the **center's quarter**,
giving each quarter equal weight. Controls are non-anchors with opposite
brackets. Anchors require both brackets. Each time block needs at least
three control quarters and two anchor quarters. Otherwise abstain.

For quarter summaries $x$ and their corresponding median working
errors $u$, report the dimensionless support

$$
Z(x,u)=\frac{\sqrt{Q}\,\operatorname{med}(x)}
{\max(1.4826\operatorname{med}|x-\operatorname{med}(x)|,
\operatorname{med}(u))},
$$

with $Q$ the number of contributing quarters. On non-anchors let
$x$ summarize $s_j C_j^{\rm opp}$. Freeze $A$ at **half** its early
median to allow a weaker contrast later. Require $A>0$ since anchors
at even divisors always select even eclipses.

A positive prediction $A$ beats zero under squared error exactly
when $x>A/2$, since $x^2-(x-A)^2=A(2x-A)$. Require in **each** block

* control support at least 3 and this gain in at least 75% of control quarters,
* median signed opposite-parity contrast above $A/2$ on anchors and a
  positive median $s_j$ in at least 75% of anchor quarters.

The latter condition guards against calling a balanced mix of primary
and secondary eclipses a systematically deeper subset. It matters for
odd divisors. Protect the original call if **either** block retains
a median same-parity anchor residual above $A/2$ or residual support
at least 2. Hold only if alternation repeats and this residual check
finds no support. The thresholds are working choices. Weak additional
eclipses on a binary can still be held.

## Retired development checks

On the [retired comparison](../lattice/Failures.md), 429 tracks had
eligible expanded calls. The guard held all seven versions of row 364
and no others. That star was already known to have a half-period
ambiguity. Of the other tracks, 32 had $n=2$ and five lacked coverage.

We also reused 138 searchable backgrounds among the first 140 retired
rows. We supplied long clocks, varied the divisor from 4 to 64, changed
the secondary width and phase, and included smooth timing changes.
Of 322 alternating-only examples flagged by the joint fit at secondary
depth ratios 0.60, 0.80, 0.90 and 0.97, this guard held 254. With
secondary ratio 0.70 and an additional simulated dip it held one of
121 faint calls and zero of 127 strong calls. We tried four-cycle
brackets and a three-anchor minimum before widening to eight cycles
and requiring two anchor quarters to improve coverage. These examples
informed the design. They cannot measure blind performance.
