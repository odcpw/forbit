# How fast can light disappear on a giant star?

The [contact calculation](README.md#could-a-short-transit-on-the-giant-be-that-deep)
needs the true transit duration. Can we learn anything without it? Compare
a dip with its immediate surroundings. The star's size limits how far
the occulting disk can move in a few hours. Limb darkening limits how
much brighter its new patch of star can be.

In row 16 we measured **618 ppm** mean contrast. In the model below an
object of radius three Jupiter radii accounts for **at most 273 ppm**,
even allowing the midpoint of each event to move by four hours.
The large variation between events matters. We chose the windows after
examining this light curve. The signal was selected by a search over
many possible clocks. We cannot infer a companion radius, a detection
significance or even the source of the dip from this comparison.

## What we measured

Use the fitted Kepler clock in [the independent check](README.md).
For each event take the mean difference between the two shoulders
and the core in quarter-normalized flux. The core is within two hours
of prediction. The shoulders are four to seven hours either side.
At each core time interpolate linearly between the two shoulder means at
their mean timestamps. This cancels a local straight line and expresses
the contrast as a positive weighted average of shoulder minus core pairs.
Require four core points and three on each shoulder, all in one quarter.
Give each usable event equal weight.

Nine events qualified, ranging from −235 to +1,649 ppm. Dropping any
one gives a mean between 489 and 725 ppm. As context, shift the whole
clock by each of ±1 through ±60 days. Only ten of the 120 shifts support
at least nine events. Their means run from −361 to +95 ppm. They need
not cover the same quarters. This comparison does not repeat selection.

| Maximum midpoint error per event | Contrast ceiling at 3 Jupiter radii | Radius where the ceiling reaches 618 ppm |
|---:|---:|---:|
| 0 h | 250 ppm | 4.71 Jupiter radii |
| 1 h | 250 ppm | 4.71 Jupiter radii |
| 2 h | 252 ppm | 4.69 Jupiter radii |
| 4 h | 273 ppm | 4.51 Jupiter radii |

The last column inverts an upper bound. Matching it need not be feasible.
The bound applies to the **noiseless** contribution of one disk. A
different source in the aperture, correlated stellar variations, flattening
artifacts or selection on noise could all change the measured contrast.

## Assumptions

* An opaque circular disk passes a steady, radially symmetric star.
  The brightness follows a nonnegative quadratic limb-darkening law,
  nondecreasing from limb to center. Other light is constant.
* The orbit is circular with the fitted period. Use stellar radius at
  least 11.58 solar radii and total mass at most 3.19 solar masses, rounded
  from the most permissive catalogue combination and neglecting companion
  mass. These scenarios have no associated confidence level.
  A faster eccentric crossing or a different period can break the limit.
* The normalized flux preserves the physical loss apart from a constant
  scale per quarter. For radius ratio $k$ with $2k^2<1$, the relative
  loss never exceeds $2k^2$ under this family of brightness laws. Divide
  all contrast bounds by $1-2k^2$ to allow normalization by a noiseless
  quarter median as low as that. There is no such guarantee for arbitrary
  detrending or real noise.
* For each cadence allow any integration weights within 15 minutes of
  its timestamp. Give each event its own timing error in the stated
  interval. The fitted timings cannot guarantee even the four-hour case.

## Derivation

Let $z(t)$ be the projected center distance in units of stellar radius
at time $t$ from conjunction. Write $b$ for the minimum distance,
$A=a/R_*$ and $v=2\pi A/P$. Circular motion gives

$$
z(t)^2=b^2+(A^2-b^2)\sin^2(2\pi t/P).
$$

For a core time $x$ and a shoulder time $y$, the positive increase in
$z^2$ is at most $v^2[y^2-x^2]_+$ near conjunction. This follows by
differentiating with respect to $t^2$ and using $\sin u\le u$ for
$u\ge0$. The sampled offsets are well within a quarter orbit.
For an event use pair weights $w_{xy}$ summing to one and define

$$
H=v^2\max_{e\in\{-\epsilon,+\epsilon\}}
\sum_{xy}w_{xy}
\left[(|y-e|+0.25)^2-\big[|x-e|-0.25\big]_+^2\right]_+ .
$$

Here $x,y$ are now measured in hours from the fitted clock. For fixed
exposure offsets the difference of squares is affine in the common
timing error $e$. Taking a positive part and a maximum over offsets
preserves convexity. Thus the larger endpoint sum bounds the whole event.
The positive part also covers cases where the shoulder is closer to
conjunction than the core.

### Convert motion to flux

With $\mu=\sqrt{[1-r^2]_+}$, use the following profiles on the unit
star, zero outside. Define $d=\min(1,\sqrt H)$. Each right-hand side
bounds one event's mean contrast relative to the unobscured flux.

| Profile | Mean on disk | Bound |
|---|---:|---:|
| Uniform | 1 | $\min(k^2,kH/[\pi(1-k^2)])$ |
| $2\mu-\mu^2$ | 5/6 | $1.2 k^2(2d-d^2)$ |
| $\mu^2$ | 1/2 | $2 k^2d^2$ |

For uniform brightness, let $s=z^2$. In partial overlap the absolute
derivative of overlap area with respect to $s$ is the common chord
length divided by $2z$, or

$$
\frac{\sqrt{((1+k)^2-s)(s-(1-k)^2)}}{2s}\le\frac{k}{1-k^2}.
$$

The maximum is at $s=(1-k^2)^2/(1+k^2)$. Elsewhere the derivative
vanishes. Divide the area change by $\pi$ and cap it by $k^2$.

For the other profiles take a point $U$ uniform on the companion disk.
The squared stellar distance $S_z=|(z,0)+U|^2$ increases in stochastic
order with $z$. Indeed its cumulative distribution at $s$ is the
fraction of that disk inside radius $\sqrt s$, decreasing with center
separation. Couple the two distances by using the same uniform quantile.
For the outward move this makes $S_y\ge S_x$ pointwise and

$$
E(S_y-S_x)=z_y^2-z_x^2
$$

since $E S_z=z^2+k^2/2$. The loss difference is an integral over the
disk, so changing the coupling leaves it unchanged. Ignore inward moves
which give nonpositive contrast. Average also over pairs and exposures.
The mean positive squared-distance change is bounded by $H$. The change
in $\mu^2$ is at most the change in squared distance. The change in
$\mu$ is at most its square root. Jensen's inequality bounds the mean
of these changes by $d^2$ and $d$, respectively. Finally the increment
of $g(u)=2u-u^2$ over an interval of length $l$ in $[0,1]$ is at most
$g(l)$. Concavity gives a mean increment at most $g(d)$. Multiply by
$k^2$ and divide by the profile mean.

Any permitted quadratic $a+b\mu+c\mu^2$ has $a,b,b+2c\ge0$.
Thus its exact decomposition

$$
a+\frac{b}{2}(2\mu-\mu^2)+\left(\frac{b}{2}+c\right)\mu^2
$$

has nonnegative coefficients. Normalizing by disk
mean gives a convex mixture of the normalized profiles. The star has
one profile, so average each profile bound over events before taking
the maximum. The final normalization allowance applies to all three.

[Calculation](slope.py) · [Event contrasts and controls](slope.json).
With the same private snapshot as the main audit run
`python -BI slope.py "$snapshot" | cmp - slope.json` from this directory.
