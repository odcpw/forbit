# When is the period wrong?

A strong dip every eight days is compatible with a four-day train if
we missed the intervening events. The same eight-day fit could combine
real dips sixteen days apart with fluctuations halfway between. Moving
a correct eight-day period by just a few minutes can also put a later
observation in the wrong window.

The [clock resolver](periods.py) takes one existing, unflagged Kepler
nomination. The host and its review rank stay fixed. The comparison
changes only the submitted period. It cannot rescue a missed host or
identify a planet. A missing nomination stays missing.

## One calendar for all hypotheses

Take the winning [Kepler box fit](../joint/clocks.py) with period P,
epoch E and duration D. Try a half or double period only when a Kepler
fit lies within one duration of accumulated drift over the K span L
at that ratio. To test the half-period case also require P ≥ 8D so
the extra event windows can be separated. Keep the original period
for spans shorter than two P.

Index the proposed events by j at times tⱼ = E + jP/2. The hypotheses
use the following sets.

| Period | Events predicted |
|---|---|
| P/2 | Every j |
| P | Even j |
| 2P, first parity | j divisible by four |
| 2P, second parity | j equal to two modulo four |

If P/2 is ineligible, visit only the even j. Assign each cadence to its
nearest potential event. Use a fixed radius of 2.1D or half the spacing,
whichever is smaller. Mask boundary ties. The same data and local noise
model are used throughout. An event omitted by an explanation has zero
predicted dip. A gap has zero weight for all explanations.

For midpoint C, let the bank period before the box search be P₀.
At each timing node (a,b), shift every predicted centre to

    t′ⱼ = C + (tⱼ − C)(P₀/P + bD/L) + aD.

Here a is the phase correction at C. The slope b changes the period
continuously on a scale D/L. Anchoring at C reduces the extrapolation of
the epoch adjustment, and centering b at the proposed period accounts
for the coarse drift search already applied by the box fit. Use a
discrete Gaussian quadrature with a in −4 through 4 divided by 12,
b in −10 through 10 divided by 12, and scales 0.16 and 0.28 respectively.
Normalize the product weights over all 189 nodes.

## Compare the measurements between shared dips

For each event, use positive fractional loss y and the existing
cadence-discounted inverse variance weights W. Profile a local line out
of y and the model. In units of D, the common shape at distance r from
a shifted centre is clip(4(0.625 − |r|), 0, 1). This trapezoid is a unit
box smoothed by a quarter-width box. It approximates the edges and is
not a limb-darkened exposure model.

With times x in units of D centered on their local weighted mean and
shape h, the projected information for one window is

    Iⱼ = hᵀWh − (hᵀW1)²/(1ᵀW1) − (hᵀWx)²/(xᵀWx).

The linear score is Sⱼ = hᵀWy after removing the line from y.
Require at least five cadences, weighted time variance above 0.01 and
Iⱼ larger than 10⁻⁷ of the weight sum. A failed window contributes zero.
For a common positive depth d and any event subset A the log likelihood
relative to no dip is

    d S − d² I/2,   S = Σⱼ∈A Sⱼ,   I = Σⱼ∈A Iⱼ.

This is why a strong shared event cannot by itself distinguish P
from P/2. At fixed d, their difference contains **only odd j**.
Integrating over d also uses the shared events to constrain the depth
predicted for the intervening windows. Unobserved intervening windows
cannot disfavor the longer period.

Integrate d under a half-normal prior of scale 0.01 in fractional flux
using the [positive-amplitude integral](../design/Rivals.md).
For z = S/√I and s = 0.01√I this gives H(z,s), the log ratio in that
derivation. Use zero when I vanishes. Sum exp(H) against the timing
weights, then take the logarithm. Require positive log evidence and
at least two informative windows at the highest-weight posterior node.
If the original train fails, keep its incoming period.

## Choosing a clock

Report the mean slope under timing weights proportional to the prior
times exp(H). Transform the fitted P by P₀/P + E[b]D/L, then apply the
selected period ratio. The mean minimizes squared period error within
each branch. A multimodal timing distribution can still make that mean
unrepresentative.

A switch to P/2 must improve the K log evidence by more than log 3.
Each 2P parity must beat log 6. This gives equal prior weight to both
harmonic families and favours retaining the current period. Reapply the
existing physical flags at the proposed harmonic. If both clocks have
a sensitive later visit, subtract any advantage of the original clock
in the [repeat diagnostic](../design/Rivals.md). Later data can prevent a
switch but cannot initiate one. Choose the largest positive remaining
gain, or retain the locally refined original.

This is a conditional period estimate. The search already selected the
host and timing region. Red noise, depth evolution, eccentric binaries,
unresolved blends and genuine timing variations can invalidate a
common-depth clock. Equal eclipses can be physically indistinguishable.
These weights do not give calibrated probabilities of an orbit.
