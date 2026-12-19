# Recovering a missing clock

The [generator](generate.py) sees only the first instrument's time
series and the initial period bank. It leaves the bank in order and
appends at most three periods in 0.8–90 days. It receives neither the
later light curve nor any truth labels. The exercise asks if new
proposals can rescue a source missed by the original screen.

## Two ways to propose a period

Let B be the time span in days. For each of the first eight input periods
P, try P/2, 2P, P/3 and 3P. Also try P(1 + s/B) for s equal to ±0.12,
±0.24 and ±0.48 days. This parametrization approximately fixes the
accumulated timing change across B, independently of P.

For a clock unrelated to the initial bank, look for individual losses.
Use the centered fractional flux and working precision from the
[first screen](../joint/clocks.py). Approximate each exposure by an
interval centered at its sample time. Its length is the smallest of
the median cadence and the two adjacent spacings, using the one
available spacing at an endpoint. Thus exposures have disjoint
interiors and large gaps add no flux. At each sample center and for
each of the three nominal durations, integrate the weights and weighted
flux over one central box and two adjacent boxes of the same duration.
Weight a fractional exposure by its overlap fraction. Prefix sums
evaluate a box by subtraction at its two edges.

For left, center and right means m and precisions W use

    z = [(m_L + m_R)/2 − m_C] / sqrt(1/(4W_L) + 1/W_C + 1/(4W_R)).

Require two or more exposure ends per box. Fractional samples near
a boundary can appear in two means and neighboring flux errors can
correlate. The denominator is a working scale. Keep at most ten local
events with z ≥ 2.5, in descending order, at least 0.40 days apart.

From the strongest five events, take pairs separated by Δ ≥ B/5. A
period compatible with that pair has the form p = Δ/n for a positive
integer n. Try every n in range. For every *other* event j, let r_j
be its absolute distance to the nearest predicted center, using the
first event of the pair as the epoch. Compute

    V(p) = Σ min(z_j, 6) [max(0, 1 − r_j/h) − h/p],    h = 0.10 day.

The triangular kernel integrates to h over one period since p ≥ 2h.
The subtraction centers a vote under uniform random phases. The two
anchor events cannot vote for their own fit. The actual observing
window can concentrate phases, so this is a proposal heuristic.

Consider the maximum V and the maximum of
V / sqrt(max(1, E/(mp))), where E is the sample count times median
cadence and m is the retained event count. This second criterion
discounts short clocks predicting many more observed dips than voters
available. Require raw V > 1. Drop proposals within 0.055 days of
accumulated drift of an existing clock. Process bank-derived suggestions
first, then pair-derived suggestions by descending raw support.

## Require support in the full series

Fold the complete series at each proposal in ceil(p/0.025) bins.
At each possible starting bin and nominal duration, round the width
to whole bins and require the period to span at least five widths.
Here observations enter the bin containing their center. Combine the
two flanking intervals. With subscripts i for the central interval
and o for the combined flanks, use

    Z = (m_o − m_i) sqrt(W_i W_o / (W_i + W_o)).

The maximum Z over phase and duration must reach 5 for harmonics,
5.5 for shifted periods and 6 for the broader event-pair search.
A concentration check then subtracts the largest single-cycle
contribution to that Z. Specifically, split the two weighted sums in
the numerator by cycle, grouping both flanks with their central event.
Keep the chosen template, denominators and normalization fixed and
require the remaining score to reach 2.5. A full refit after deleting
an event could give a different answer.

Among survivors keep the highest full scores, requiring more than
0.15 days of accumulated drift between added periods. The downstream
screen still has to fit and vet them. The same data informed timing,
the bank and the choice of the largest score. None of these thresholds
provides a survey false-alarm probability.

Sparse visits can make distinct clocks indistinguishable. In an
engineering fixture with seven days of observations every 92 days, a
25.121-day injection was missed and a 69.08-day alias was proposed.
A few strong events can crowd weaker ones out of the anchor set. Weak
signals without a related input clock or individually measurable dips
are particularly difficult for this procedure.
