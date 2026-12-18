# Can a different visit earn a review slot?

Freeze the [population](Population.md), selectors, rankings and evaluator before
creating a new draw. No star, exposure or outcome from the station enters
the draw. Use 1,024 independent queues of four systems, with at most one
review per queue. This tests decisions **after** the initial period search.
A correct selection is a target with a period that accumulates at most
half an event width of error over 1,400 days. An empty slot scores zero.

## Paired comparisons

Every arm inherits exactly the same Kepler nomination or abstention
and the same proposed period. No nomination means zero transfer. Each
follow-up policy may buy one sector for each nominee, priced at no more
than that star's earliest sector. There is no carry-over. A policy can
use less than its ceiling. Prices in the blind simulation are modeled.
All methods see the same realization of a given star and visit.

| Policy | Visit | Ranking |
|---|---|---|
| K | none | first-instrument score |
| early | earliest | [previous selective update](../selective/Method.md) |
| chosen | information per MB | previous selective update |
| physics | earliest | [competing explanations](Rivals.md) |
| combined | [information per MB](Planner.md) | competing explanations |
| legacy | [fixed-template leverage per byte](../joint/visits.py) | competing explanations |

The previous selective method uses only its update for existing nominees.
Suppress its optional rescue for this test. Take the largest rank within
a queue, breaking ties by smallest opaque ID. No quantities from hidden
labels, unpurchased visits, or the other arms enter the decision.

## Decision rule

The main comparison is **combined vs early**. Also require the same gain
over K, since early itself failed to establish a benefit. In each comparison
require at least 32 additional correct slots and a one-sided exact paired
probability at most 0.025. If W and L are gains and losses among queues,
this is P[Binomial(W+L, 1/2) ≥ W], set to one for no discordance.
Under independent identically distributed queues with no improvement,
the conditional success probability among discordances is at most 1/2.

Require positive net gains and the same probability threshold for
**combined vs physics** (isolates visit selection), **combined vs chosen**
(isolates reranking), and **combined vs legacy** (tests whether the new
selector beats the earlier mathematical one). These are joint requirements.
Only a conjunction can pass. If any required effect is absent the chance
of rejecting every null is bounded by that test's level. Individual
secondary comparisons cannot independently license a change.

Against both early and K require no observed increase in false reviews,
control reviews, wrong periods on targets or unused slots, and no decline
in correct selections on faint targets or targets with weak earliest
follow-up. The two groups overlap. These sample safeguards do not
establish population noninferiority. Nomination counts are invariant
by design. Check every host's budget and original period.

Report the paired effect in slots and a conservative two-sided 95% interval
for the expected fraction gained. Compute a 97.5% Clopper–Pearson interval
for each of the two multinomial marginals W/N and L/N. Subtract opposite
endpoints. The union bound covers both together without assuming that
gains and losses are independent. Intervals are per contrast. Report
the interaction in correct slots as (combined − physics) − (chosen − early).
These diagnostics cannot override the gate.

## Custody and interpretation

Commit the seed digest before generating the cohort. Commit all visit
choices before generating the selected T measurements. Commit all ranks
before joining truth. Replay with the disclosed retired seed. Commitments
detect changes to files but cannot establish independent human custody.
This trial can at most justify a new prospective real-data test. No
production ranking, intake policy, publication or outreach is enabled.
A failure retires the draw and leaves unexamined sky positions untouched.

Separately apply the same choices to the previously used paired archive.
Use only Kepler and the stored sector identifiers, endpoints and sizes
to choose visits. This inventory was already filtered for successful
extractions. Compare cost, realized sampling and nominal sensitivity
under the old geometric diagnostic. Treat rankings and alternative
explanations on this sample as descriptive. There is no truth label.
