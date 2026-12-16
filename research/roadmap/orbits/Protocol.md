# Roadmap B · Experiments 18 and 05

This is a scoring diagnostic. All early forecasts and planted clocks are
[already public](../../round-ten/trial/README.md). Their [refits](../../round-ten/seasons/README.md)
used early data. Future observations below are simulated from the planted
clocks. The original proposals on the planted pairs stay fixed even when
we simulate a control. This asks what later evidence can do for a proposed
pair. It cannot estimate the false alarm rate of a search.

## Freeze before simulation

Use all 1,050 rows in ledger order, including nonproposals. Use PCG64
seed 1805. Simulate days [57, 83) in complete 30-minute exposures.
Exclude days [69, 71) and drop 10% of six-hour blocks independently.
Use equal weight per remaining bin within a host. Never select windows by
predicted events. Each train causes a 400 ppm box deficit scaled by its
fractional exposure overlap. Deficits add. A readout is one if deficit
plus independent 150 ppm Gaussian noise exceeds 300 ppm. A single shared
timing offset moves the whole visit by −45, 0 or +45 minutes with weights
1/4, 1/2, 1/4. Use the same observation mask, offset and uniforms across
counterfactuals.

For each raw and refitted proposal, compare two forecasts.

* Both proposed clocks occur.
* There is no second independent clock. Equal prior weights go to empty,
  either clock alone and either clock with equal alternating eclipses
  every half period. Mix over the entire visit, including offset.

Score three losses per observed bin. For state s with prior w and
probability q of a positive readout in bin i, let p be the weighted
mean of q across states. Brier averages (p − y)². Independent log loss
averages negative log Bernoulli probabilities using p. Joint log loss is

    −log Σₛ wₛ ∏ᵢ qₛᵢ^yᵢ (1 − qₛᵢ)^(1 − yᵢ) / number of bins

where division follows the logarithm. The two log forecasts have **identical**
marginals. Only the joint forecast ties the state across the visit. No
proposal gives the empty forecast on both sides and an abstention.
Report host-paired loss changes within each of the seven source groups
and average groups equally. Reused groups and simulator draws supply no
new independent calibration.

## Falsification and decision accounting

Compare pair truth, linear timing drift from −90 to +90 minutes across
the visit, halved true durations, and one then two damaged observed
six-hour blocks. Damage replaces the most informative blocks for the
planted pair (greatest integrated deficit energy) by empty-sky readouts.
Controls are empty sky, planted primary alone and its half-period alias.
Check that equal alternating eclipses and that half-period clock agree
on every observed exposure at every shift. Keep their identity unresolved.

Use one balanced panel per pair stress. For each group preassign 75 rows
to pair, 25 each to the three controls by seeded shuffle, reused across
scores and stresses. In each panel rank absolute refitted loss differences
and take the largest 525 across 1,050 hosts, breaking cutoff ties by row.
A positive rival-minus-pair loss chooses pair. Zero offers no decision.
If fewer than 525 differ, fail the comparison. Report control false
seconds, mistaken rejection of the pair and wrong clocks among pair calls.
A correct pair must also satisfy the original two-clock day-65 matching
rule on the underlying clocks. Shift, drift and damage perturb the readout
only. Report correct decisions per enrolled group as well as mistakes per
decision. Preserve the original early two-clock and control counts.

This is a measurement study. No threshold, test selection, blind release,
production promotion or change to the existing geometric bound in 05 follows.
