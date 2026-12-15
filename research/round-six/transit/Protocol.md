# Guarded transit recovery across seven fixed CoRoT backgrounds

**Prospective specification, 15 December 2026.** This is a new mechanism experiment. The LRc03 trial stays closed. The 448 round-five backgrounds have been examined only for availability and sampling. We inspected the catalogue supply to plan an expansion. This specification precedes downloads of additional light curves, any hidden signals or scores.

## Population and intervention

Use the [round-five collector](../../round-five/transit/collect.py) from commit a2120e6 and that reserve's frozen salt, metadata and order. Continue the same round-robin selection to exactly 175 files per run, checking the initial 448 as an exact prefix. Each of LRa03, LRa04, LRa05, LRc04, LRc05, LRc07 and LRc08 supplies the first 150 eligible hosts in that order. Never backfill outside the 175. Record unavailable files and use the unchanged ID, FITS, time coverage, old-field and inter-host rules. Hold out positions within 360 arcseconds of the earlier and refreshed station positions, reservations, previous individual controls and other round-five studies with measured coordinates. Retain the broad Kepler field exclusion. The 180 arcsecond rule applies between CoRoT hosts. Require distinct IDs and no earlier CoRoT IDs. Fail closed for a missing run, insufficient sample, changed code or data, or a joint power bound below 90%.

Condition on these exact telescope backgrounds. Each star receives a fresh independent simulation seed. Take only the natural single and natural pair from the [unchanged generator](../../round-three/blind/population.py). Both scenes have the same primary. Each is scored in isolation at supplied clocks by the frozen [separated and guarded votes](../../round-four/adaptive/standalone.py), SHA-256 `4bcac3c66e4ce348ae50a278f3af9b1853dbaa3d11ab0564d202f13f54a57b71`. No adaptive fits across hosts. Commit the inputs and hidden key before anonymous scoring and the decisions before opening the key. No exclusions after generation. Missing cases invalidate the run. No interim looks, threshold search or retries on fresh seeds.

## Decision

Count one recovery per host only when a method accepts the pair and rejects the matched single. Let G and L be gains and losses of guarded against separated recovery. Let K count all guarded single acceptances. Require both conditions on the entire sample and again on **each of seven subsets omitting one observing run**. A single failure blocks the experiment. There is no choice among subsets.

* **Improvement.** Require 3^G ≥ 40 × 2^(G+L). For a host let X be +1 for a gain, −1 for a loss, 0 otherwise. The evidence product E = ∏(1 + X/2) has expectation at most 1 under average expected gain minus loss ≤ 0. Independence of simulated draws conditional on fixed data factors the expectation. The arithmetic–geometric mean inequality bounds it by (1 + mean E[X]/2)^n. Markov's inequality gives an upper bound of 1/40 for a false pass.
* **Single-event safety.** Require K ≤ 0.02n − 1 and the lower tail at K of Binomial(n, 0.02) ≤ 0.025. This controls false passing under average acceptance ≥ 2% for independent, heterogeneous Bernoulli probabilities by [Hoeffding's comparison, Tang & Tang theorem 2.1](https://arxiv.org/pdf/1908.10024#page=2) and binomial monotonicity. It measures acceptance on planted singles at supplied clocks.

The conclusion requires the intersection of all conditions. If any one null holds, the probability of clearing all checks is bounded by that check's size. No separate confirmatory claims on subsets. These correlated checks are never treated as eight independent replications.

## Planning power

Assume each run averages ≥ 6% gains, ≤ 1% losses and ≤ 0.2% guarded single acceptances, as in round four. These are hypothetical design rates. Under the same conditional independence, Markov applied to E^−t and the arithmetic–geometric mean inequality bound the chance of missing the improvement threshold by

    40^t × [1 + 0.06(1.5^−t − 1) + 0.01(0.5^−t − 1)]^n,  t = 0.7.

For a single-event cutoff k ≥ 0.002n the other side of Hoeffding's comparison bounds failure by the upper tail above k of Binomial(n, 0.002). Use a union bound over all 16 failures. Neither host homogeneity nor independence between checks is required. The bound is conservative. Include a sensitivity calculation at a 5% gain rate without changing admission.

A pass supports an experiment on unknown clocks using another fresh sample. It cannot authorize deployment, specialist contact or a discovery claim. This test concerns random simulated signals on these particular backgrounds. Shared instrument errors remain fixed, so the test makes no population claim about new runs or new instruments.
