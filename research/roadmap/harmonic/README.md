# If the long period is a multiple of a shorter one

A star that dims every three days also dims every 90 days. The longer
forecast can pass a second observing season even if it skips 29 events
in each cycle. This experiment asks what the *intervening* observations
can establish and what an automatic rejection could erase.

## Decision on 17 December 2026

**Keep every long-period candidate eligible for independent follow-up.**
Only 103 of 128 Kepler backgrounds had usable coverage in every arm,
below the locked minimum of 110. The depth check also misses faint
additional signals. We made no live change.

On 80 backgrounds the rule identified the correct shorter train and
called it a repeat. Adding an extra half-depth dip at each long-period
time changed **all 80** calls to extra depth. Adding a tenth-depth dip
instead left **58 of the same 80** marked repeat. This paired breakdown
was calculated after opening the labels. It illustrates why a positive
diagnostic must never automatically erase the longer signal.

| Added to each of 128 light curves | Insufficient coverage | Simple repeat warning | Repeat after depth check | Extra depth | Unresolved contrast |
|---|---:|---:|---:|---:|---:|
| Nothing | 22 | 0 | 0 | 0 | 0 |
| Long train alone | 22 | 0 | 0 | 0 | 0 |
| Short train alone | 24 | 102 | 80 | 1 | 21 |
| Short plus 50% extra at long times | 24 | 102 | 0 | 95 | 7 |
| Short plus 10% extra at long times | 24 | 102 | 62 | 6 | 34 |
| Long and displaced short trains | 20 | 0 | 0 | 0 | 0 |

The last three columns partition the simple warnings. Supported cases
without a warning had weak anchor or intermediate evidence. The simple
rule found the correct divisor on all 102 warned pure short trains, but
also warned on **all 102** corresponding strong additions. Requiring
depth agreement surrendered 22 correct repeat calls to avoid those errors.
It falsely reported extra depth on one pure short train.

The guarded recovery counts in increasing multiplier bands were 14, 22,
20 and 24 out of 32 each. The recovery and large-addition safety tails
were 0.00296 and 0.00508 under the protocol's working binomial assumptions.
Neither overrides the failed coverage requirement. The safety endpoint
excludes the deliberately faint additions inside the ±25% depth band.
Their 62 repeat calls remain a concrete risk.

All 128 stitched products passed identity and checksum checks. Seven
had fewer than 10,000 usable samples, one had fewer than 3,000 in one
time window, leaving 720 of 768 tasks at intake. The operator's later
coverage audit found four more hosts without early long-period support,
eight without late long-period support and five without enough later
intermediate events for the selected divisor in at least one arm.

[Protocol and roster commitment](https://github.com/odcpw/forbit/commit/1249c8a3b77a9bddc12541924ce853d0755493a1)
preceded retrieval. Two CPU runs on different machines produced identical
anonymous prediction files. The [prediction digest](https://github.com/odcpw/forbit/commit/e76ff849f1e84000061a7517f9d0ef52855aef6b)
was public before joining the answers. One team controlled both steps.
The injections give exact long-period geometry to the diagnostic. Real
ephemeris errors and archive selection can change its performance.
The [22 actual alerts](../extended/README.md) motivate this test and
remain outside its synthetic recovery counts.

## Why scan multiple divisors?

Let the long period be P, the true spacing P/n and a rival spacing P/r.
In one long cycle the rival has r − 1 interior events at jP/r. Exact
alignment with the true train requires nj divisible by r. Write
g = gcd(n,r). The interior solutions are j = k r/g for 1 ≤ k < g.

* Exactly g − 1 events line up. If r does not divide n, g ≤ r/2, so
  fewer than half of the rival's interior centres line up.
* If r divides n, **all** those centres line up. For a true 54-fold
  alias, testing only divisors 2, 3, 6, 9, 18 or 27 can produce perfectly
  repeated intermediate dips while still missing the fundamental spacing.

This ideal identity motivates a robust median and a preference for
well-supported trains. It offers no guarantee with finite durations,
timing errors, uneven sampling, intrinsic variability or missing phases.
A deeper dip precisely at every long-period centre can coexist with
the shorter train. The [diagnostic](diagnostic.py) checks depth agreement
as a second requirement before calling a repeat. The [protocol](Protocol.md)
states the thresholds and errors deliberately probed.

## Reproduction

From this directory use Python 3.11+, NumPy and SciPy.

```sh
python -BI score.py | cmp - report.json
```

The [anonymous decisions](votes.json) contain one row per background.
The key n gives the true multiplier. For each arm, null is unavailable.
Otherwise the entries give the selected multiplier, training summary and
held summary. Each summary lists anchor and intermediate event counts,
their respective quarter counts, standardized depths, minimum standardized
margin to the equivalence boundaries and standardized excess anchor depth,
in that order. Score decisions use five-decimal rounding. Band rows in
[the report](report.json) give inclusive endpoints, correct recoveries and
hosts with harmful calls. Missing count keys are zero.

Operator replay additionally needs Astropy and the private files. The
source snapshot, secret and selection stay outside Git along with the
light curves, task identities and answer key. Use an isolated work
directory containing the original pool, secret, selection and optional
verified cache. The acquisition step uses [MAST KBONUS-BKG](https://doi.org/10.17909/7jbr-w430)
stitched photometry. A changed upstream file requires comparison of
the receipts before any replay claim.

```sh
python -BI prepare.py "$work" prepare
python -BI score.py --packet "$work/packet" --jobs 4
```

Compare the output digest pair with [the seal](seal.json). For the original
study only the anonymous packet was transferred to the scoring machine.
To repeat the join in a disposable copy without an existing votes file,
copy the sealed `predictions.json` to the private work directory and run
`python -BI prepare.py "$work" reveal`. A different secret or sample
constitutes a new study.
