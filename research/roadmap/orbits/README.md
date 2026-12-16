# How much does the timing pattern tell us?

**Roadmap 18 · Keep both forecast scores as diagnostics.** On simulated
follow-up visits, using one timing offset for the whole visit helped
when that assumption held. A gradual clock drift reversed the result in
all seven source groups. At equal overall coverage the joint score made
fewer mistakes on the baseline panel, yet found 15 fewer planted pairs
than the independent score. This does not support a search change.

See also [the continuous-depth alias calculation and Lean proof](Contrast.md) for the narrower identification question in 05.

## Forecasts

The [frozen design](Protocol.md) reuses 1,050 already revealed early
forecasts and simulates **1,088,124 observable bins per scenario**. All
bins contribute within each host. The two log forecasts have exactly the
same one-bin probabilities, so their Brier scores agree by construction.
Joint log loss can distinguish them because it scores the entire pattern.

| Simulated pair | Joint minus independent log loss, nats/bin | Groups favouring joint |
| --- | ---: | ---: |
| Shared shift | −0.009504 | 7 of 7 |
| Linear drift | +0.010590 | 0 of 7 |
| Half duration | +0.001538 | 0 of 7 |
| One damaged block | −0.006387 | 7 of 7 |
| Two damaged blocks | −0.004476 | 7 of 7 |

These contrasts use the refitted two-clock forecast on all hosts.
On shared-shift truth the early refit lowered mean Brier from 0.044465 to
0.044361 (six groups improved), and joint log loss from 0.169053 to
0.167763 (all seven improved). The original trial still has 791 pair
proposals, 757 correct two-clock recoveries under both timing fits and 49
hosts with control alerts. The simulation changes none of those outcomes.

## What the decision cap hides

For each stress the same 525 enrolled hosts have pair truth and 525 have
controls. Each score must decide on 525 of the 1,050 and abstain on the
rest. Each cell reports **correct decisions / correct pairs / false second
calls**. Subtract the first and third counts from 525 for mistaken pair
rejections. No accepted pair failed the original clock match in these panels.

| Pair readout | Brier | Independent log | Joint log |
| --- | ---: | ---: | ---: |
| Shared shift | 499 / 250 / 17 | 507 / 251 / 9 | 515 / 236 / 0 |
| Linear drift | 471 / 179 / 33 | 487 / 207 / 27 | 513 / 181 / 0 |
| Half duration | 279 / 6 / 27 | 304 / 10 / 43 | 493 / 121 / 0 |
| One damaged block | 485 / 208 / 28 | 492 / 217 / 23 | 515 / 211 / 0 |
| Two damaged blocks | 444 / 153 / 33 | 470 / 180 / 36 | 510 / 186 / 0 |

On the shared-shift panel the joint score decided 279 controls and only
246 pairs. It answered just 27 of 175 primary-only cases. The independent
score decided 265 controls and 260 pairs. Its nine false second calls all
came from 21 answered primary-only cases. A global decision cap leaves
room for a method to favour easy controls. Zero simulated errors on chosen
controls provides no survey-wide false alarm guarantee. The controls share
the positive case's **early** proposal and differ only in later observations.

**Roadmap 05.** Equal alternating eclipses matched a half-period train
within 10⁻⁸ ppm at all tested offsets and exposures. Their physical
identity stays unresolved. The alias column in the [record](results.json)
checks false claims of a second independent clock. It cannot establish an
orbital period for an equal-eclipse system. This finite witness adds no
continuous-parameter separation guarantee.

## Offline replay

Run from the repository root with NumPy and SciPy installed.

```sh
python -BI research/round-ten/trial/record10.py
python -BI research/round-ten/seasons/transfer.py
python -BI research/roadmap/orbits/study.py
```

The first two commands verify the previous trial and timing commitments.
The third checks both ledger hashes, simulates the visits and compares
the full result with [results.json](results.json). Group rows follow the
listed source groups, each with 150 enrolled hosts. Paired contrasts
are host means within groups followed by equal group weights. Each
`by_group_decided_correct` entry gives decided and correct counts. The
same hosts supply all scenarios. Neither bins nor repeated scenarios are
independent replications. This exercise spent no fresh blind sample.
