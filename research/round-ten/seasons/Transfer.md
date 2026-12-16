# Does the early timing fit transfer to the southern sample?

**Secondary analysis specified during the blind scan on 16 December 2026, before seeing any southern results.** This question was added after the primary [trial registration](../trial/Protocol.md). Its results cannot change any trial vote or trigger promotion.

Use the exact [early timing model](orbit.py) and [event extraction](ledger.py) from [the northern development replay](https://github.com/odcpw/forbit/commit/f562392c2bc1a5623b3c329bb0a8096df19f333d). Keep the proposals of the unfiltered joint search fixed. Neither the activity veto nor the exploratory differential model selects the sample. Use the first two sectors only. Forecast both trains near day 65. A missing proposal is a miss. When a clock has insufficient timing estimates use its original ephemeris as in the northern study.

Count a success only if both periods match to within 0.1% and both events nearest day 65 match to within five minutes, allowing either assignment order. Compare the original joint search and early refinement on all 1,050 planted pairs. Report paired gains and losses. Also recount the original half-duration endpoint under both methods. The clocks are persistent artificial injections on real backgrounds. The known answers allow extrapolation checks without a third visit.

The station must commit the refined predictions before the custodian retrieves any search decisions or opens the assignments. Preserve primary commitments and the original denominators. This descriptive timing test has no role in the registered activity score.

## Southern result

The timing improvement transferred to a different set of stars. No extra planted pair met the original recovery criterion. The five-minute comparison measures precision among existing proposals.

| Both components | Joint search | Early timing refit | Gains | Losses |
|---|---:|---:|---:|---:|
| Within half the planted duration | 757 | 757 | 0 | 0 |
| Within five minutes | 220 | 653 | 449 | 16 |

Of 1,050 trials, 259 had no joint proposal. On the remaining 791 stars the method could refit both clocks on 723, only one on 66 and neither on two. All seven groups improved on the five-minute measure.

| First sector | Original | Refit | Gains | Losses |
|---|---:|---:|---:|---:|
| 2 | 33 | 86 | 56 | 3 |
| 5 | 33 | 104 | 73 | 2 |
| 8 | 35 | 98 | 63 | 0 |
| 27 | 27 | 78 | 55 | 4 |
| 30 | 41 | 102 | 62 | 1 |
| 33 | 26 | 91 | 68 | 3 |
| 36 | 25 | 94 | 72 | 3 |

This verifies a forecast against synthetic clocks. The archive has two visits in this comparison. No third-visit flux or true period was supplied to the timing fit. A repeated, stable artificial signal is easier to forecast than many variable astrophysical sources. The trial did not test the precision of real telescope scheduling or establish a change in true planet yield.

[Question specified before disclosure](https://github.com/odcpw/forbit/commit/14bc9ae) · [Timing source](https://github.com/odcpw/forbit/commit/4a1f091) · [Refit commitment](https://github.com/odcpw/forbit/commit/1f19716) · [Anonymous timing estimates](timing.jsonl) · [Counts](timing-result.json)

## Verification

In this directory, run `python -BI transfer.py` to verify the original joint predictions, the timing commitment and the totals. Each line follows the corresponding [trial record](../trial/decisions.jsonl), giving the two updated period and epoch values where available and hashes for controls. A missing update leaves that component unchanged. The custodian can run `python -BI transfer.py fit "$COPY"` after a clean [GPU replay](../trial/README.md#reproduction) and compare its timing-seal.json with the published one.
