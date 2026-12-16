# Does the early timing fit transfer to the southern sample?

**Secondary analysis specified during the blind scan on 16 December 2026, before seeing any southern results.** This question was added after the primary [trial registration](../trial/Protocol.md). Its results cannot change any trial vote or trigger promotion.

Use the exact [early timing model](orbit.py) and [event extraction](ledger.py) from [the northern development replay](https://github.com/odcpw/forbit/commit/f562392c2bc1a5623b3c329bb0a8096df19f333d). Keep the proposals of the unfiltered joint search fixed. Neither the activity veto nor the exploratory differential model selects the sample. Use the first two sectors only. Forecast both trains near day 65. A missing proposal is a miss. When a clock has insufficient timing estimates use its original ephemeris as in the northern study.

Count a success only if both periods match to within 0.1% and both events nearest day 65 match to within five minutes, allowing either assignment order. Compare the original joint search and early refinement on all 1,050 planted pairs. Report paired gains and losses. Also recount the original half-duration endpoint under both methods. The clocks are persistent artificial injections on real backgrounds. The known answers allow extrapolation checks without a third visit.

The station must commit the refined predictions before the custodian retrieves any search decisions or opens the assignments. Preserve primary commitments and the original denominators. This descriptive timing test has no role in the registered activity score.
