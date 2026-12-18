# 17 · When should we trust the second search?

A retrospective development test. We know the [previous results](README.md)
and chose this question because of them. On 23 of 26 backgrounds where
masking gained a correct long period with both signals present, it lost
the *same* long injection in isolation. Here we test a cheap explanation
before considering any new searches. Does the fitted short period still
predict dips outside the first long candidate?

## Freeze one comparison

Reuse all 100 previously assigned backgrounds in their four versions,
including missing cases. Keep both proposals, all fits, the short clock,
the verification outcomes and the original thresholds fixed. Each
procedure can return one proposal. Never use the planted period to
decide which points to keep. On the 339 cases with a second search,
compare four choices.

1. Always keep the original.
2. Always use the second search when available.
3. Switch only with support for the short period in the early data.
4. Apply the same check after excluding samples within 1.25 fitted
   durations of each **original long proposal** center. Exclude them
   from both the dip and the local baseline samples.

Reuse the [previous early threshold](../extended/recount.py), the
[station depth calculation](../../../station/vetting.py) and the two
quarter-cycle shifts. Use quarters through 11 only. Require a positive
average depth in both apertures, a PSF score of at least six, and a
score strictly higher than at both shifts. Keep the original choice
if any of the three measurements is unavailable. The two apertures
share light. These scores are diagnostics on data that picked the
clocks, not independent confirmations. The shifts are here evaluated
early so late data cannot choose between proposals.

Commit the method and input hashes, compute decisions without the
answer key, seal them, then align them to the published host rows.
Use the same [six checks](Protocol.md#decisions) on each comparison
with the original. No threshold adjustments or replacement hosts.
Count individual gains and losses as well as net changes.

Prefer the simpler check if it passes and exclusion does not improve
either correct recovery count without worsening any recovery or alert
count. If neither passes, stop both. If only exclusion passes, keep
it as a hypothesis. Even success only justifies designing a fresh
comparison with independently generated dips, realistic depth ratios,
equal review capacity and a separately measured false-alert rate.
No production changes or outreach.
