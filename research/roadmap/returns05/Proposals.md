# Where did the early pair lose the reference period?

This is a retrospective audit of [the closed later-visit pilot](README.md).
The [original blind study](../blind/README.md) already counted absent
and losing fitted periods on its full sample. Here we trace the
earlier steps for the 227 hosts with later visits. The original
results are known. No new method is being tested or promoted.

Use the original 447 early input arrays. Send only the arrays,
existing fit records and expected forecasts to the replay.
Require exact reproduction of the full ranked period list, winner,
held-day score, margin and selected rival. Commit input and method
hashes before replay. Seal the replay before joining to the
reference periods. Keep identifiers, times, periods and arrays private.

## One loss per stage

Use the original one per cent tolerance. For each spectrum or
injection ask whether any candidate reaches the reference at each
successive stage.

1. Take the same four separated box-search peaks. Include the original
   period ratios, search range, clipping and 41 grid points per local
   search. First allow every such local grid, even ones skipped as
   duplicates.
2. Keep only grids actually scanned.
3. Take the best point of each scanned grid.
4. Keep the positive fitted models.
5. Keep the winner and the strongest distinct held-day rival.
6. Keep the winner alone.

Count the first stage without a match. These counts describe loss of
an opportunity. They cannot tell whether an eclipse was present or
the reference belonged to the signal being measured. Keep the main
spectroscopic group separate. Report the two synthetic cases and the
unaltered light curve for the same backgrounds, checking the unaltered
curve against its assigned injection period as a coincidence control.

## How often would the extra periods match by accident?

Continue the identical peak-spacing rule to 8, 16 and 32 peaks.
Measure only geometric coverage by the unpruned local grids. Do not
fit or rank any new model. At each stage also compare each host's
predictions with every *other* host's reference period in the same
group. Divide the total cross-host matches by the number of other
hosts to get an expected count under random reassignment with no
self-pairing. Each reference therefore has equal weight. This control
retains the period distribution but can break real correlations
between stars and observations. It is a diagnostic, not a null
distribution for a discovery claim. Do not pick a new peak count
from these results.
