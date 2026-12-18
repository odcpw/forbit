# Challenge the sparse repeat after reveal

The five faint ZTF cycles are already known. This check is exploratory.
Do not change any measured depth, membership, prediction or survey rule.
Use the same reference medians, propagated positions and quality cuts.
Test the main and secondary predictions separately at the Kepler refit
and the original timing, regardless of which looks better.

For each event and clock, divide one period into the largest integer
number of equal phase steps with spacing at least one event width.
Place one window at each step, starting at the prediction. Use the
same median of cycle medians as before. Exclude control windows with
any sample within 1.6 durations of any forecast of either event.
Count off-event windows that have at least as many occupied cycles
and at least as many cycles with multiple samples as the prediction.
Report how many equal or exceed the measured depth. These controls
can share nights, instrumental trends and longer variations.
Do not treat their rank as a probability of discovery.

For the primary also report every observed ZTF filter separately,
the range obtained by omitting one cycle at a time, and the range
of these statistics over the fixed Kepler omission forecasts.
Check astrometric separation, detection limit margin and image
diagnostics against the off-event measurements. Compare the same
predictions to any Gaia DR4 eclipsing binary or orbital solution and
record positional associations from SIMBAD without inferring novelty
from absence. Do not select a new period, filter or quality cut.
