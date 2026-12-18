# Independent visits for row 1

The watch service already holds 11 TESS sectors for the coordinates
in the archived screen. This is an independent instrument and a
retrospective analysis. These sectors could already have been examined
by other work. Freeze the predictions and check available samples
before measuring brightness for this study.

Use the [previous timing model](../independent17/audit.py) and its
hold-one-event-out fits. The initial search clips deep flux losses.
For the primary forecast apply that timing model to the untrimmed
[vetting samples](../../../station/vetting.py) after quality and error
cuts and normalization per quarter. Include the original search clock,
the original timing refit on the clipped data if available, all
successful omissions, and the two formal two-standard-error endpoints.
Always report unsuccessful fits. The endpoints are sensitivity checks,
not calibrated coverage bounds. Keep the phase and duration chosen
from the early Kepler secondary search when predicting secondary visits.
Do not adjust these times with TESS flux.

For each sector verify the archived checksum, sector, sky position and
time convention. Use quality-zero samples with finite times. Check
both predicted events with the same criteria as the previous study.
Within 1.6 durations of the center require at least 70% of the nominal
core exposure count and at least 0.6 durations of samples on each
side beyond 0.75 durations. Keep gaps, no-overlap cases and partial
windows in the tally. Evaluate the response of the nominal filter
to unit signals at the alternative times. This step cannot say whether
a dip was seen. Later measurement also needs a source model and a
sensitivity test in this crowded field.
