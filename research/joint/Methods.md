# Does adding an instrument improve the choice of period?

The original screen supplies candidate periods. This experiment tests a new
way of choosing among those periods. Both arms use identical code on the
first band. The joint arm can additionally use an independent time series.
The fitted time and duration are shared, with separate depths and scatter.
A screen is eligible with a first-band contrast of at least two noise units.
The joint arm can change the winning phase or duration before vetting.

For each proposed period scan three offsets (zero and ±0.04 days of
accumulated drift over 1,400 days). Try 0.10, 0.18 and 0.30 day boxes,
rounded to the phase grid, up to 20% duty cycle. At each phase use the
difference d between the weighted means of the adjacent background and
the central box. Within each segment subtract its median and floor its
reported error at the robust scatter. Cap individual excursions at 15
noise units. Downweight rapid readout below a typical spacing of 0.032
days. These are modelling assumptions. The errors still need empirical calibration.

Let A and B be summed inverse variance inside and beside the event.
The precision I = AB/(A+B) is zero if either interval is empty. Compare
a downward step of unknown depth against zero under a half-normal prior
of scale s = 0.01 in fractional flux. Under the independent normal
approximation, completing the square gives the log likelihood ratio
integrated over depth

    r = s² I
    z = d sqrt(I r / (1+r))
    L = (z² - log(1+r))/2 + log(2 Φ(z))

Sum L over instruments at the *same* phase. Empty windows contribute
zero. Subtract log(9 × period / width) to discourage a large phase
search. This approximate trials penalty and the correlated local noise
make the maximum a ranking score. It is unsuitable as a probability of a
planet or a survey significance.

For each period keep one winning fit. Flag negative or zero score, evidence
concentrated in fewer than 1.6 effective primary cycles (inverse sum of
squared positive fractional contributions), or a >5 noise unit alternating
depth, opposite-phase dip or centroid displacement. The last is unknown
for the paired archive reductions. Flag a second band inconsistent by
over four noise units even allowing a factor-four depth reduction.
These alternatives identify suspect explanations. None identifies a
specific physical system or certifies its location. Rank unflagged fits
by the summed score and abstain if none survive.

**Decision fixed before simulation.** Use the [separately committed
challenge](Challenge.md) and [seed commitment](seals.sha256), with no
alterations after the forecasts. The comparison arm uses this same
shortlist procedure on K alone. The live production GPU and vetting
pipeline is a different comparison requiring a future blind sky test.
No catalogue targets, protected epochs or historic replay outcomes enter
these predictions. All subsequent historical inspection is development.

## What is worth reading next?

For each unflagged primary clock, predict a rectangular dip in each
available sector before consulting the second instrument's flux. Compare
the expected pattern with both a flat source and a competing period
(when available). Use the smaller of the two separations. The separation
for two Gaussian mean predictions with a free constant baseline is
half the weighted sum of squares of the difference after subtracting its
weighted mean. This is a conditional relative entropy in the assumed
model. It only measures whether the alternatives could be distinguished.

For scheduling use half the predicted depth, a uniform half-hour time
grid, and the larger of 0.1% and three times the median primary error.
Select the highest separation per original byte, restricted to one file
no larger than the earliest sector for that star. For the retrospective
pilot, the inventory already conditions on historical usable sectors.
It supplies dates and sizes, excluding measured depths and noise. The
planner sees only K, the first-band proposals and that inventory. The
reader that supplies them decompresses both bands from the same record.
Store the assignments and commit their hash before replay. Then fetch
the exact selected ZIPs from the local archive and compare the extracted
values to the retained records. No external transfer is required.

Compare realized timing leverage using actual times and weights. Count
any coverage with positive separation and nominal distinguishability
(2 × separation at least 9). Neither is an observed significance.
Correlated errors and timing drift can reduce both measures. Also
compare K and K+T nominations on the archived data. Period changes
above 0.1% are counted separately, without credit for correctness. No
labels or claims of independent detections are available from this
preselected sample. No follow-up budget changes on the station.
