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
days. These are modelling choices, not empirical error guarantees.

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
