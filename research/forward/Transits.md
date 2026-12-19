# When will the next transit happen?

Can two early visits predict a third, years later? This is a conditional
timing test on known, relatively deep transits. We also publish future
predictions before opening the archived third visit. No classifier,
observing request or promotion depends on these outputs.

## Eligibility fixed before fitting

Use the [NASA archive's single-reference PS rows](https://exoplanetarchive.ipac.caltech.edu/docs/API_TD_columns.html).
An initial availability query included modern catalogue fields. Those
values are excluded from the inputs. No epoch comes from the catalogue.
The historical query against [TAP](https://exoplanetarchive.ipac.caltech.edu/TAP/)
is

```sql
select pl_name,tic_id,pl_orbper,pl_trandur,pl_trandep,sy_tmag,
       pl_pubdate,ra,dec,pl_refname
from ps where tran_flag=1 and disc_year<=2017 and pl_pubdate<'2018-01'
and pl_orbper>1 and pl_orbper<9 and sy_tmag<13 and pl_trandep>0.5
order by pl_name,pl_pubdate
```

Keep the last available ADS reference dated through 2017 with a 0.5–7
hour duration and a TIC identity. Use the reference's period and duration.
Modern stellar IDs, coordinates and brightness can affect enrollment.
Use the [MIT two-minute lists](https://tess.mit.edu/public/target_lists/2m/)
and MAST product manifests through sector 96. Take the first and last
visits at least 28 sectors apart and the first intermediate visit at
least 12 sectors from either end. A missing product cannot be replaced.
[Enrollment](enroll.py) removes prior TIC matches and proximity to
previously studied positions (six arcminutes) and field centres (24
arcminutes). The private inventories are a best-effort exposure check.
They cannot rule out every prior pixel or shared detector effect.
The [27 selected stars and product names](roster.json) are public.
No full light curve or private exclusion database is redistributed.

Fit only visits one and two. Bind their checksums, all forecasts and
the scoring implementation before downloading visit three. Check TIC,
sector, native cadence, HDU checksums and time system. Use positive,
finite PDCSAP flux with positive finite uncertainties and zero flags.
Require 6,000 samples and 15 days per visit. Use [TESS barycentric
times](https://heasarc.gsfc.nasa.gov/docs/tess/Target-Pixel-File-Tutorial.html)
in TDB, with BTJD = BJD − 2,457,000. No topocentric UTC conversion.

## Three corrections to the same box fit

1. **Box baseline.** Use the [joint detector's first-curve branch](../joint/clocks.py)
   on two TESS visits. Its internal K label denotes the primary series
   here. Three frequency offsets and three durations compete at the
   historical period. Put the resulting epoch near the data midpoint.
2. **Period only.** Apply the [previous 189-node fit](../physical/Periods.md)
   on its canonical period branch, keeping the box midpoint fixed.
   This isolates the effect that passed the injection experiment.
   The supplied planet period means harmonic selection is outside scope.
3. **Joint.** Move period and epoch together with that same posterior.
   If the fit lacks evidence keep the box for both corrections.
4. **Individual timings.** Regress separate transit centres against
   integer cycle count, with correlated errors as described below.
   Use the box if either training visit supplies fewer than two events,
   cycles are not strictly increasing or their discrepancy exceeds
   one quarter of a cycle. Report fallbacks. A missing box excludes the
   host from all paired comparisons.

## Timing regression and extrapolation

For an early event at time tᵢ set nᵢ = round((tᵢ − t₀)/P₀) using
the historical period P₀ and first measured centre. Subtract the rounded
mean cycle from n to obtain m. Fit a line to the residuals from the
historical clock in **minutes**, with design X = [1, m]. If σᵢ is the
formal timing error in minutes, assume covariance s²V with

    Vᵢⱼ = (σᵢ² + 1) 1[i=j] + 1[sector i = sector j].

The two unit variances are working assumptions. The first allows
individual timing jitter. The second permits an entire sector to shift
together, limiting what many transits in one visit can teach us about
the slope. For a flat coefficient prior and s² distributed as inverse
gamma with shape 2 and scale 2,

    C = (XᵀV⁻¹X)⁻¹
    b = C XᵀV⁻¹ y
    R = (y − Xb)ᵀ V⁻¹ (y − Xb)
    ν = 4 + N − 2

Completing the square in b and integrating out s² yields a Student
predictive distribution. At a new cycle with x = [1, m], the centre
correction is xb. Its predictive scale squared for a measured event
in a new sector is

    (4 + R) / ν × (C₀₀ + 2m C₀₁ + m² C₁₁ + 2 + σ_new²).

The cross term matters when the reference epoch is away from the
weighted centre. For future windows use zero measurement error and
retain both jitter terms. For coverage against the later measurement
include its formal variance. These marginal 90% intervals assume
a correct cycle count, linear motion and the specified noise law.
They do not cover unknown period evolution or arbitrary timing variations.

## Blind measurement and decision

Find the phase independently in each sector with Astropy box least
squares at the historical period and 85% of the historical duration.
Remove a running median about twice the duration. Then fit each event
to the original flux using the existing [two-minute integration and
local trend model](../round-eleven/timing/clocks.py). It tries three
ingress fractions, requires continuous sampling, depth at least eight
formal errors and timing uncertainty at most two minutes. Shared
template biases remain possible. Later fits receive no early predictions.
Use one common event number rounded from the historical period about
the early box pivot. Transform each model's epoch to that numbering.
A competing method cannot erase a whole-cycle miss by rewrapping.

Require at least two successful later measurements for a host. Take
each host's median absolute time error. Compare period versus box,
joint versus box, individual versus box and individual versus joint.
Require 80% of the roster and at least 20 hosts, one-sided paired sign
p ≤ 0.01 ignoring ties within 0.000001 minute, at least one minute
improvement in the cohort median, no worse 90th percentile and no
increase in host or event misses beyond ±15 minutes. Four comparisons
give a union bound of 0.04 under independent fair host signs under the
null. Shared sectors can violate independence. Report interval coverage
both by event and averaged equally by host. Do not assign independent
trials to transits on the same star.

The experiment measures accuracy conditional on a measurable event.
Data gaps, failed fits and unsampled epochs provide no
evidence of a missed planet. None of these historical comparisons alone
allows promotion. A future observed sample is still required.
