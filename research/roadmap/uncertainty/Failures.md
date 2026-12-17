# Where the six checks were wrong

This analysis followed the single reveal. The recorded [decision](report.json)
is final. These cases are now development examples.

## Separating the measured depth

We can remove the most recently added signal in the simulation, which
is impossible with an unexplained real dip. Keep the submitted period,
phase, profile, noise weights and projection fixed. Apply the
[original linear contrast](../lattice/attribution.py) separately to
the light curve before the last addition and to the change in that
curve. Use the same quarter normalizations throughout. Each pair sums
to the originally measured excess, up to rounding. Negative terms are
possible because the contrast subtracts intervening eclipse depths.

Here are the [components](breakdown.json) in parts per million. The
numbers refer to zero-based rows of the [anonymous votes](votes.jsonl).
On faint versions the starting curve already contains the simulated
short train. On controls the starting curve is the original photometry.

| Row and version | Early starting | Early added | Late starting | Late added |
|---|---:|---:|---:|---:|
| 72 faint | 119.3 | 498.7 | 229.5 | 442.5 |
| 140 faint | 94.4 | 639.6 | −173.2 | 653.7 |
| 338 constant control | 217.1 | 583.7 | 244.4 | 568.2 |
| 338 varying control | 214.8 | 575.5 | 244.3 | 593.4 |

## Two real additions withheld

Among 42 searched faint versions with an injected divisor of two,
the expanded search correctly recovered 19. These include both lost
signals. Two cases cannot establish the loss rate for this subgroup.

**72, timing.** The last short eclipse was misaligned by +0.204
submitted durations. The early prediction of −0.221 corrected that
to −0.017. All eligible intervening events in the late block fit
better. But the late adjusted excess retained only 21% of its original
value and fell to a score of 0.80. The known faint addition contributed
442.5 of the original 672 ppm. Predicting short-event centers accurately
does not guarantee an unbiased estimate of how much light to subtract
during coincident eclipses. The correction holds the long profile
fixed and uses an estimated common short depth and shape.

**140, quarter dependence.** Omitting quarter 15 left 72% of the late
information but 36% of the measured extra depth. The retained support
fell to 0.52. The joint early and late data contained a real injected
addition. Other contributions reduced the late contrast by 173 ppm.
The [working-model union bound](Coverage.md) for a sensitivity flag
was as high as 0.2804, and the seasonal test did not trigger. This
example argues for showing a reviewer the sensitivity.

## A strong false call from two ordinary periods

**338** triggered in both ordinary versions. The same star also took
both off-target slots in the primary queue, on its constant control
and an incorrectly recovered faint version. There was no accepted
extra call in its unmodified photometry.

The fitted short period matched an entry in the [Kepler Eclipsing
Binary Catalog](https://keplerebs.villanova.edu/about) to within 0.02%.
The submitted long period $P$ comprised 41 fitted short cycles.
The simulation independently added a narrow train with step $s$
and width $d$. Relative to this train the nearest integer was 18, with

$$
(P-18s)/d=-0.1873,\qquad D/d=5.03
$$

where $D$ is the search width. At long cycle $j$ the offset is an
initial phase plus $j(P-18s)$. Narrow events can therefore slide
through broad windows on successive cycles. In both early and late
blocks the added short train supplied most of the apparent long excess.

The [rival search](../rivals/Short.md) tests exact divisors with the
same width. On the constant control it ranked divisor 38 first
(score 8.76 on seven usable comparisons). Divisor 18 scored 2.42 on
ten. Neither had enough late support for a separate check. The
[joint fit](Physical.md) retained strong apparent residual support.
A fit allowing different widths and a small period mismatch is a
testable next idea. Its extra freedom would need a new blind trial.

## Two remaining stress cases

In both alternating cases (rows 244 and 341), parity was identified.
The adjusted early and late scores were 3.89 and 2.21 on 244, and
3.22 and 4.46 on 341. They still met the residual-support rule.
Neither diagnosis changes the count.

The [post-reveal script](breakdown.py) checks the private input
digests and reproduces the depth and period comparisons. The votes
carry the remaining guard and timing diagnostics. The false call on
338 arose in modified photometry and supplies no basis for reporting
a new source.
