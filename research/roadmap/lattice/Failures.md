# What made the same five stars fail twice?

**Post-reveal diagnosis.** These are the same false calls in both
period policies. The expanded rule never changed a period on a pure
or varying control. Both controls contain a short simulated eclipse
and no simulated extra dip. The original star can have its own signal.

All five stars failed both controls. This is five host failures and
ten tracks. The analysis below cannot change the [decision](Protocol.md).

## Splitting a fitted excess

Take the sealed period, phase, duration, fitted short divisor and early
shape from the actual control. Keep the same timestamps, quarter
normalization, robust weights, timing projection and local drift fit.
Write $f_0$ for the untouched flux, $f$ for its injected counterpart
and $b$ for the median of the **injected** series within each quarter.
In parts per million the measured loss splits exactly as

$$
y=10^6(1-f/b)=
\underbrace{10^6(1-f_0/b)}_{\text{background}}+
\underbrace{10^6(f_0-f)/b}_{\text{added short train}}.
$$

Let $T$ remove local lines and timing tangents, then multiply by
the square root of the fixed event weights. Let $A$ be the similarly
transformed short template times its drift columns, and $g$ the
transformed extra-depth template. The coefficient of the latter is

$$
r=(I-AA^+)g,\qquad
\hat d=\frac{r^\top Ty}{r^\top r}
      =\hat d_{\rm background}+\hat d_{\rm added}.
$$

[The diagnostic](attribution.py) fits this dense least-squares
projection independently of the production of the original coefficient
by a Schur complement. The two contributions summed to the recorded
excess within relative tolerance $10^{-6}$ in all 20 blocks, before
rounding the published contributions.

| Anonymous row | Early background | Early added | Late background | Late added | Assigned shorter period |
|---:|---:|---:|---:|---:|---|
| 49 | −115 | 1,560 | −79 | 1,280 | Wrong |
| 59 | 2,397 | 102 | 2,509 | 188 | Matches |
| 99 | 148 | 2,523 | −18 | 2,736 | Wrong |
| 209 | 7,515 | 31 | 5,346 | 32 | Matches |
| 364 | 5,481 | 6 | 3,817 | −3 | Wrong |

These are pure-control values in ppm, rounded to whole numbers.
[Both controls](attribution.json) show the same split. Row numbers
start at zero in [the anonymous votes](votes.jsonl). Each recorded
pair lists background first.

* On **49 and 99**, the chosen long period was close to a multiple of
  the injected step, but the inferred divisor gave the wrong shorter
  period. Ordinary injected eclipses supplied most of the apparent
  excess in both time blocks.
* On **59 and 209**, the short period was right. The original
  photometry supplied over 90% of the apparent excess in every block.
  Even the correct shorter clock can coincide with another variation
  that survives both halves of the observation.
* On **364**, the original photometry alone also triggered an extra
  call. The assigned short period matches half the period of an object
  at the same KIC in the [Kepler Eclipsing Binary Catalog](https://keplerebs.villanova.edu/about)
  within the same 0.02% tolerance. Alternating primary and secondary
  eclipse depths are a plausible explanation. This is a catalogue
  cross-check on reused observations.

The split is linear **after** fixing the selected design. The weights,
shape and choice of clock were learned on a mixture. Removing either
component and rerunning could change all three. The background term
can contain stellar activity, blends and instrument effects. These
numbers do not identify a physical source. The added component is known
only in an injection study, so subtracting it on an unknown star is
not an available detection strategy.

The next useful comparison would let several short periods compete
with the extra dip, including alternating eclipse depths. Give each
explanation the same opportunity to predict unseen quarters. Test on
fresh controls with unrelated variation and two overlapping trains.
Keep these five stars for development only.
