# Four possible observations of the same star

This [synthetic population](population.py) asks how to spend the cost
of the earliest visit. Every star has four offers, with at least one
cheaper alternative. Different procedures see the same measurements
if they buy the same visit. The hidden measurements of another visit
cannot inform that decision.

## What the planner can know

The controller calls `host(seed, i)` for the first instrument, five
candidate periods, a four-row manifest, an opaque ID and a callable
for generating the selected observation. Pass only the first three
scientific inputs to planning code. Keep the callable, index, ID,
seed and hidden state in the controller. Finish choosing all visits
before evaluating any later flux. Each follow-up policy receives one
T series per nominee. K alone sees none.

The manifest gives start, end, sector and bytes. Times are in days on
the same clock as the initial K observations. Four distinct years are
sampled uniformly without replacement from years 0 through 6. Each
start is day 3,250 plus 365.25 times its year and a uniform delay of
0–32 days. Sector numbers 1–4 are local to the host in time order.

Draw four independent durations uniformly over 20–28 days. Model each
archive price as 65,536 bytes plus duration in half-hours times a
uniform draw of 2,600–3,900 bytes, rounded to the nearest byte.
Redraw all four durations and prices until at least one later price
is strictly below the first. This conditions on the existence of a
choice. Sampling losses and measured flux have no part in setting
the prices.

## Hidden observations

A fresh seed under `single-visit-design-v3` separates this experiment
from [prior simulations](../selective/Trial.md). We reuse their K
generator, error in the proposed periods, exposure-integrated
trapezoids, nominal strength and class mixture. The calendar and
the source have separate random streams. Given the source and
calendar, each sector has its own keyed sampling and noise streams.
Evaluating a different sector first cannot change any observation.

A coherent target accounts for 45% of draws. The controls are
ordinary activity and noise (17%), eclipsing binaries (10%), blends
(10%), K-only artifacts (10%) and periodic waves (8%). T shares the
underlying clock, possible timing shift, dilution and noise archetype
across visits. The four inherited noise modes set only the nominal T
noise at 30 minutes. Even the mode originally called short gets a
full window here.

* The T grid uses a 30-minute cadence with annual time modulation.
  A central 0.30–1.30 day gap and 4–16% random losses affect every
  sector. Another 15% of sectors lose part or all of an interval
  lasting 2–8 days centered at a random point in the visit.
* Noise includes a red process on the full grid before sample removal.
  Its recurrence has coefficient exp(−Δt/τ), a unit normal initial
  value and innovations with variance 1 − exp(−2Δt/τ). The correlation
  time τ ranges from 0.035 to 0.30 days. Independent white noise with
  uncertain scale, baseline error, localized excursions and stellar
  modulation with changing amplitude and phase add further uncertainty.
* The T aperture changes observed dip depths by a factor of 0.8–1.2
  per visit. Binaries share an underlying secondary phase and a
  host-specific colour factor. Blends can appear deeper or shallower
  in T and shift the centroid. Missing K centroid data also exclude
  the T centroid. Otherwise each visit independently has a 25% chance
  of lacking it. Waves change phase and amplitude and acquire a second
  harmonic in T. An unrelated periodic dip can affect T in any class.

For scoring, `truth(seed, i)` fixes the weak subgroup to the **earliest**
visit for every arm. With ideal injected primary flux loss d and
reported sample errors e, a target is weak if Σ(d/e)² < 9 over the
surviving samples. A sum of zero means no sampled primary dip.
This oracle ignores noise correlations. Faint means nominal K strength
at most eight before sampling. The subgroups can overlap.

This trial can measure the effect of policy changes under its assumed
population and declared prices. It cannot establish true source
identity, discovery rates, rankings on real sky data, the recovery
of missing periods, or savings in actual network traffic. No real
observation or existing blind reservation enters the simulation.
