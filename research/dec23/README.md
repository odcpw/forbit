# Can we predict where to look next?

23 December 2026 · The most useful result was a prediction on real observations. We fitted earlier measured positions of known distant objects and asked where the next recorded point would fall after a long gap. **44 of 46** gravitational predictions landed within 30 arcseconds. A model with parallax and constant space velocity got **36 of 46**. Every object recovered by the simpler model was also recovered by the gravity model.

Both models got the correct links between earlier observations and the timestamp of the test exposure. Finding those links in a sky full of other objects remains unsolved here. The archive test is exploratory. Neither of the two blind image experiments passed. The live search and its promotion criteria stay unchanged.

## Predicting across seasons

We took the next 64 numbered trans-Neptunian objects after the [earlier experiment](../roadmap/precovery/) in the same fixed random ordering. We obtained [MPC astrometry](https://docs.minorplanetcenter.net/tutorials/notebooks/mpc_tutorial_api_observations/) for all 64. Eighteen lacked the required time coverage. [The selection rules](protocol.md) use dates, never fit residuals. We used one Pan-STARRS F51 measurement per UTC night. The withheld measurements came 181 to 390 days after the latest training point, with a median gap of 250 days.

[The predictor](arcs.py) estimates a six-parameter state from the training directions and the observer’s position. It uses a linearized gnomonic fit to initialize robust least squares. The second model propagates the state under central gravity with a 16-step Verlet integrator, rejects unbound fits and iterates the light travel time. Neither receives the name, a catalogue orbit or the withheld position. Both failed to produce a fit for two cases, counted as misses. Among returned fits the median angular errors were 10.361 and 0.327 arcseconds respectively. See [all 46 paired errors](arcs.json). We locked the forecasts before computing errors. The same operator controlled both sides.

The next useful test is to withhold the links too. Give both methods the same area, timestamps, distractors and inspection budget. Score correct recoveries and false associations on unused objects.

## Two blind image tests

We fixed the [protocol](protocol.md) and [hashes](seals.sha256) before scoring. These are conditional simulations on recorded backgrounds. Keep each field as one statistical unit.

| Test | Reference | Challenger | Decision |
|---|---:|---:|---|
| Moving sources recovered in both reserved images | 1/18 | 7/18 | Six gains, zero losses. One-sided paired p = 0.015625 exceeded 0.01. |
| Unchanged backgrounds with a surviving track | 0/18 | 0/18 | Too few fields to establish a low false-alarm rate |
| Target timing correct, resolved sources | 41/80 | 31/80 | Lost ten correct calls, including four faint ones |
| Mistaken claims, resolved scenes | 25/160 | 12/160 | More abstentions |
| Target timing correct, blended sources | 10/80 | 5/80 | Lost five correct calls |
| Mistaken claims, blended scenes | 10/160 | 1/160 | More abstentions |

**Stellar passages.** [The GPU search](moving.py) translates real ZTF frames along a velocity grid. We injected one source near a field star at a plausible slow speed. The comparison replaces a bright-star mask with proper-motion-adjusted Gaia DR3 positions, regularized per-frame stellar amplitudes and a residual median. A hard mask remains for extreme residuals. Both approaches use the same CUDA kernel and only the strongest trajectory. Before the last two images, the new method proposed tracks on eight unchanged backgrounds compared with two. The later-image checks rejected all of them. These are local encounters with stars. The sample does not establish performance in the Galactic bulge or against real unknown objects.

**Eclipsing neighbours.** We used 160 new TESS backgrounds separated from both prior trial lists, coadding intact groups of three 10-minute exposures. We simulated both resolved and close pairs on the same fields. [The simulator](eccentric.py) evolves an eccentric orbit, integrates occulted area over seven points per exposure and varies inclination, orientation, surface brightness and radius ratio. It assumes uniform stellar disks. The detector receives a trial period and duration but no source, phase or nuisance orbit. Its extra check requires the event-by-event flux contrast to favour the target at three image widths. The uncertainty estimate includes scatter across events and a propagated noise floor. The phase was selected on the same data. Its nominal 95% bound is a decision rule, not a calibrated confidence in a discovery. Since it can only remove calls, testing error reduction alone would reward silence.

## Seven Kepler signals

[Measurements](seven.json) use the existing clocks, archived KBonus curves and Gaia positions projected to the observing epoch. Depth means parts per million. Quarter scatter, source fits and [spacecraft orientations](rolls.json) carry more weight here than a formal precision calculated from hundreds of correlated dips. No object qualifies for outreach.

| KIC | Period in days | Main depth | What limits the interpretation |
|---|---:|---:|---|
| **5989574** | 9.40681 | 7,332 | Three usable curve quarters, all at the same orientation. Kepler pixels on the other three rolls support the clock. TESS does not corroborate it. |
| 12417854 | 1.02803 | 26,640 | The six phase bins alternate. A shorter cycle of 0.34268 days and a variable-star catalogue entry at 0.171332 days explain the repeated structure better. Contrast changes sign in Q11. |
| 6386787 | 3.30867 | 799 | Secondary dip around 212 ppm, Gaia RUWE 1.91 and no usable localization stamp. TESS target signal-to-noise 3.65 cannot establish the source. |
| 8459354 | 0.92465 | 548 | TESS has opposite sign at that clock. The spatial winner changes with image width. The known 53.56-day signal is distinct. |
| 9228729 | 2.81464 | 319 | A 125 ppm half-cycle dip and conflicting positions. TESS target signal-to-noise 0.51. |
| 8719931 | 1.57570 | 284 | Quarter median only 45 ppm. Two widths favour a neighbour. |
| 8395818 | 6.85264 | 10,464 | A large image displacement and width-dependent source assignment. TESS target signal-to-noise 0.67. |

**Why keep 5989574?** The curve used Q5, Q9 and Q13. In Q11, Q12 and Q14 we evaluated a fixed-clock loss image at the target and every sampled Gaia alternative. The known clock outranked [117 offsets](phase.json) both for target loss and for its margin over the highest-scoring rival. We averaged across quarters and took the least favourable of three image widths. Those checks were chosen after looking at the data, the shifted clocks are correlated and this is not a false-alarm probability. The original TESS check measured only a neighbour. A [new difference measurement](difference.json) used the target and brightest nearby Gaia source directly. Across 18 events in eight TESS sectors the inferred target loss changed sign with image width and stayed within one standard error of zero. A wrong clock years later, dilution and a binary remain possible. The short-period fold of 12417854 also has overlapping continuum windows, so use its paired phase contrasts rather than its fitted depths as a physical model.

## Recount

With NumPy, SciPy and Astropy installed, run these from this directory.

```sh
python -BI trial23.py score | cmp - scores.json
python -BI arcs.py recount
```

The first command checks sealed predictions before regenerating synthetic labels from a retired random seed. The second recounts anonymous angular errors. The field lists, raw frames and observation identities stay on the station or with the custodian. An offline recount cannot authenticate those inputs. The [station notes](Station.md) describe the catalogue audit and archive recovery.
