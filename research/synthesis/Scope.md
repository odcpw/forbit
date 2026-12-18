# Where the observatory loses information

**Keep the survey broad. Focus the next detector comparison on which periods enter the fit and which survive it.** The evidence points to different failure modes in real observations, simulated signals and follow-up. Improving one stage can leave the final decision unchanged.

This is a retrospective reading of the [18 questions](../roadmap/README.md#decision-register) and the station studies recorded by 18 December 2026. A published protocol describes a test. Only a reported outcome contributes evidence here. The numbers below concern the original samples. They do not estimate the chance of a discovery.

## Where a better ranking could help

In the [TESS test against hidden spectroscopic periods](../roadmap/blind/), 227 of 228 main-group stars yielded a fit. A match required a period within 1% of the reference. Recounting the [anonymous votes](../roadmap/blind/votes.json) splits the result into three mutually exclusive outcomes.

| Sample | Measured | Reference absent from fitted periods | Present but lost selection | Winner matched |
|---|---:|---:|---:|---:|
| Main spectroscopic group | 227 | 155 | 32 | 40 |
| Simulated primary only | 189 | 67 | 25 | 97 |
| Same experiment with secondary eclipse | 189 | 61 | 48 | 80 |

On the main group, reranking the existing periods could address at most **32 of 187 disagreements**. The other 155 include cases where eclipses may be invisible. Spectroscopy supplies a comparison period without guaranteeing a photometric signal. With a fixed 75 reviews the new ranking disagreed 45 times, against 44 previously.

The simulated rows share backgrounds. Adding the secondary brought seven reference periods into the fitted set and removed one. The winning period gained nine matches and lost 26. **All 26 lost matches still had the correct period available.** The search found a plausible alternative and chose it over the planted period. Three of 192 backgrounds were unmeasurable in both versions.

To reproduce this paired comparison, take rows in the `controls` group of the [votes](../roadmap/blind/votes.json). Compare `available` and `hit` separately between the second and third entries in each `votes` array. The first entry is the untouched light curve. These are pre-review outcomes. Future tests should count the correct period entering the set, surviving competition and earning a review separately.

### What should count as a win?

The [forecast experiment](../roadmap/orbits/) reused 1,050 early forecasts and simulated later measurements. Both methods answered 525 cases. On the shared timing shift, scoring the whole visit jointly raised total correct decisions from 507 to 515. It also cut correct pair recoveries from 251 to 236 and false second calls from nine to zero.

If a recovered pair earns one unit and a false second call costs $c$, counting all other outcomes as zero, the change is $-15+9c$. The joint score comes out ahead only for $c>5/3$. That is a break-even calculation, with no assumed value for reviewer time. On the [drift simulation](../roadmap/orbits/results.json) the trade changed to 26 fewer recoveries and 27 fewer false calls. The methods also answered different mixes of easy and difficult cases. **Report both counts and coverage by difficulty** before choosing a ranking.

## Evidence for each roadmap decision

### Finding and identifying signals

| Question | Finding and consequence |
|---|---|
| 01 · Baseline leakage | A [constructed example](../roadmap/README.md#decision-register) created 2,440 parts per million of apparent depth. A wider mask discarded 56 events in a [later test](../round-three/). Measure lost coverage alongside contamination. |
| 02 · Adding one cause | Of 203 [binary simulations that cleared review](../round-three/controls/), 148 could never show a secondary eclipse. Test a neighbour alone, the target alone, both and neither in the same pixels. |
| 03 · Missing periods | The [two-search shortcut](../roadmap/README.md#decision-register) saved 55.3% of proposal CPU time. Recoveries rose from 168 to 170 of 448 pairs and reviews from 196 to 199. Keep the repeated search as a comparator at equal review cost. |
| 05 · Orbital identity | [Eight alternating patterns](../roadmap/orbits/repeat/) persisted across two later visits. Only one agreed with doubling the period. [Velocity fits](../roadmap/orbits/velocity/) could test just one of 15 disagreements and resolved none. Preserve alternatives when the data permit them. |
| 08 · Coupled timing | [Real timing predictions](../round-eleven/timing/) within five minutes rose from 21 to 39 of 179. Test a shared physical interaction against independent timing drift for both periods. |
| 14 · Self-lensing | The [brightening search](../../station/pulse_v2.py) and [paired comparison](../../station/comparison.py) test recovery against flares and variable stars. Classification still needs an independent physical prediction such as an occultation or velocity curve. |
| 17 · Full-search calibration | The [new overlap test](../roadmap/detuning/) lost two correct additions while leaving both remaining false calls. Keep the old comparison and count rare outcomes through review. |
| 18 · Forecast scoring | The [timing score](../roadmap/orbits/) improved log loss in seven of seven groups under a shared shift and worsened it in all seven under drift. Keep it diagnostic. |

### Source identity and other wavelengths

| Question | Finding and consequence |
|---|---|
| 04 · Copied light | On [one donor family](../roadmap/copied/), calibrated aperture error was 46.28 parts per million for the detector-column model versus 39.65 for predicting zero. Stop the proposed subtraction despite the excellent raw-image fit. |
| 07 · Source attribution | In a [separate two-quarter test](../roadmap/copied/), each estimator passed detection and neighbour preservation together on zero of seven measurable families. Require both on the same family before assigning a source. |
| 11 · Companion physics | Different [mass and light fractions](../roadmap/README.md#decision-register) give identical motion of the centre of light. [Gaia checks](../../station/companion_review.py) share mission data. Seek independent velocities and test luminous companions, blends and triples. |
| 12 · Infrared motion | The [historical target](../roadmap/README.md#decision-register) moved an estimated 0.264 arcseconds in 14 years. The later two-band data omit W3. Rechecking [image centroids and continuum](../../station/infrared.py) cannot supply a new W3 epoch. |
| 13 · Missing wavelengths | The [DESI colour pilot](../../station/COLOURS.md) had eight training fields and no calibration or test fields. Its successor tests five measured bands. Predicting an absent band or inferring a physical anomaly requires a separate comparison on independent fields. |
| 15 · Quasar echoes | [Untested](../roadmap/README.md#decision-register). Known lenses and varying blends would need to separate in both time delay and direction of apparent motion. |

### Motion and follow-up

| Question | Finding and consequence |
|---|---|
| 06 · Faint tracks | On [106 known objects](../roadmap/precovery/), 79 earlier positions fell within both predictions, seven within linear alone and five within the orbit ensemble alone. At equal area the ensemble lost two. Each method covered both dates for 41 of 80 objects, with 35 successes in common. |
| 09 · Observable absences | Only three earlier and three later dates passed the [archive image checks](../roadmap/precovery/availability.json), with no object passing on both. Verify image coverage and recovery sensitivity before interpreting an absence. |
| 10 · Asteroid crossings | [Deferred](../roadmap/README.md#decision-register). A crossing would need to predict corruption in calibrated stellar pixels on new fields. Neither the copied-light test nor the measured tracks supply that demonstration. |
| 16 · Observation planning | A [two-model planning exercise](../roadmap/README.md#decision-register) cannot choose between several viable orbits under uncertain coverage. Reopen for a specific instrument and compare equal-cost schedules including a lost block. |

## What the operational evidence can establish

**Search and verification.** The [first search](../../README.md#the-first-search) recovered two previously reported Kepler signals chosen for that reason. All five initial ZTF tracks matched known bodies. The [NASA injection check](../../station/IMPLEMENTATION.md#3--accuracy) recovered all four on-target periods, but one off-target case and three binaries also passed. The [small CPU benchmark](../../station/benchmark/) tests deep, short-period events. Passing those checks cannot establish novelty or long-period reliability.

**One-use trials.** Widening the timing allowance from 50 to 200 parts per million [recovered 25 versus 24 known periods](../../station/README.md#period-search-controls) on 59 usable hosts and 171 versus 177 injections on 197 hosts. Of 60 reserved confirmed hosts, 59 had prior survey exposure. The [required unexposed comparison](../../station/benchmark/holdout.json) lacked power. The separate [correlated-noise and multi-period search](../../station/benchmark/METHODS.md) also lacked a sufficient new real sample. Reserve untouched systems before screening and check power after allowing for missing data.

**False alarms.** The [fixed-clock resamples](../../station/resample.py), [full period searches](../../station/nullsearch.py), [coverage comparisons](../../station/window_calibration.py) and [balanced transfer trials](../../README.md#replay-the-balanced-blind-trials) answer different questions. Count sampled stars once in the [CPU audit](../../station/null_audit.py). Extreme draws selected for inspection cannot stand in for random draws. A forecast of an early search maximum stops short of identifying an impostor that survives review.

**The missing evidence after screening.** On 16 December the [station census](../roadmap/audit/) linked 1,203 CPU reports. Of 85 routed to review, 69 had measurements from both the pixel and TESS checks. All 85 still had blockers. A nominal 95% interval from sampling sky cells covered the known count of rare clear fits only 21% of the time in the check region. Keep a census. In a separate [96-case long-period simulation](../roadmap/audit/extended/), 64 checks were incomplete, and eight of 18 secondary flags persisted when only the primary was injected. On [22 real alerts](../roadmap/extended/), 18 showed shorter repeats. All three selected for [other telescopes](../roadmap/independent17/) remain unresolved.

**Independent tests.** [Nearby period matches](../../station/coincidence.py), [planet and binary fits](../../station/models.py), [outer-orbit timing predictions](../../station/triples.py) and [re-extracted TESS images](../../station/field_check.py) test specific alternatives. Two reductions of the same exposures remain correlated. For new photometry the [independent test](../../station/replication.py) commits to a prediction and data source before scoring. Check that the alternatives predict distinguishable measurements in the covered windows.

**Broad intake.** [Broker alerts](../../station/alerts.py), [TESS image samples](../../station/tica.py), [K2 and isolated events](../../station/context_search.py), [moving-object stacks](../../station/stack.py), [fading stars](../../station/README.md#discovery-lab) and [cross-survey records](../../station/colour_objects.py) have different selection rules. The same sky source can appear in several records. The [50-entry ELG register](../../station/elg.json) includes only 12 implemented development checks. Keep catalogue matches, corroboration from a different instrument and an untested lead distinct. [Secondary searches](../../station/secondary.py) can suggest follow-up. [Specialist review](../../station/expert.py) remains manual.
