# What held up across the earlier experiments?

**The best repeated gains came from measuring dips at plausible times
and predicting when to look again.** Finding those times from scratch
and identifying which star dimmed both remain harder. No search for
two unknown periods in rounds 7–10 met its full review and recovery
requirements.

This review covers the [first GPU comparison](../README.md) and
rounds 3–11. Comparisons below use the same stars or images **within**
a row. Across rows the instruments, signal sizes, controls and decision
rules can change. A replay on another computer adds no stars. Seven
overlapping leave-one-group-out checks test robustness on one sample.

## What changed when the periods were hidden?

Each blind comparison below used 1,050 backgrounds. A correct pair
required both planted periods and both event times. A *clean* pair
also required silence on three other versions of that same star, with
the primary alone, untouched flux and a simulated binary. A control
review counts the star once even if it triggered on several versions.
Real background signals can trigger reviews.

| Comparison, baseline → challenger | Correct pairs | Stars with control reviews | Clean pairs | Paired clean wins / losses |
|---|---:|---:|---:|---:|
| [7 · K2](../round-seven/transit/) separated events → guarded fit | 642 → 735 | 138 → 192 | 559 → 595 | 81 / 45 |
| [8 · new K2](../round-eight/joint/) separated events → joint fit | 583 → 595 | 123 → 26 | 508 → 586 | 138 / 60 |
| [9 · northern TESS](../round-nine/trial/) sequential search → joint fit with activity and forecast | 728 → 660 | 158 → 13 | 625 → 656 | 152 / 121 |
| [10 · southern TESS](../round-ten/trial/) joint fit → activity check | 757 → 757 | 49 → 25 | 746 → 750 | 4 / 0 |

**A clean gain can conceal a sensitivity loss.** Subtract clean pairs
from correct pairs to count correct recoveries disqualified by a
control. In round 9 that count fell from 103 to four. The resulting
99 fewer disqualifications outweighed 68 fewer correct pairs. In
round 8 the gain of 78 comprised 12 more correct pairs and 66 fewer
disqualifications. Only round 8 passed the registered gain test.
All four exceeded the limit of 12 control stars. These counts describe
the planted challenge. They give no sky prevalence or specialist workload
forecast.

Two comparisons isolate the cost of an extra check.

* **Stellar activity.** Allowing [evolving starspot patterns](../round-nine/rotation/)
  at either proposed period reduced reviews from 34 to 18 while keeping
  all 712 correct joint recoveries in a secondary comparison. Round 10
  made this the primary comparison on new stars. It preserved all 757
  and removed 24 reviews. Across the two samples it spared 40 of 83
  reviews but added only nine clean pairs. Both samples still exceeded
  the review limit. [Independent rotation rates](../round-ten/trial/Rotation.md)
  left 29 reviews in the exploratory southern comparison.
* **Demanding another visit.** Adding the [later flux test](../round-nine/forecast/)
  after activity spared five more reviews on the northern stars and
  cost 52 correct pairs. Of those, 24 lacked enough usable windows.
  On the same sample a [sequential replay](../round-ten/sequential/)
  saw 16 of 747 proposals cross both support and contradiction
  thresholds. Limiting each update prevented reversals and left 200
  correct pairs pending. Carry inadequate coverage forward as an open
  question and retain the history of contrary evidence.

## What worked with the periods supplied?

A primary eclipse can contaminate the local baseline around a second
dip. The [five-sample construction and Lean proofs](../round-three/math/)
show how this can create 2,440 ppm of false depth and why excluding
samples can increase variance. In the [first CoRoT trial](../round-three/blind/),
all methods accepted the same 113 of 183 pairs under natural sampling.
The engineered gaps left only 15 stars able to clear the initial checks,
below even the required 20 baseline errors. [Wider masking](../round-three/diagnostic/)
removed 36 biased measurements on 3,429 shared events but dropped
56 more events. A [native-cadence replay](../round-three/native/)
also changed the simulated durations and gaps. It cannot isolate cadence.

In [development on the same 183 stars](../round-four/adaptive/),
allowing a corrected fit to succeed independently raised recoveries
from 113 to 142 even before guarding the baseline. Guarding it raised
142 to 159. Adaptive blending added no hosts. The [next trial](../round-four/blind/)
stopped before injection when only 311 of 384 required stars qualified.
The [power check](../round-four/Power.md) protected that decision.
The [seven-run reserve](../round-five/transit/) was later expanded
for round 6. It supplies no separate test.

| Guarded versus separated, approximate periods and times supplied | Baseline | Guarded | Gains / losses | Accepted matched singles, either method |
|---|---:|---:|---:|---:|
| [6 · CoRoT](../round-six/transit/) | 683 / 1,050 | 807 / 1,050 | 126 / 2 | 0 |
| [8 · TESS](../round-eight/transfer/) | 464 / 1,050 | 572 / 1,050 | 117 / 9 | 0 |

All 14 runs or sectors improved, by 11 to 22 stars per group of 150.
The descriptive gain was 232 / 2,100 or **11.05 percentage points**.
This internal transfer used similar exposure lengths, a shared simulator
and second dips of 0.2–0.9%. Both tests passed. The [replication kit](../round-seven/replication/)
lets another operator repeat the design. Its synthetic demo adds no
independent observations.

On TESS, 404 of the 1,050 stars lacked enough observable events or
comparison phases for the guarded fit. In a [replay with 760 usable
revisits](../round-nine/multi/), coverage returned on 275 and 251 of
these yielded clean recoveries. Across the original sample clean
recoveries rose from 572 to 831 with one single alert. In a separate
test with 100 ppm simulated period error, propagating that uncertainty
improved 555 to 656 of 760. Double-period mistakes rose from three
to six. The assumed error distribution matched the simulator.

## Which observations changed the answer?

* **Timing.** Fitting individual times on [previous northern stars](../round-ten/seasons/)
  increased five-minute hits on both planted signals from 183 to 566
  of 1,050. The [southern transfer](../round-ten/seasons/Transfer.md),
  specified during the scan and sealed before reveal, improved 220 to
  653. The ordinary recovery count stayed fixed on both samples.
  [Later measured TESS events](../round-eleven/timing/) gave 21 to 39
  hits on 179 stars. Only 77 supplied qualifying event times, 55 on
  binary targets. Just 37 of 77 later periods directly matched the
  catalogue. Timing an observed dip and assigning it to a planet
  require separate evidence.
* **Period aliases.** On [six known systems](../round-seven/physical/),
  both the fitted period and half that period predicted all 121 later
  ground transit times. For five systems, [215 well-observed quiet
  windows](../round-eight/windows/) between transits disfavored an
  equal-depth repeat. The sixth had uncertain depth. Prioritize visits
  where two hypotheses predict measurably different flux.
* **Source identity.** In the [Kepler control audit](../round-three/controls/),
  148 of 203 surviving simulated binaries had no possible secondary
  occultation. One constructed planet and binary produced identical
  flux at all 1,028 samples. An [independent astrometric check](../round-four/physical/)
  prevented 279 false offsets under a simulated label swap by abstaining
  on all 576 scenes. Swapping the reference too produced 277 false flags.
  [Velocity schedules](../round-five/physical/) and [difference images](../round-five/blends/)
  yielded [three linked systems](../round-six/physical/) with usable
  velocity coverage and matching event periods. None supplied independently
  adjudicated source truth. The round 7 joint classifier got 81 synthetic
  cases right and withheld 111.
* **Real alerts.** On original flux from 23 primary-only alerts in
  round 10, [17 repeated](../round-ten/trial/Later.md), seven matched
  catalogue periods or half-periods and none beat both period rivals.
  Among the [ten unmatched cases](../round-eleven/sources/), four showed
  displacement toward known variables. In a separate overlapping
  classification, [eight favored waves](../round-eleven/sources/Aliases.md)
  on visit four. The remaining dip had a prior pipeline event, a
  [repeating secondary](../round-eleven/sources/Secondary.md) and an
  unresolved neighbor. None justified outreach.

## Moving objects need both a detection and a position

| Evidence | Lesson for a search at fixed cost |
|---|---|
| [3 · ZTF](../round-three/motion/) and [4 · two nights](../round-four/motion/) | At 1,681 shifts the physical ellipse recovered 167 / 450 catalogue trajectories against 157 for the fixed ellipse. It missed the CPU and field requirements. Requiring both nights raised faint recoveries from 31 to 45 / 120 but doubled control alerts from four to eight. Both studies reused field 471. |
| [5 · Pan-STARRS](../round-five/motion/) and [6 · wider images](../round-six/motion/) | Thirteen two-night fields gave zero geometric support at the tested speeds of 8–32 arcseconds per hour. Larger images of four of those fields restored five of 24 tested directions at 32. This measures coverage alone. |
| [7 · curved paths](../round-seven/motion/) and [8 · third night](../round-eight/motion/) | Six new fields supported both models. Curvature changed faint recoveries from 14 to 15 and bright from 24 to 22 out of 56. Both linked eight swapped-night controls. In round 8 only one of 14 fields had three usable nights. One of 16 bright trials allowed both forecasts. The later 9 / 10 orbital result selected for coverage. |
| [9 · masks](../round-nine/motion/) and [10 · integration](../round-ten/motion/) | Two of 12 fields survived in round 9. Using three masks instead of two increased effective area from 21.02 to 29.98 square arcseconds but reduced bright recoveries from three to one of 16. In round 10 only one of six fields survived. Integrating over paths raised bright recovery from two to eight of eight. In 128 further draws on those pixels five accepted positions were wrong. |
| [11 · transfer](../round-eleven/motion/) | Five of 19 fields supported three nights. Bright recoveries were 98 → 131 → 133 / 160 for the grid, refined mean and integrated forecast. Faint recoveries were 17 → 32 → 45 / 160. Just 65 faint tracks passed the first two nights. |

For a future motion test, compare against the refined mean on fresh
fields and prioritize faint early detections. Integration added only
two bright recoveries beyond that comparator, both on one field.
It gained 16 faint and lost three. Score position errors, control
links and eligible fields alongside flux. The 160 draws per brightness
share five sets of pixels.

## Cost and verification

In the [first 64-star comparison](../README.md) the existing first
pass took a median 0.209 seconds with verification against 2.301
for GTLS. They verified 37 and 36 injected periods respectively.
Filtering yielded 38 and added zero after both existing passes had
already recovered 39. The grids differed and the timings excluded
acquisition and preprocessing. The reserve buffered data delivery.
Neither buffering nor [archiving completed studies](../round-eleven/storage/)
increases independent evidence.

The comparison tables use the complete sample in `omit.none` in each
published result. The [CoRoT](../round-six/transit/validate.py),
[TESS transfer](../round-eight/transfer/experiment.py),
[K2 guarded](../round-seven/transit/outcome.py),
[K2 joint](../round-eight/joint/record.py),
[northern](../round-nine/trial/results.py) and
[southern](../round-ten/trial/record10.py) recounts verify the public
decisions. Raw photometry and identity checks require operator records.
