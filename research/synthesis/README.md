# Where fOrbit gains and loses detections

**18 December 2026 · The best next investment is a test on independent
observations.** Keep the broad survey running. Our most repeatable gain
comes from giving the search the right period and starting time to test.
The hard part is showing that the extra signal comes from a distinct
source and deserves one of a limited number of reviews.

This review covers the [earlier search experiments](Archive.md),
[all 18 roadmap questions and station evidence](Scope.md), a
[reanalysis of search calibration](Calibration.md) and the new
[blind eclipse study](../roadmap/geometry/). We combined counts only
where both methods saw the same stars and answered the same question.
The exercise is retrospective. It does not authorize any live change or
establish a discovery.

## Two gains with different explanations

Suppose a star dims every five days. Every sixteenth dip is slightly
deeper. Even a search that finds the 80-day period can miss the extra
light loss if it starts on the wrong dip.

* **Faint additions near the center of a recurring dip.** On five disjoint
  Kepler cohorts the [expanded search](../roadmap/lattice/Generation.md)
  recovered **834 versus 449 of 1,920** before the later rejection
  checks. It tests different counts of short cycles and different
  starting dips, then sends at most one new choice forward. Of 386 new
  successes, 212 lacked the period among the original six, 170 had the
  period but lacked the right phase, and just four already had both.
  One previous success was lost.
* **A second dip offset to one side.** In the [new blind trial](../roadmap/geometry/),
  the complete shape procedure found **263 versus 21 of 384**, with
  246 gains and four losses. All eight research requirements passed.
  Of the 263 successes, **259 came from the original six periods**
  directly or by halving one. Here it paid to revisit the shape and
  orbital interpretation of existing proposals. The older diagnostic
  could inspect far fewer proposals. A separate drift correction again
  failed to improve its own paired control test.

These are different injections. The first adds one tenth of the main
depth, the second adds 40–65% and has a particular offset. They share
the last 384 backgrounds. Their gains cannot be added or interpreted
as an expected count of planets.

## A paired meta-analysis of the repeated experiment

![Faint injection gains, from 18.2 to 22.7 percentage points across five Kepler cohorts. The largest gain is at 33 to 64 short cycles per long orbit.](recovery.svg)

Recovery rose from **23.4% to 43.4%**, a net **20.05 percentage
points**. The conservative paired 95% interval is **17.76 to 22.24**
points. Omitting any one cohort leaves 19.40 to 20.51 points. A
random-effects sensitivity calculation gives 19.96 points with an
approximate interval of 17.42 to 22.50. These cohorts share one mission,
simulator and research process. The [intervals](Methods.md) describe
variation under the experimental assumptions. Transfer to new kinds of
objects remains an open question.

All five groups improved. Without injected timing variation the count
rose from 235 to 425 of 960, and with variation from 214 to 409.
The improvement was much larger at 33–64 short cycles per long orbit
than at 2–4. Each band deliberately accounts for one quarter of the
sample. The long period was drawn from 61–100 days even though the
search spanned 60–300 days. Sky frequencies and longer periods could
change the average substantially.

An operator check of the original enrollment commitments found 1,920
distinct identifiers and a closest pair at 60.03 arcseconds. As a
sensitivity check we excluded **both ends** of every pair within
180 arcseconds, removing 348 stars. On the remaining 1,572 the counts
were 370 and 682, a gain of 19.85 points. This post hoc check requires
private coordinates. It cannot exclude distant copies of the same light
or correlated instrument noise.

### Where do the remaining misses happen?

Each row below assigns a star to its first unmet requirement. This
prevents charging several errors to the same missed dip.

| Faint version of each star | Six periods | Expanded |
|---|---:|---:|
| No usable search | 47 | 47 |
| Period absent | 724 | 474 |
| Period present, phase absent | 440 | 223 |
| Period and phase available, lost selection | 97 | 93 |
| Selected correctly, failed station checks | 105 | 180 |
| Passed those checks, missing shorter signal or extra depth evidence | 58 | 69 |
| **Recovered** | **449** | **834** |

Of the 1,086 remaining misses, **697** still lacked a correct period
or phase. Another ranking of the same proposals could directly address
at most 93. The fresh cohort alone had 139 and 20 respectively.
At 33–64 cycles, 184 of 480 had no matching expanded period and just
two lost a correct option at selection. At 2–4 cycles those counts
were 74 and 36. The station checks also saw more correctly selected
cases after expansion. More rejections there can reflect more
opportunities to reject.

### Which checks earn their keep?

Expansion alone moved strong recoveries from 1,215 to 1,239 and
ordinary control alerts from 15 to 17. The first three checks for
another short period, alternation and background variation were
available on four cohorts. They reduced stress alerts from 1,249 to
121 of 1,536 and ordinary alerts from 12 to four, with no lost correct
faint or strong additions. Below we restrict every row to the same
three cohorts where all six checks were measured.

| Stage on 1,152 stars | Correct faint | Correct strong | Ordinary alerts | Stress alerts |
|---|---:|---:|---:|---:|
| Expanded search | 513 | 755 | 7 | 937 |
| First three checks | 513 | 755 | 1 | 81 |
| Also fit competing explanations together | 513 | 755 | 1 | 4 |
| Also apply timing and quarter-coverage holds | 510 | 755 | 1 | 4 |

The [joint physical fit](../roadmap/uncertainty/Physical.md) accounts
for the remaining reduction on these constructed challenges. The two
additional holds cost three faint signals without preventing a further
alert in these groups. Keep uncertainty estimates available. Test any
change to their use on fresh examples before changing a decision.
This is a retrospective comparison of subsets of the checks.

### What reaches a reviewer?

Seven rotations per cohort use different versions of the same stars.
These are occupied **slots**, with equal capacity across methods.
The [limited replacement rule](../roadmap/lattice/Priority.md) allows
a few substitutions based on consistency between early and late data.
Unlabelled cases still consume capacity.

| Periods and order before later checks | Faint / strong at 40 | Correct / 1,400 | Off target / unknown | Faint / strong at 32 | Correct / 1,120 |
|---|---:|---:|---:|---:|---:|
| Six, original order | 185 / 1,168 | 1,353 | 37 / 10 | 40 / 1,060 | 1,100 |
| Six, limited replacements | 212 / 1,151 | 1,363 | 29 / 8 | 65 / 1,036 | 1,101 |
| Expanded, original order | 203 / 1,156 | 1,359 | 34 / 7 | 56 / 1,051 | 1,107 |
| Expanded, limited replacements | 254 / 1,119 | 1,373 | 23 / 4 | 83 / 1,022 | 1,105 |

At 40, changing **only** period generation earned six more correct
slots. Changing both policies earned 20, comprising **69 more faint
and 49 fewer strong**. If both kinds count equally that is 1.43 more
correct cases per 100 reviews. The net benefit reverses if one strong
recovery is valued above 69/49 faint recoveries, holding other costs
at zero. At 32, applying limited replacements to expanded periods
actually lost two correct slots. In the three cohorts with all six
checks, adding them to the expanded replacement order raised 837 to
838 correct at 840 slots and left the smaller queue at 671 correct out of 672.

Review capacity sharply limits how much added sensitivity can change
the final list. These rotations assume an enriched population and
uniform review costs. They cannot estimate how many sources in the
sky will need a specialist.

## Does this pattern travel to other searches?

| Question | Evidence | Implication |
|---|---|---|
| Can we measure a second dip if we know when to look? | With approximate periods and times supplied, guarding the local baseline raised correct pairs from **1,147 to 1,379 of 2,100** on CoRoT and TESS. All 14 groups improved. | Keep this as a measurement benchmark. The clock was provided. |
| Can we find two periods from scratch? | None of the four K2 and TESS comparisons in rounds 7–10 passed every condition. On two TESS samples the activity check alone cut control alerts **83 → 43** while preserving **1,469 of 2,100** correct pairs in aggregate. Both studies still exceeded the control limit. | Keep activity as a comparison arm. Report correct recoveries and alerts separately. A combined score has hidden large losses before. |
| Would a better ranking solve the real disagreements? | Of 187 disagreements with hidden spectroscopic periods on TESS, **155** lacked a matching fitted period. Some have no measurable eclipse. Of 26 simulated matches lost after adding a secondary eclipse, all 26 still had the right option. | Diagnose visibility, generation and selection separately. A light curve cannot recover an eclipse that did not occur in view. |
| Can a follow-up settle the period? | On six systems, 121 measured times fit both periods. Observations between events disfavored an equal-depth repeat on five. Three real long-period alerts remain unresolved. | Seek well-covered times when the predictions disagree, with enough sensitivity to detect the difference. |
| Does more computation settle the false-alarm rate? | [291,584 noise searches](Calibration.md) used just 2,278 stars. In one check 296 extreme scores came from nine. With 550 held-out hosts and zero random replay survivors the upper 95% limit is **0.543% per host** for the two-draw control. | Measure end-to-end outcomes on more independent stars. Preserve distinct noise types, real binaries, blends and incomplete checks. |
| What about other objects? | On five usable three-night fields, integrating possible paths recovered **45 versus 32** faint tracks over a refined point forecast. Only 65 of 160 reached the third night. The orbit ensemble lost two earlier positions to straight-line motion at equal area on another sample. | Keep the moving-object search. First improve early-night sensitivity and field coverage. Test position as well as brightness on new fields. |

See [the earlier comparisons](Archive.md) for controls, denominators and
links to individual results. [The 18-question register](Scope.md)
covers the remaining studies, including pixel contamination, infrared
excess, velocities, astrometry, multi-band records, brightening and the
ideas that have yet to be tested.

## Recommended next experiment

1. **Reserve independent observations first.** Before scoring, count usable
   later epochs or independently measured periods and [check whether the data](Methods.md#which-follow-up-could-change-the-answer)
   can distinguish the alternatives. Group likely copies by position,
   detector, period and phase before splitting. Keep an untouched,
   representative set for ordinary alert burden and a separate set
   enriched for known difficult alternatives. Count missing outcomes.
   If there are too few informative cases, collect observations and
   reserve the test.
2. **Test one change to period generation.** Reuse the same early
   exposures and vetting. Compare the expanded search with one additional
   search after masking the dominant train and refitting the local
   background. Preserve a repeat-search reference. Let the early data
   choose, then predict later events and quiet windows. Include the
   target alone, a contaminant alone, both and neither. Test the shape
   flag separately on real binaries with unequal eclipses. A displaced
   dip can share a source with the main eclipse.
3. **Judge the entire decision at equal work.** Measure additional
   correct, independently supported sources at fixed occupied review
   slots and record elapsed review time. Require evidence for the
   source and period. Count strong-signal losses, ordinary alerts and
   unresolved cases separately. Freeze thresholds and power for the
   remaining disagreements before enrollment. Keep the broad survey
   unchanged during the trial and specialist review manual.

A change that could only fix two remaining mistakes cannot
win a test that needs ten wins even with no losses. A sample of 384
with zero errors cannot establish an error rate below one in a
thousand. The [planning calculations](Methods.md#planning-a-new-validation)
show how to check those limits before spending another sample.

## Reproduce the synthesis

Use Python 3.13.15, NumPy 2.5.5 and SciPy 1.18.1 from this directory.
The first command may take several seconds to read the sealed studies.

```sh
python -BI combine.py | cmp - summary.json
python -BI figure.py | cmp - recovery.svg
python -BI nulls.py | cmp - calibration-report.json
```

[Analysis and assumptions](Methods.md) · [Paired counts and estimates](summary.json)
· [Code](combine.py) · [Calibration](Calibration.md)

The anonymous rows support arithmetic checks. The operator retains
the original photometry, identities, assignments and join keys.
Other investigators need their own data and fresh commitments to
replicate the measurements. No previous decision was reclassified
by combining studies.
