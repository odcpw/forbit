# fOrbit research decisions

**18 December 2026 · No production promotion.** Judge each method by
the scientific decision it improves, the independent evidence for that
improvement and the review work it creates. Keep the acceptance criteria
fixed for each experiment. The 18 questions below come from the
15 December roadmap.

## 05 and 17 · When a faint dip lines up with a stronger eclipse

The [masked long-period search](masked17/) recovered 27 versus one
injection with two unrelated signals but only four versus 41 when
the long dip appeared alone. In 34 losses a shorter alias removed
most of the target samples. [Checking the short signal first](masked17/#can-a-simpler-check-protect-the-long-signal)
restored the isolated count to 40 and still recovered 27 with both.
This result uses the same development data. The extra exclusion
changed no decisions. The [16-alert comparison](recent17/) found
shorter repeats in 14 cases.
One had insufficient coverage. One had a weak combined
score and a separate secondary eclipse flag. Its nine TESS visits
showed no convincing repeat. [Injected dips](recent17/Sensitivity.md)
explain the limit. The bright neighbour supplies about 2,858 times
the faint star's expected TESS light. The data could test a large
eclipse of the neighbour but barely respond to the faint star's
predicted signal. [ZTF recorded dips](recent17/Sparse.md) in four
of five cycles near the faint position. The main dip survived
[local calibration](recent17/Sparse.md#did-nearby-stars-dim-too).
Fits to the same images favour the faint position over its two
closest catalogued neighbours. The physical cause is unresolved.

The [later TESS test](returns05/) passed only coverage. Allowing five
offsets on the first visit moved 21 catalogue matches and four
disagreements to 24 and eight. Changing visits then lost one of each. [Even with the answers](returns05/#could-a-better-visit-selector-have-passed),
the five-offset selector could have supported at most 24 matches.
The pilot needed 26. Of 73 systems without the reference period in
the final pair, [60 were already out of reach](returns05/#where-do-the-missing-proposals-go)
of the initial four peaks and their multiples and fractions.

An [alternate Kepler seed](residual17/) gained eight faint
recoveries on 1,820 retired hosts. At fixed capacity the four
complete cohorts gained one correct review and lost 12 faint slots.
Neither procedure advances.

The [blind shape test](geometry/) recovered 263 of 384 planted
displaced dips versus 21 for the previous procedure. It passed all
eight research requirements. The separate drift correction removed
one error and introduced one. Neither changes live decisions.
The [cross-study review](../synthesis/) compares all five expanded
search trials at equal review budgets and revisits the 18 questions below.

The [drifting eclipse comparison](detuning/) passed the original 26
checks and failed two of seven new requirements. It lost two of 215
correct recoveries and left both false calls in the paired test.
With the assigned period, phase and width, the shape diagnostic
flagged 160 displaced dips. Only 17 flags matched the assignment
in the blind search. Neither timing nor shape changed the live rules.

The [uncertainty study](uncertainty/) passed all 26 checks on 384
fresh backgrounds. It recovered 177 faint additions against 97 for
the six-period search. The preceding method already recovered 179.
Fitting competing explanations together cleared 27 of 29 remaining
stress cases. Timing and quarter sensitivity each cost a correct
faint recovery. Neither prevented an additional ordinary failure.
There is still no independent real extra-source comparison. Keep
the checks experimental.

The [first depth check](harmonic/) would have mistaken many faint
additions for repeats. On 384 fresh Kepler backgrounds the [joint
fit](joint17/) passed its conditional test, recovering 263 paired
injections versus seven earlier when given the long clock. Searching
for the clock from scratch yielded 46 correct individual faint signals
and 14 strict pairs.

The [competing-period test](competing/) on another 384 stars recovered
81 faint additions versus 50 before review. All prespecified checks
passed. The primary cap allowed five more occupied slots for the
challenger. At matched volume both lists retained 29 faint signals,
and the tighter cap favored the original choice. Keep the new rule
experimental. Require new evidence of better yield at equal reviewer
effort and cases where it changes the choice on physically verified
signals.

The [expanded search](lattice/) found 71 more faint additions on 384
new stars. Of these, the first six proposals had missed the period
in 45 cases and the starting phase in 26. At exactly 280 reviews the
combined changes gained 17 faint signals and displaced five strong
ones. Both selectors failed on the same five control stars, above the
limit of two. [Separating the measured losses](lattice/Failures.md)
implicates both short-period confusion and unrelated background
variation. No periods changed on the 77 usable real binaries. Keep
both methods experimental.

The [competing explanations study](rivals/) tested overlapping short
periods, alternating eclipses and continuous oscillations on another
384 backgrounds. It withheld 613 of 653 extra calls in constructed
stress cases and kept all 161 faint and 243 strong correct recoveries.
On ordinary controls the count fell from five affected stars to three,
above the limit of two. [The remaining failures](rivals/Residuals.md)
include a small period error that accumulated to almost half an hour.
No promotion.

Of [22 long-period alerts](extended/), three needed a closer look with
[other telescopes](independent17/). None showed a convincing repeat.
Timing uncertainty, dilution and gaps limit that result. A
[duration-free bound](independent17/Contrast.md) puts the giant host
under particular scrutiny. All three remain unresolved.

## What the three main studies settled

* **A · Copied light.** A column response predicted raw eclipse images on an
  omitted Kepler output. After calibration, predicting zero beat that model.
  Stop subtraction. A different mechanism would need opposing geometries
  and independent sources. [Measurements and failed control](copied/README.md)
* **B · Orbital identity.** [Eight alternating patterns](orbits/repeat/README.md)
  repeated on two later TESS visits. Only one matched a doubled catalogue
  period. All eight were close to integer multiples of catalogue periods
  in a broader post-result check. Two [velocity fits](orbits/velocity/README.md) passed a separate
  test, both on known periods. No disputes were resolved. Keep the
  [ambiguity proof](orbits/Contrast.md) and [scores](orbits/README.md)
  as diagnostics.
* **C · Earlier observations of moving objects.** At equal search area the
  orbit ensemble missed two more earlier positions than linear motion.
  No object passed the image check on both dates. Stop on this archive
  sample. [Locked comparison on real positions](precovery/README.md)
* **Required audit.** Retain a [census of rare outcomes](audit/README.md).
  [Short-period controls](audit/controls/README.md) exposed a gap for
  long periods. [Offline review](audit/extended/README.md) of 96 extended
  fits was incomplete for 64. Preserve those unknown outcomes.

[**05 and 17 · Spectroscopy first**](blind/README.md) tested a new ranking
on 260 stars and three versions of 192 control backgrounds. At equal budget
it disagreed with 45 of 75 primary references versus 44 for the baseline.
Keep the mathematical distance as a diagnostic. Reject this ranking.

## Decision register

A decision applies to the tested method and data. A held question has no
active task until its stated condition changes. A diagnostic may explain
an error without conferring any right to change ranking or suppress data.

| ID | Decision and evidence | What would justify another test or end it |
|---|---|---|
| 01 · Baseline leakage | **Counterexample established.** A five-point example gives 2,440 ppm of false depth. A wider mask also lost 56 events in a [later test](../round-three/README.md). | Stop wholesale deletion. Use the [sample-level projection](../round-three/math/README.md) for diagnosis. Any detector change must preserve response and event coverage. |
| 02 · Add one cause | **Diagnostic only.** On 64 reused backgrounds, four scenes per background separated missing periods from weaker responses. Full masking recovered 33 pairs. [Identical flux from different causes](../round-three/controls/README.md) limits interpretation. | Require a pixel-level intervention with both sources, either alone and neither. Stop if one source alone generates the other claim or its position is unresolved. |
| 03 · Missing periods | **Reject the tested shortcut.** The locally locked two-search hybrid reduced proposal CPU time by 55.3%, scoring 170 vs 168 of 448 pairs. Review slots rose from 196 to 199. A [different fresh test](../round-ten/trial/README.md) also failed its review ceiling, 25 vs 12. | Keep repeated masking as reference. No retrospective relaxation of review caps. A new method would need equal-budget controls and fresh success. |
| 04 · Copied eclipses | **Stop the tested correction.** [One historical family](copied/README.md) gave 23.03 ppm raw error on the omitted orientation. Calibrated error was 46.28 vs 39.65 ppm for zero. All 51 geometries pointed one way. | Only revisit with opposite-side controls, unrelated donors and a calibrated prediction that beats zero and shifted controls on new channels. |
| 05 · Identifiable orbits | **Reject the [distance cap](blind/README.md).** [Fixed clocks and free common depth](orbits/Contrast.md) give exact equality for twins and a worst-case deletion distance. [Measured repeatability](orbits/repeat/README.md) did not establish orbital identity. [Paired velocities](orbits/velocity/README.md) resolved 0 of 15 disputes, with just one eligible. | Retain ambiguous alternatives. Require independent orbital references, block isolation and fewer wrong calls at equal coverage by difficulty before any classifier claim. |
| 06 · Faint tracks | **Stop this sample.** [Synthetic image gains](../round-eleven/motion/README.md) did not settle measured-track prediction. [Real earlier-night containment](precovery/README.md) was 84/106 vs 86/106 at equal area. | Require suitable measured arcs and images across dates before another pixel trial. Stop if false links, throughput or third-night checks fail at matched cost. |
| 07 · Source attribution | **Blocked by 04 and signal loss.** [Neither estimator](copied/README.md#07--can-the-detector-also-preserve-a-neighbour) passed sensitivity and preservation on the same family in both quarters (0/7). [A later source study](../round-eleven/sources/README.md) supplied no specialist-ready case. | Require simultaneous recovery of the copy and a real neighbouring signal at the correct positions across orientations. Abstain on unresolved blends. |
| 08 · Coupled timing | **Held.** [Real timing forecasts](../round-eleven/timing/README.md) improved five-minute matches from 21 to 39 of 179. That comparison did not identify a gravitational interaction. | Require coverage of a beat timescale and independent events for both clocks. Stop if constant or independent timing wander explains either equally well. |
| 09 · Observable absences | **Blocked by imaging.** [Three earlier dates and three later dates](precovery/README.md) passed the patch test. No object passed both. | Require calibrated sensitivity along each trajectory and verification on another night. Missing data carry zero penalty. |
| 10 · Asteroid crossings | **Deferred.** [04](copied/README.md) did not identify a calibrated response and [06](precovery/README.md) lacked usable multi-night images. | Reopen only if crossings can distinguish mechanisms and predict corrupted stellar pixels on held fields. |
| 11 · Companion physics | **Vetting constraint established.** With mass fraction 0.2, light fractions 0 and 0.4 both give photocentre scale 0.2. [Velocity coverage](../round-six/physical/README.md) can also be insufficient. | Never infer darkness from scale alone. Require a sign or orientation constraint, independent velocities and source attribution. |
| 12 · Infrared motion | **Historical example blocked.** Its estimated displacement was 0.264″ in 14 years. [Reactivated NEOWISE](https://irsa.ipac.caltech.edu/data/WISE/docs/release/NEOWISE/expsup/sec1_1.html) observed W1/W2. The W3 excess lacks a repeat from that mission. | Require measurable displacement in an available band or independent mid-infrared evidence. Stop if shifted positions mimic comovement. |
| 13 · Missing wavelengths | **Held separately.** The historical eight-field DESI pilot could not calibrate anomaly significance. No new DESI trial data were opened here. | Await the dedicated trial decision. Require a withheld band to beat coverage-only and blend explanations on independent fields. |
| 14 · Self-lensing | **Held.** [Brightening controls](../round-three/controls/README.md) show repeated brightening alone is ambiguous. | Require a physically selected sample and an independently observable prediction such as a velocity or occultation. Stop on simulation-only gains. |
| 15 · Quasar echoes | **Deferred, untested.** No direction-and-delay control demonstrated in this programme. | Require known lenses and variable blends with centroid drift. Stop if the delay or direction fails under those controls. |
| 16 · Observation planning | **Closed to further scheduling tests.** The earlier two-model benchmark cannot settle scheduling under multiple viable explanations. 05 and 09 leave key inputs unresolved. | Reopen only for a real instrument need and a prespecified equal-cost comparison including one lost block. |
| 17 · Full-search calibration | **Reject these rare-outcome intervals.** [Paired short-period forecasts](blind/README.md) produced 15 of 53 secondary warnings even without the simulated secondary. [The census](audit/README.md) traced 1,203 confirmations. Geographic check coverage was 21% for nominal 95% intervals on rare fits. [Long-period controls](audit/extended/README.md) left 64/96 incomplete. | Count all rare outcomes. Keep end-to-end physical error rates unresolved until complete histories, labelled impostors, injections and private dispositions exist across fields. |
| 18 · Forecast scoring | **Diagnostic only.** [Shared timing](orbits/README.md) helped when correctly specified and lost under drift in all seven groups. At 525 decisions it recovered 236 true pairs vs 251. | Stop global ranking by this score. Any comparison needs difficult-case coverage, independent readouts and the original two-clock and false-second safeguards. |

## What happens next

The existing opposite-side controls for A failed the combined sensitivity
and preservation check. Leave A and 07 stopped. A new source model must
first explain those failures in **calibrated** pixels. For B, the [external comparison](blind/README.md) found that 155 of 227
measurable main stars had no matching period in the fitted alternatives.
A ranking change cannot address this limitation. For C, check multi-night image availability
before scoring. Do not open fresh cohorts to rescue a failed method.

The broad observatory, routine candidate follow-up and storage maintenance
are separate from this register. Production changes require a frozen
comparison on fresh independent data, all safeguards and manual approval.
Outreach requires separate manual review. No discovery, specialist referral
or publication follows from a high score alone.

## Provenance

The original plan has SHA-256
`e90fe3bcd26e047b9e17890797f1552c51d6849f53502249207cd6b5ed83c6d5`.
The historical four-scene, shortcut, preservation and infrared measurements
come from the operator's 15 December reports. Their input rosters remain
private. The [audit design](audit/Protocol.md), [forecast design](orbits/Protocol.md)
and [motion forecast commitments](precovery/lock.json) precede their respective
measurements in Git. The copied-light diagnostic used an already examined
family. Each linked report distinguishes a public recount from full replay
on private inputs.
