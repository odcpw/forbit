# fOrbit research decisions

**16 December 2026 · No production promotion.** The question is whether the
observatory can make more *correct, independently verified* discoveries at
fixed cost and review burden. We have no demonstrated tenfold improvement
on that measure. This is the decision register for the 18 questions in the
15 December roadmap. Numbers identify questions, with no new round implied.

## What the three main studies settled

* **A · Copied light.** A column response predicted raw eclipse images on an
  omitted Kepler output. After calibration, predicting zero beat that model.
  Stop subtraction. A different mechanism would need opposing geometries
  and independent sources. [Measurements and failed control](copied/README.md)
* **B · Orbital identity.** Even when both eclipse types were sampled, depth
  contrast often left a half-period rival plausible. Joint timing scores
  improved some simulated decisions by changing which cases they answered.
  Keep the ambiguity checks. [Bound and proof](orbits/Contrast.md) ·
  [Forecast scores](orbits/README.md)
* **C · Earlier observations of moving objects.** At equal search area the
  orbit ensemble missed two more earlier positions than linear motion.
  No object passed the image check on both dates. Stop on this archive
  sample. [Locked comparison on real positions](precovery/README.md)
* **Required audit.** The full count exposed a failure in the proposed
  random audit of rare results. The sample often missed all residual
  cases and estimated zero variance. Retain the census. [Experiment 17](audit/README.md)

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
| 05 · Identifiable orbits | **Restricted result established.** [Fixed clocks and free common depth](orbits/Contrast.md) give exact equality for twins and a worst-case deletion distance. In 897 of 1,050 simulations at 100 ppm contrast even a favourable two-model test faces >5% error for a permissible pair. | Retain ambiguous alternatives. Require independent orbital references, block isolation and fewer wrong calls at equal coverage by difficulty before any classifier claim. |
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
| 17 · Full-search calibration | **Reject these rare-outcome intervals.** [The census](audit/README.md) traced 1,203 confirmations. Geographic check coverage for nominal 95% intervals was 21% on clear extended fits. | Count all rare outcomes. Keep end-to-end physical error rates unresolved until complete histories, labelled impostors, injections and private dispositions exist across fields. |
| 18 · Forecast scoring | **Diagnostic only.** [Shared timing](orbits/README.md) helped when correctly specified and lost under drift in all seven groups. At 525 decisions it recovered 236 true pairs vs 251. | Stop global ranking by this score. Any comparison needs difficult-case coverage, independent readouts and the original two-clock and false-second safeguards. |

## What happens next

The existing opposite-side controls for A failed the combined sensitivity
and preservation check. Leave A and 07 stopped. A new source model must
first explain those failures in **calibrated** pixels. For B, independent labels must distinguish
rivals that photometry cannot. For C, check multi-night image availability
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
