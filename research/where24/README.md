# Which star is eclipsing?

**Retired the forced two-visit score.** Two stars can share the same apparent dip, as in [our earlier timing test](../coverage24/). On 32 new pairs we asked which position carries the variation at a known frequency. The stricter rule picked the Gaia binary in 24 fields and left eight unresolved. The combined score alone made seven wrong assignments, five of them on pairs where *both* visits individually picked the right star. The highest of two bad scores can still be bad.

These are known, strongly variable systems. This exercise tests agreement with [Gaia DR3 eclipsing binary assignments](https://gea.esac.esa.int/archive/documentation/GDR3/Gaia_archive/chap_datamodel/sec_dm_variability_tables/ssec_dm_vari_eclipsing_binary.html). It establishes neither discovery nor readiness to classify planetary transits. No method was promoted.

## The frozen comparison

At each of two proposed positions we measured the strength and phase of the first four harmonics of the Gaia frequency. The two TESS visits saw the same sky at different orientations. Can the pattern in one predict the other? We compared individual visits, a score for prediction in both directions and a stricter rule that can abstain. The latter requires agreement between visits, scores and three assumed image widths, acceptable rotation, and a positive score above all 15 competing frequencies. See the [protocol](Protocol.md) and [original totals](results.json).

| Rule | Agrees with Gaia | Disagrees | Unresolved |
|---|---:|---:|---:|
| Brighter star in Gaia G | 23 | 9 | 0 |
| Earlier TESS visit | 29 | 2 | 1 |
| Later TESS visit | 31 | 0 | 1 |
| Combined prediction score | 24 | 7 | 1 |
| Strict decision | 24 | 0 | 8 |

The strict rule agreed on seven of nine pairs where Gaia assigned the signal to the fainter star. It held the other two. For separations below 21 arcseconds, it agreed on four of five and held one. These subgroups overlap. Pair 8 in the atlas shows an example. The eclipsing source, Gaia DR3 5483785282570946048, is 0.73 magnitudes fainter than its neighbour. The two positions are only 13.95 arcseconds apart. Both visits recovered it.

The later visit looks perfect until we ask it the wrong question. Even at an unrelated frequency, it picked the Gaia binary in **29 of 31** scored fields. A forced choice can locate a variable source without proving which frequency it varies at. The strict rule gave **zero decisions at the placebo frequency** across those same 31. One placebo per field and a shared camera cannot establish a survey false-alarm rate.

Our starting point was [Higgins and Bell's frequency localization method](https://arxiv.org/abs/2204.06020). We used a simple Gaussian response and two fixed positions. We did not run their calibrated instrument model. This study cannot show an improvement over their method.

## What went wrong

The following checks came **after** the answer key was opened. They explain weaknesses and leave the original counts intact. [Per-field diagnostics](diagnostics.json) include the physical footprints and score components.

1. **Coverage.** We fixed 64 visits. One [position was outside sector 1](https://mast.stsci.edu/tesscut/api/v0.1/sector?ra=103.0776512&dec=-55.9255842). We kept that field unresolved. All 63 returned images passed our time and sky-coordinate checks. Those checks missed the detector's non-imaging columns. The [TESS Instrument Handbook, Figure 4.3](https://archive.stsci.edu/files/live/sites/mast/files/home/missions-and-data/active-missions/tess/_documents/TESS_Instrument_Handbook_v0.1.pdf#page=25) places imaging pixels in columns 45–2092 and rows 1–2048, counting from one. Three early images had **zero** imaging pixels. Two others had only 63 or 54 out of 81. Pair 9 illustrates a complete miss. Pair 18 passed the strict rule with only 54 imaging pixels in its first visit. The new [header check](footprint.py) flags all five before photometry. It is a separate research check and did not determine eligibility in this run.
2. **Negative scores.** In all seven incorrect combined assignments, predicting the other visit was worse than predicting zero for *both* stars. Picking the less negative score favoured the neighbour. Four of those seven fields had detector clipping or a complete miss. Three had full imaging coverage. Detector geometry alone cannot explain the failures. Of the 26 pairs with two fully imaged stamps, 23 passed the strict rule. This is a retrospective subset.
3. **Leakage.** We subtracted the fitted four harmonics at the Gaia frequency from each later-visit light curve, keeping the same sample times and trends in the refit. The forced placebo agreement fell from 29 to 24 of 31. Across the placebo and 15 other frequencies it fell from 457 to 360 of 496 choices. These are repeated measurements on 31 fields. The decrease is consistent with leakage of real variability into unrelated fits. Residual agreement remains high. This diagnostic cannot separate other harmonics, remaining stellar variability and instrument effects.

The final field list comes from one southern region. All scored fields used camera 4. All the later views used the same detector, CCD 1. Orientation changes ranged from 69.91° to 70.43°. The field selection rejected already flagged variable rivals and allowed additional stars in the image. The binary positions and frequencies came from the same catalogue. Independent pixel calculations check the arithmetic, while a third source or a mistaken catalogue attribution could still fool both.

## How to inspect or replay

The [field list](fields.json) includes the hash of a separate Gaia key and the private exposure inventory hashes. We committed the protocol, inputs and scoring code in `41b80e1` before asking for pixels. We committed the [cadence and geometry lock](coverage.json) in `56f8353` before reading flux and the [decisions](predictions.json) in `1e2bd73` before joining [the key](key.json). These were local commits under one operator's control. Anyone with sky positions could independently look up the labels. The exposure inventory can only exclude previously recorded targets and pointings.

Use the [registered environment](registration.json) from the repository root. The first two commands need no network or archive access. Use the selector to visit each field and switch sky subtraction on and off. Hatching marks pixels outside the physical imaging area. The maps show harmonic amplitude, with a shared scale across both visits for each pair and display mode.

```sh
H=research/where24
python -BI "$H/report.py" | cmp - "$H/results.json"
python -BI "$H/atlas.py" "$H/maps.json" > where24.html
```

With the original 63 ZIP files retained under `D` on the station, the following commands check the byte-for-byte replay, independent per-pixel fits and the later diagnostics. The second fit uses pivoted QR on 81 time series before projecting onto the candidate profiles. It independently evaluates the scores by subtracting the squared difference between visits from the mean power. It takes the stored frequencies and detector positions as inputs. Newly generated TESScut files can have different hashes.

```sh
D="$HOME/.local/share/forbit/where24"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python -BI "$H/localize.py" replay "$D"
python -BI "$H/verify_pixels.py" "$D"
python -BI "$H/diagnose.py" "$D" | cmp - "$H/diagnostics.json"
```

For new 9 by 9 [TESScut](https://mast.stsci.edu/tesscut/) files, run `python -BI "$H/footprint.py" "$D"/*.zip` before any flux read. It returns a JSON record per stamp. Exit 1 on this batch is expected because five footprints fail. A new protocol should apply this check before locking coverage, preserve missing pairs, and avoid substitutions based on brightness.

**Decision on 23 December 2026.** The forced two-visit score lost five correct assignments and recovered none compared to the early observation. Retain it for reproducing this trial only. The strict two-visit version remains unvalidated. Do not tune either one on these 32 fields. The [next comparison](../compare25/Protocol.md) uses independent fields on all four cameras. It tests the single-visit component against the published TESS_Localize solver at a shared nominal error budget. It does not validate combining visits.
