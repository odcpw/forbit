# Can the observing times tell us which TESS visit to use?

**Yes for coverage. We still need to identify which star dimmed.** Among 36 known planet hosts, the latest TESS visit provided a usable comparison on 12. Choosing by timestamps and quality flags raised that to 20. We saw the predicted dip win on six stars using the latest visit and nine using the chosen visit. All three extra wins came from the eight newly measurable stars. No outcome changed on the 12 stars we could already measure.

Keep both methods experimental. The ordinary timing rule also triggered more often on unrelated stars. Requiring consistent wins cut these triggers sharply, but it still passed both stars in eight nearby binary fields. Nothing here changes the broad search, promotes a method or identifies a new planet.

## Results on withheld brightness data

We tested a published clock against evenly spaced alternative phases on the same star. To trigger, the predicted dip had to be positive and deeper than all the alternatives. The stricter rule also required a win in more than half of the individual cycles. We fixed the [rules](Protocol.md) before requesting data.

| Group | Enrolled | Usable latest → chosen | Latest triggers | Chosen triggers | Chosen with repeat rule |
|---|---:|---:|---:|---:|---:|
| Known planet hosts | 36 | 12 → 20 | 6 | 9 | 6 |
| Eclipsing binaries | 24 | 18 → 20 | 16 | 19 | 18 |
| Distant stars with unrelated clocks | 59 | 30 → 39 | 5 | 12 | 1 |
| Simulated noise on real timestamps | 60 | 30 → 40 | 9 | 13 | 1 |
| Binary in a neighbouring pair | 24 | 21 | — | 16 | 16 |
| Nearby star on the binary clock | 24 | 17 | — | 10 | 8 |

The two rows for nearby pairs share a single visit per field. The 60 simulations reuse the timing of the first two groups. They add no observed stars. Each row keeps missing or invalid measurements in its enrolled count. Trigger counts are neither planet classifications nor survey-wide false-alarm rates. The phase count ranged from two to eight, so different clocks have different chances of winning by accident.

- **Planets.** K2-182 b, XO-5 b and K2-42 b account for the three extra wins. K2-42 b won one of two cycles and failed the repeat rule. The other two passed it. On the latest visits alone four planet hosts passed the repeat rule. On the chosen visits six did. The selected visit was earlier for 26 of 36 hosts, so accumulated timing drift can also differ.
- **Like-for-like controls.** In a descriptive split by clock type, the same 20 planet clocks were measurable on both the planet host and the distant comparison. The ordinary rule triggered on nine hosts and seven comparisons. The repeat rule left six hosts and zero comparisons. The sample is too small to claim a negligible error rate. The other 16 planet clocks had no usable comparison in either arm.
- **Gains and losses.** For the eclipsing binaries the coverage rule gained three triggers and lost none. Two gains were on stars measurable either way. Distant controls gained nine triggers and lost two, including seven gains and two losses on jointly measurable stars. Simulated noise gained five and lost one, including three gains and one loss on jointly measurable trials.
- **Location.** Of 24 binary pairs, 17 had both apertures measurable. Nine triggered in both apertures, five only on the binary, one only on the neighbour and two in neither. Eight pairs passed the repeat rule on both stars. A shared timing signal can arise from contamination or other common effects. This does not establish leakage in any particular field.

The next experiment should test source location on new fields with a known variable and an independently localized neighbour. Keep both sources in the model and compare their predictions for the pattern of light lost across individual pixels. A repeated signal on its own cannot resolve this ambiguity.

## Five ten-visit tests

Only three binary hosts and two unrelated comparison stars had ten registered visits. No planet host did. The [rank calculation](../calibration23/) assigns the worst rank to a missing measurement. It also tests the effect of removing the strongest visit.

| TIC | Clock | Visits missing a score | Exact rank tail after dropping the best visit |
|---|---|---:|---:|
| 229740848 | Binary | 0 | 1 / 134,217,728 |
| 260192157 | Binary | 7 | 1 |
| 306900161 | Binary | 2 | 85,943 / 10,077,696 |
| 229710150 | Distant | 0 | 16,693,104 / 134,217,728 |
| 306736831 | Distant | 2 | 7,236,576 / 10,077,696 |

TIC 229740848 won all ten visits. An actual binary can produce exceptionally consistent timing. The fractions describe a model with independent visits and exchangeable phases, neither established here. This small sample checks the calculation and illustrates why timing alone cannot classify a planet.

## Audit trail

All 402 requested products arrived for 167 stars in 56 sectors. The [published coverage lock](https://github.com/odcpw/forbit/commit/acea8315b21602332bdb7d5b23c7899dd855f408) preceded the first flux read. The reverse timestamp calculation reproduced all 402 index selections, covering 2,112 cycles and 101,196 matched offsets. Of 259 products with adequate timing, four neighbouring stars had invalid locked measurements and were left unscored. The other 143 products lacked enough common coverage. This left 255 scored products in [the complete record](results.json).

At a duration of exactly 2.4 hours the registered floating-point calculation kept 17 two-minute steps on either side of the centre instead of 18. This affected K2-77 b and its distant comparison. An independent timestamps-only calculation using 18 steps still gave exactly one common cycle in all six visits. Both stars stayed below the two-cycle minimum. We retained the registered grid.

The original scorer's built-in recount and replay compare Python tuples with lists loaded from JSON. This makes them report a mismatch for the ten exact fractions despite identical integers. We preserved the registered files. The separate [replay command](replay.py) compares the serialized totals and then reproduces the entire output in a temporary directory. The raw replay matched the original result byte for byte. A second [independent calculation](independent.py) checked the integer tails and group counts without importing the scorer.

## What was withheld

We published [the clocks, software, roster and comparison rules](https://github.com/odcpw/forbit/commit/de87d4746e5ae750be1f9dea2ac0496141b6d301) before requesting photometry. In the first pass the archive files were hashed intact, but the only data columns used were TIME and QUALITY. Pipeline quality flags can themselves depend on the observations. No brightness or uncertainty filter entered the visit choice.

We then published [the coverage receipt](coverage.json) before scoring. It binds the product, number of cycles, matched offset count and exact ordered row selection for each visit. The private run marks the batch consumed before reading photometry. A later repeat only checks the result. The same team controlled the files and commits. The exclusion inventory screens prior targets and pointings and cannot establish that nobody ever saw a nearby pixel.

The [planet clocks](https://exoplanetarchive.ipac.caltech.edu/docs/API_PS_columns.html) came from pre-2018 references. For 20 of the 36 clocks the source gave BJD without a time standard, treated here as TDB. Older epochs can accumulate timing error. [TESS-EBs](https://stdatu.stsci.edu/hlsp/tess-ebs) supplied the binary phase zero and a duration proxy. Our test visits for binaries begin in 2022 or later. Phase zero need not be the deepest dip. In particular TIC 229585356 has a fitted primary near the opposite phase. We kept the registered clock.

The distant stars inherit an unrelated clock and share camera, detector and sectors with the corresponding source. We could match 59 of 60 sources. TIC 260192157 lacked a match. The median target-list magnitude difference was 0.07, but seven matches differed by over 0.5 magnitudes, up to 4.56. An unrelated star can itself vary. The noise-only trials have no transits by construction and simplify real detector and stellar noise.

## How to check it

From the repository root, the small offline audit needs only Python 3.10 or newer. It recomputes visit choices, paired counts, ranks and exact tails by inclusion–exclusion from the published scores. It takes the per-cycle win counts as given.

```sh
python -BI research/coverage24/independent.py research/coverage24
```

The registered software uses Python 3.13.15, NumPy 2.5.5, SciPy 1.18.1 and Astropy 8.0.3. Use the code from this experiment's release if the dependencies listed in [registration.json](registration.json) have changed. The following command checks the original code hashes and recomputes the published counts without fetching data.

```sh
python -BI research/coverage24/replay.py
```

To reconstruct the measurements, use a separate cache outside the repository. The optional download reads the exact public SPOC files in [roster.json](roster.json) from MAST public storage, under 1 GiB total. Omit `--fetch` to require existing files under `CACHE/fits`. A changed archive product or row selection stops the replay. Product reprocessing may make historical files unavailable. Replaying measurements cannot restore blindness.

```sh
python -BI research/coverage24/replay.py "$HOME/forbit-replay-24" --fetch
```

To check coverage independently on the original working directory containing `fits/` and `coverage.json`, use `python -BI research/coverage24/geometry.py DIRECTORY research/coverage24/roster.json`. This verifier maps each actual timestamp back to its phase, flank and offset. The study code instead starts from the requested times and searches for matching samples. Enrollment itself uses private exposure inventories. The published roster and source hashes allow the measurement comparison to be reproduced without those inventories.
