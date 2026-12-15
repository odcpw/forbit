# Can a second night rescue faint moving sources?

**Development only.** We planted synthetic moving objects on nine previously studied ZTF exposures from field 471. One search found 45 of 120 faint tracks where the strongest comparator found 31. It also raised eight alerts on controls against four. At the strictest retrospective cutoff the apparent benefit vanished. All methods remain experimental.

## Results

We used a common calibration budget of at most 2% of 480 control searches. Each method got the same 1,681 trial paths per search. We counted a recovery only if the accepted path stayed within 3 arcseconds of the planted position at every exposure.

| Search | Faint /120 | Medium /120 | Bright /120 | Wrong faint links | Control alerts /480 |
|---|---:|---:|---:|---:|---:|
| Independent nightly peaks | 0 | 4 | 59 | 0 | 5 |
| Highest sum along one orbit | 3 | 41 | 71 | 0 | 8 |
| Independent peaks with orbit check | 31 | 52 | 65 | 2 | 4 |
| Highest weaker-night score along one orbit | 45 | 66 | 72 | 3 | 8 |

The last method gained 18 faint recoveries and lost 4 against the third. It recovered 39 of 60 slow tracks and 6 of 60 fast ones. For 38 of the 60 fast tracks, **no usable trial orbit** came within 3 arcseconds throughout. Finer orbit coverage and detector area still matter.

A single bright night can dominate an ordinary sum. For a candidate path with nightly scores A and B, the last method takes the smaller score, then chooses the path with the largest such minimum. Independent peaks instead select the best path each night before taking the smaller score. We added the stronger orbit check after the first exploratory run. It finds the common orbit closest to those two peaks and rejects the link if any exposure differs by more than 3 arcseconds.

**How much is calibration doing?** We also tried thresholds chosen retrospectively on the evaluation controls. With a ceiling of four false calls the last two methods recovered 37 versus 35 faint tracks in favour of the weaker-night rule. Ties reduced its actual calls to two. At zero calls both recovered just three. These thresholds use the evaluation answers and cannot support validation. [All cutoffs and paired counts](summary.json) include the 1% calibration sensitivity check.

## What the experiment measures

- Five [2 March](extra.json) and four [5 March](../../round-three/motion/images.json) 2021 exposures come from [ZTF at IRSA](https://irsa.ipac.caltech.edu/Missions/ztf.html). We registered and smoothed the pixels and projected out each night's temporal mean. This preserves correlated background residuals. Each simulated orbit was translated to a different patch on each night. Only its motion relative to the predicted positions is physical. The absolute sky coordinates are artificial.
- We integrated off-grid solar two-body orbits from a simulated 8 March anchor, including Palomar observer motion. The two populations start at topocentric distances of 1.2–2.25 and 17–36 AU. The detector sees a noisy position and angular velocity. It uses the [previous geometry](../../round-three/motion/geometry.py) with a midpoint acceleration approximation and samples uncertain range, range rate and angular velocity. The search retains only paths with valid pixels in all nine frames. The ledger keeps failed cases.
- We modelled a Gaussian point response after spatial filtering using each frame's seeing and applied the same temporal subtraction to the planted source. Nominal peak levels 2.5, 3.5 and 5 are in units of robust image noise before time subtraction, with frame-to-frame scatter. No photon noise, trailing, changing mask or independent detector reduction was simulated. Each nightly score sums standardized samples clipped at ±5 and divides by the square root of the frame count. The score has no Gaussian significance interpretation.
- [Calibration and evaluation](ledger.json) use separate simulated orbits and seeds on overlapping images. Each uses 120 placements with four control variants each. The variants are no injection, one strong frame, a single bright night, and two nights displaced from each other by 18 arcseconds on each axis. We calibrate the **entire search maximum** for each method, using a strict cutoff at the tenth highest calibration score and rejecting ties. We make no assumption of independent trial positions.
- The eight weaker-night alerts came from five placements. One hit an unplanted background, one a single-frame event, five a single bright night and one an inconsistent track. Repeated placements and related controls cannot establish an independent survey false-alert rate. A future trial needs disjoint sky and night blocks, a fixed calibration rule, separate faint, wrong-link and false-alert outcomes, and enough independent blocks to pass prospective power checks. This experiment contains zero fresh blocks.

## Replay

Run the following here. The first command uses only the Python 3.10+ standard library. Raw replay used Python 3.13.15, NumPy 2.5.5, SciPy 1.18.1 and Astropy 8.0.3. Keep the adjacent round-three directory in the checkout. Set `MOTION2_CACHE` to a directory containing the nine original FITS cutouts, or use its default under `~/.cache/forbit-round2-motion`. Add `--fetch` to the second command to retrieve missing files via curl if the archive is available. The script verifies every image hash.

```sh
python -I check.py
python -B motion.py | cmp - ledger.json
```

## How much independent sky would the next test need?

The [planning calculation](plan.json) uses a distinct sky field and two unused nights per block. Count one faint trajectory or one preassigned control per block. Split calibration off first. For a mechanism study we would require an exact paired advantage and separately test whether wrong links and control alerts each fall below 5%. These are proposed research tolerances. A survey deployment would need much tighter limits at its actual scale.

For planning, suppose gains and losses are 15% and 5%, with 2.5% wrong links and 1.7% control alerts. Even with 256 faint blocks and 256 control blocks the power for wrong links alone is only 38.1%. Increasing both groups to 768 gives a joint power lower bound of 92.2% under those assumptions. Neither size is available here.

The [metadata census](inventory.json) used existing archive records on 15 December 2026. It counted 963 records but only 78 distinct field numbers seen on multiple nights. This gives an optimistic upper bound of 78 disjoint blocks even if old fields were eligible. Overlapping footprints, shared nights and mask losses can only reduce it. [Inventory code](inventory.py) runs against the station index in read-only mode from its data directory. This changing private archive is optional for reproducing the fixed nine-frame experiment.
