# Looking for earlier asteroid detections at a fixed search budget

**Keep the five-state forecast experimental.** It located more injected tracks per 1,681 tested positions than either fixed-shape search. It took more CPU per recovered catalogue track and lost to the circle in one field. No new astronomical detection follows from the test.

## What was blind

The [protocol](protocol.md) froze one challenger, two comparators, a diagnostic, case counts, error and false-link rules, CPU throughput and field-level criteria. The candidate search saw a noisy later position and velocity, an imaging grid and four earlier maps. We locked the [software and source digests](results/lock.json), committed the [case roster and hidden truth hash](results/commit.json), sealed [all predictions](results/predictions.json), then [revealed the seed and truth](results/reveal.json). These are local timestamps and hashes. The same machine had access to all stages.

The five other sky region and date pairs supplied new trajectory examples for this comparison. Acquisition checked response type before the freeze. The test excluded all numbered objects in either development cone, all three earlier pilot asteroids and previously selected test numbers. We did not check the complete exposure history of other surveys. These cases are now spent.

We used public [SkyBoT](https://ssp.imcce.fr/webservices/skybot/api/conesearch/) ephemerides for Palomar I41 at two epochs three days apart. The five regions, selected dates, cone settings and acquisition code are in [fetch.py](fetch.py). We drew 120 distinct numbered bodies per region with valid matches. Independently, we generated 64 circular, slower orbits per region. For each population, one quarter of trials retained the background alone. In the remaining trials we added apparent trajectories at three controlled strengths.

**All backgrounds reuse a single previously studied field.** During acquisition, the IRSA metadata services returned database errors and a fresh cutout request failed. We therefore used the same four calibrated [ZTF](https://irsa.ipac.caltech.edu/Missions/ztf.html) images from March 5, 2021 in field 471, CCD 7 Q1 for every region. No association is claimed between an ephemeris and a real image source. This tests the transfer of search geometry conditional on a later measured arc. It cannot establish transfer to unseen detector fields, production precision or a real-sky completeness function.

## Results

| Search geometry | Catalogue recovered / 450 | Two fainter levels / 300 | Circular recovered / 240 | Wrong on planted / 690 | Blank alerts / 230 | Cases per CPU second |
|---|---:|---:|---:|---:|---:|---:|
| Isotropic circle | 140 | 43 | 105 | 2 | 0 | 2,243 |
| Fixed east-west ellipse | 157 | 43 | 101 | 2 | 0 | 2,250 |
| Full ensemble diagnostic | 160 | 44 | 105 | 3 | 0 | 674 |
| Five-state physics ellipse | 167 | 47 | 105 | 2 | 0 | 1,842 |

The catalogue trial includes 150 additional blank opportunities. The circular trial includes 80 more. Wrong links are accepted peaks more than 3″ from the injected path in at least one exposure. Blank alerts are accepted peaks without any planted signal. The 230 blank regions overlap in a shared sky background, so zero calls cannot establish a survey false-link rate.

Each arm evaluated 1,546,520 paths. Invalid positions due to common masks vary slightly with the footprint. The physical search gained 13 catalogue recoveries and lost three against the east ellipse. Against the circle it gained 35 and lost eight. The field-level recovery counts, each out of 90, were as follows.

| Field | Circle | East | Five-state |
|---|---:|---:|---:|
| F1 | 24 | 29 | 34 |
| F2 | 26 | 34 | 35 |
| F3 | 33 | 35 | 36 |
| F4 | 28 | 34 | 35 |
| F5 | 29 | 25 | 27 |

[The frozen decision](results/summary.json) requires gains against both comparators in every field. F5 failed. The CPU gate counts catalogue recoveries per CPU second spent processing the full paired population, including controls. The circle achieved 341, the east ellipse 384 and the physical search 334. These short one-machine CPU timings exclude shared preparation, decoding and I/O. The proposal and pixel search ran in an interleaved order, with lazy templates and common observer ephemerides. Equal path counts do not imply equal processor time.

## Why some tracks were missed

[Post-score analysis](decomposition.json) examined **all** 450 planted catalogue tracks. The search cannot recover a path if no trial shift lies within 3″ in all four exposures. The physical ellipse reduced that geometric loss from 121 to 63 compared with the circle. Relative to the east ellipse the loss fell from 76 to 63.

Of 450 cases the physical ellipse recovered 167, missed 63 geometrically, lost 6 behind masks, had 213 with no sufficiently strong correct shift and picked a stronger competing peak once. At the faintest level only 2 of 150 were recovered. Of those 150, 127 had an in-bounds unmasked shift but inadequate combined signal or per-frame support. The strongest opportunity for follow-up is sensitivity at an unchanged false-link and compute budget, followed by an independent test on other detector data. No cut was changed.

## Methods and scope

All arms use the same nominal topocentric distance, 1.65 AU for faster objects and 24 AU for slow ones, and the same solar two-body midpoint acceleration and observer correction. The physical candidate evaluates the nominal path plus two range and two radial-velocity perturbations. The two secants form the columns of a local response matrix. Their outer products plus an isotropic variance floor set the principal axes and elongation of an equal-area integer search. The larger ensemble weights bound solutions over a range and range-rate grid. All arms search only translations of the common nominal path. They do not fit separate intra-night velocities per grid position.

The four images were registered, smoothed and robustly standardized. We modelled a point response **after spatial filtering** and subtracted its temporal mean using the same linear projection as for the measured backgrounds. We held the source mask fixed and did not simulate photon statistics, changing colours, trailing, the full detector or repeated archival reduction. Peak levels of 2.5, 3.5 and 5 are ratios to an image-scale noise estimate before temporal subtraction. They are neither magnitudes nor false-alarm probabilities. The catalogue path uses the reported tangent rate for the intra-night segment. The slow secondary uses an ideal circular orbit. All anchors add random astrometric errors.

This exploratory mixture of [heliocentric linking](https://doi.org/10.3847/1538-3881/aad69a) and [digital tracking](https://epyc.astro.washington.edu/~kbmod/user_manual/overview.html) does not benchmark those external packages or establish novelty.

## Replay

The lightweight check needs only Python 3.10 or newer. It validates the local code and commitment chain, balanced denominators, paired decisions, thresholds available in the ledger, and recovery and failure counts. It does not read the telescope archive.

```sh
python -I check.py
```

For full regeneration use Python 3.13.15, NumPy 2.5.5, SciPy 1.18.1, Astropy 8.0.3 and bash. curl is needed for new retrieval. The source snapshot used 52,497,577 bytes of images and ephemerides. The replay writes intermediate arrays under a new temporary directory and retains them for inspection. Allow approximately 1 GB of free disk and 2 GB of working memory.

```sh
bash replay.sh --cached
# Or acquire missing public inputs, subject to archive availability.
bash replay.sh --fetch
```

MOTION2_CACHE identifies the directory containing the [four ZTF files](images.json) and MOTION3_CACHE the 12 SkyBoT text responses. Defaults are under ~/.cache/forbit-round2-motion and ~/.cache/forbit-round3-motion. Public responses may change as orbits improve. Even an identical table can carry a different query ticket. Replay reports input changes and fails if generated case digests, decisions, truth or recovery counts diverge. It compares the [failure breakdown](explain.py) separately and ignores CPU timing differences. A clean repeat using the original cached inputs matched all 920 generated arrays and all 3,680 method decisions. The original source responses are excluded from this package.
