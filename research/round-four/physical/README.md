# Which star produced the dip?

**Development only.** The [previous flux twins](../../round-three/controls/README.md) motivate asking two separate questions. Which star lost light during the event? Does the target star's velocity follow the predicted orbit at a physically significant amplitude? There is no automatic rejection, promotion or outreach.

## Real catalogue measurements on spent controls

We matched the same 7,082 already reviewed controls to the [KBONUS source catalogue](https://archive.stsci.edu/hlsp/kbonus-bkg) and checked the [Kepler–Gaia DR3 table](https://doi.org/10.26093/cds/vizier.36960243) from [Godoy-Rivera et al.](https://doi.org/10.1051/0004-6361/202348735). Both KIC and Gaia DR3 identifiers had to agree, with ambiguous links held out. The catalogue context combines RUWE ≥ 1.4, a positive radial velocity variability flag, a non-single-star entry or a colour–magnitude classification of photometric binary. Flags overlap. Absence of an RV flag gives no assurance of RV coverage.

| Spent control | Hosts | Linked to Kepler–Gaia | Any context flag | Two or more |
|---|---:|---:|---:|---:|
| Planet | 6,862 | 5,488 | 1,063 | 225 |
| Binary | 203 | 99 | 8 | 3 |
| Blend | 11 | 6 | 0 | 0 |
| Inversion | 6 | 2 | 1 | 0 |

A catalogue veto would have held 1,063 planted planets. The catalogue describes the real host before injection. A flag cannot explain a synthetic event. The table missed **all 1,479 hosts outside DR25**, although 1,478 have KBONUS mean BP and RP magnitudes in the range 0–30. These are baseline colours. Measuring eclipse colour requires observations during the event.

A second check asks whether even extinguishing all other sources could produce a given aperture dip. For a target light fraction *c*, the nominal maximum is *1 − c*. Using the catalogue minimum CROWDSAP as *c*, both measured SAP windows exceeded that budget in **3/11** clear blend injections. The simulator scales aperture depths without enforcing a source-by-source flux budget. Noise, time-varying apertures and crowding errors also affect this comparison. A physical test needs image-level injections.

## Matched simulated follow-up

[The experiment](experiment.py) uses the same 7,039.47 ppm white-light depth, scene geometry and noise draws for each of three alternatives. Each scene contains two projected source locations, two 9 × 9 difference images at orthogonal rolls, two band depths and twelve visits measuring target velocity. There are 576 paired scenes across four separations, three signal strengths and two colour contrasts. The PSF width and centring vary around the fitting model. These are idealised diagnostics with prescribed depth and masses, without a coupled stellar evolution or eclipse model. No telescope measured these velocities or event images.

[The diagnostic](attribution.py) fits the amount of missing light at each preselected position, allowing a constant image background. Each roll requires positive signal-to-noise ≥ 5, a χ² advantage ≥ 25 and an acceptable residual. Both rolls must agree. Two-band depths can expose conflicts. The method draws on [Kepler difference imaging](https://arxiv.org/abs/1303.0052). For on-target events it fits an offset and amplitude to the [Keplerian velocity curve](https://arxiv.org/abs/0909.4758) with fixed period, conjunction, eccentricity and periastron angle. With a 0.40 solar mass primary floor, a 0.08 solar mass companion and an edge-on four-day orbit at eccentricity 0.5, the comparison amplitude is 20.21 km/s. The fitted amplitude minus five formal standard errors must exceed that value even after dropping any one visit. These are heuristics conditional on a known orbit and correct source assignment.

| Additional review flag | 0.12 pixel | 0.4 pixel | 1 pixel | 2 pixels | Total |
|---|---:|---:|---:|---:|---:|
| Binary, inspect mass | 0 | 49 | 100 | 125 | 274/576 |
| Blend, inspect offset | 0 | 51 | 100 | 120 | 271/576 |
| Planet, any flag | 0 | 0 | 0 | 0 | 0/576 |

**A shared identity error defeats replication.** Deliberately interchanging the source assignments in both images and colours with RV unavailable falsely flagged 279/576 planets. Two rolls can repeat one bad association. Source identity and epoch propagation need independent verification before interpretation. The nominal colour data alone added no blend flags. A missing second roll, missing binary velocities or a quarter-period phase error yielded no flags. In a compound scene with both a blend and a massive target companion, the initial design returned five offset flags. Retaining high RV scatter as a conflict even with inadequate phase leverage removed those five in development. All scenarios are spent.

## Independent astrometric check after the swap failure

The new `anchored` entry point first projects a separately measured position and proper motion for **each** star from 2016 to the 2012 observation epoch. Each roll uses its own external plate solution. Measurements have a separate random stream and share only the underlying simulated sky and camera geometry. No event depth, label or colour enters this check. In tangent-plane pixel units, the largest propagated variance under independent isotropic position and motion errors is

    σ² = σplate² + σposition² + Δt² σmotion² + (σepoch² + σtime²)(‖motion‖² + σmotion²).

Each template centre must lie within 3σ of its own prediction and beyond 5σ of the other prediction in both rolls. Missing, malformed, ambiguous or conflicting references cause abstention. This simplified model assumes exact rotation angles, no parallax and no position–motion covariance. The reference position error is 0.015 pixel, motion error 0.004 pixel/year, epoch errors 0.01 year and plate allowance 0.03 pixel. These are design choices.

| Same 576 planet scenes | Offset flags | Identity abstentions |
|---|---:|---:|
| Swapped assignments without the check | 279 | — |
| Swapped assignments with an independent reference | 0 | 576 |
| Wrong reference only | 0 | 576 |
| Both assignments and reference swapped together | 277 | 149 |
| Missing second anchor or 1 pixel/year motion uncertainty, each | 0 | 576 |

The check retained **272/274** mass flags and **269/271** offset flags with correct assignments. It abstained on 149/576 ordinary scenes, including 142 ambiguous pairs. The remaining 277 false flags when both labels were reversed show why a second copy of one identification cannot verify it. These are follow-up stress tests on the same simulated cases.

## Replay and next test

Run from this directory with Python 3.11+ and NumPy 2.5.5. The [anonymous cells](cells.json) encode RUWE, RV, NSS and colour–magnitude flags in four positions using r, v, n and c. A dash means no flag and a question mark means missing. The [coverage summary](coverage.json) and [simulation](simulation.json) keep these two kinds of evidence separate.

```sh
python -BI context.py | diff - coverage.json
python -BI experiment.py | diff - simulation.json
```

Optional re-extraction requires authorized SSH access to the original station, its frozen trial records and source FITS, and Astropy in the station environment. Download the whole public table so the roster stays private. The script hashes the sorted data lines, excluding service headers.

```sh
curl -fsSL "$(python -BI context.py --url)" -o /tmp/kepler-gaia.tsv
python -BI context.py --extract /tmp/kepler-gaia.tsv HOST | diff - cells.json
```

The [power plan](plan.json) is prospective. It needs independent, previously unseen scenes with external truth and validated source assignments. Count at most one host per scene, include missing evidence in denominators and score only correctly attributed additional flags for binaries and blends. Count either advisory against planet retention. A plan alone cannot authorize a trial.
