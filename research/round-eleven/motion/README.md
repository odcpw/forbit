# Which part of a moving-object forecast transfers?

**16 December 2026.** On five new Pan-STARRS fields the orbit-weighted forecast recovered **133 of 160 bright injections** and **45 of 160 faint injections** in the correct positions. The original grid recovered 98 and 17 respectively. Recentring on the fitted orbit distribution explains nearly all of the bright gain. Averaging flux evidence across paths adds more for faint sources. These are synthetic tracks on real, previously unused images. No astronomical discovery or production change follows.

[Protocol](Protocol.md) · [Input commitment](lock.json) · [Scorer](transfer.py) · [Anonymous decisions](votes.json) · [Recount](report.json)

## Correctly located recoveries

Each row uses the same 32 orbits at two brightness levels. A correct recovery requires valid pixels at all nine planted positions, the submitted track within one arcsecond at every exposure, and a positive third-night flux decision. The full denominator includes missing coverage and failures on the first two nights.

| Field | Gaps in days | Fully covered | Bright grid | Bright mean | Bright integrated | Faint grid | Faint mean | Faint integrated |
|---|---|---:|---:|---:|---:|---:|---:|---:|
| 1 | 1, 1 | 32 | 26 | 32 | 32 | 6 | 9 | 10 |
| 2 | 5, 1 | 32 | 30 | 32 | 32 | 5 | 7 | 9 |
| 3 | 7, 9 | 12 | 4 | 10 | 12 | 1 | 1 | 2 |
| 4 | 3, 4 | 30 | 16 | 30 | 30 | 4 | 11 | 18 |
| 5 | 7, 4 | 27 | 22 | 27 | 27 | 1 | 4 | 6 |
| **Total** | | **133** | **98** | **131** | **133** | **17** | **32** | **45** |

The integrated forecast gained 35 bright recoveries and 28 faint recoveries over the original grid with zero losses. Removing any one field left net gains of 21–33 bright and 14–27 faint. The 160 draws share only five sets of pixels. These ranges measure sensitivity to omitting a field. They cannot give an all-sky confidence interval.

- **Bright.** The refined mean already recovered 131. Integration added two, both in the third field. Of 134 integrated acceptances, one lacked full coverage at the true positions and is excluded. One of the 99 grid acceptances was mislocated. Among 132 covered cases where both methods returned a third-night decision, the integrated method gained 34 over the grid.
- **Faint.** Only 65 of 160 passed the first two nights and 62 reached an integrated third-night decision. The 28 gains over grid all came on shared support. Relative to the mean, integration gained 16 and lost three. Fourteen of the 28 net gains over the grid came from field four alone. The early nomination threshold still limits recovery.
- **Controls.** No method accepted a crossing track or a disappearance. The integrated method tested 134 of 160 in each class. All 133 correctly recovered bright tracks also had explicit rejection of both paired controls. No blank field triggered an early nomination. These controls cannot establish a rate of false discoveries in a full survey.
- **Position uncertainty.** The nominal 90% predicted region contained the actual later track on 127 of 133 evaluable bright draws and 55 of 62 faint draws. These conditional counts exclude untestable forecasts.

The [protocol was published](https://github.com/odcpw/forbit/commit/82d942e68045b9434c3c9876d916e64b1528f61e) before flux scoring. The [input and source hashes were published](https://github.com/odcpw/forbit/commit/eb321bdadeedb10271899d8b17a69063e167ee97) before generating the new injections. The same project managed the simulator and evaluation. This supports a prospective comparison on fresh fields. An independent blind challenge is still required.

## Acquisition and independence

A new private mask excluded 497 observing dates along with previous pointings and stellar locations. We drew 640 northern positions and selected 19 [Pan-STARRS1](https://ps1images.stsci.edu/cgi-bin/ps1cutouts) fields spanning 57 distinct eligible dates. An independent spherical-coordinate check including all allowed offsets found separations above 7.37° between fields, 2.02° from previous motion positions and 0.48° from recorded stellar coordinates.

All 247 requested cutouts arrived, totaling 796,723,200 bytes. Of those, 112 failed the finite-pixel requirement, 11 failed timing checks and six failed the exposure or seeing checks. We stopped attempting a crop as soon as it lost a required night. The first pass retained eight fields on night one, five on night two and three on night three. The two detector-gap passes each added one independent field. We tried 44 crops in total. Only the first successful crop for each date sequence counted.

Five fields supplied valid triplets on all three nights and positive predicted mask support. Each contributed four exposures per night from which the fixed quality rules chose three. The scorer used the same five fields for every method. The selected cells use **mask geometry from all three nights**. The forecasts use flux from nights one and two only. This is conditional on archival coverage and a favorable region within each cutout, so it cannot measure blind all-sky yield.

## Why accepting flux can still give the wrong location

The [integrated model](../../round-ten/motion/README.md#missing-pixels-and-flux-integration) reports the orbit-weighted mean position determined from the first two nights. The third night tests the full predictive distribution. A narrow patch can yield strong flux evidence away from that mean.

For three signed responses with sum $S$ after clipping, write $B(S)$ for the [amplitude-integrated score](../../round-ten/motion/posterior.py). Suppose a subset of paths of total weight $p$ has this sum and the rest contribute a neutral factor of one. The combined score is $1+p[B(S)-1]$. For $S>6\sqrt{3}$ the smallest weight that reaches the decision threshold is

$$
p_{\min}(S)=\frac{B(6\sqrt{3})-1}{B(S)-1}.
$$

At $S=12$ the required weight is about 0.00280, falling to $5.06\times 10^{-9}$ at $S=15$. These are illustrative weights under the working model. They are neither measured false-alarm probabilities nor proof of the cause of any particular mistake. They explain why a flux test alone cannot establish localization.

## Auditing the counts

Each [vote](votes.json) belongs to a field, scene and array index. The same index links a bright trial, a faint trial, a crossing and a disappearance. The blank is evaluated once. Each record contains physical coverage, the two-night nomination flag, three decision codes in grid, mean and integrated order, and membership in the nominal 90% prediction region when evaluable. A dash means no third-night decision. Code `r` is a rejection, `a` an accepted control, `y` a correctly located recovery, `w` an accepted but misplaced position on covered truth and `u` an acceptance without full coverage of the planted path.

The paired `common_` counts restrict both forecasts to testable paths with covered truth. For clean bright recoveries the lower count requires both paired controls to reach a third-night rejection. The upper count also allows missing tests provided neither control was accepted. Subtracting opposite endpoints bounds the clean-count difference under all resolutions of missing control tests. These are finite-sample accounting bounds, with no claim to statistical confidence.

Run from this directory using the [scientific Python environment](../../round-four/README.md).

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
python -BI transfer.py
```

This checks the source digests and reconstructs [the report](report.json) from the anonymous votes. For a custodian replay with the original private archive or its reduced image packet, respectively, run

```sh
python -BI transfer.py "$ROOT" | cmp - votes.json
python -BI transfer.py "$PACKET" --compact | cmp - votes.json
```

The first route also reconstructs the selection, all image receipts and the mask assignments. The second verifies the committed packet and every retained image, then reruns the image reductions, injection, search and scoring. Both use the original observations. Neither is a second independent transfer.

The original acquisition used the commands below with an empty private folder outside Git, the [current motion history](../../round-five/motion/history.py) in `ROOT/recent.json`, the [stellar history](../../round-five/exposure.py) in its parent directory as `history.json` and the Round 10 archive in `TEN`. A fresh collection needs a new comparison and commitment.

```sh
python -BI fields.py "$ROOT" --history "$TEN" --fetch
python -BI transfer.py "$ROOT" --freeze --pack "$PACKET" > new-lock.json
```
