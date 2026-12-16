# When a moving source lands between predicted pixels

**Development study, 16 December 2026.** Integrating over predicted paths recovered all eight bright injections in a fresh Pan-STARRS field. Both point predictions recovered two. Only one of the six fields supplied three usable nights. No faint source reached the forecast in the initial eight draws. These are simulated sources on real images. We make no discovery or promotion claim.

[Original measurements](summary.json) · [Additional development draws](sensitivity.json)

## Original paired experiment

| Test | Cases | Passed two nights | Grid | Refined mean | Integrated flux |
|---|---:|---:|---:|---:|---:|
| Bright recoveries | 8 | 8 | 2 | 2 | 8 |
| Faint recoveries | 8 | 0 | 0 | 0 | 0 |
| False links on crossing tracks | 8 | 8 | 0 | 0 | 0 |
| False links when the source disappears | 8 | 8 | 0 | 0 | 0 |
| Unmodified field | 1 | 0 | 0 | 0 | 0 |

The early grid proposed 32,886 paths and measured 32,564 with valid pixel support. All eight bright sources had full injected coverage. The original point forecast fell within one arcsecond throughout four paths. The refined means met that positional criterion in all eight, yet the exact predicted pixels passed the flux threshold in only two. Averaging over nearby physically plausible paths instead recovered all eight. Each control that reached a forecast had a valid test in all methods.

The [previous injection model](../../round-eight/motion/README.md) draws distances between 37 and 44 AU, slightly noncircular motions and positions throughout the chosen cell. Bright and faint peak responses are eight and five in normalized units. A crossing control substitutes a different bound orbit from night two onward that intersects the first orbit on that night. A disappearance control uses the identical early bright signal but no continuation.

The archive supplied 43 cutouts totaling 138,706,560 bytes across 11 dates. Early stopping skipped the remaining 28 of 71 planned products. Those skips appear as missing in the reduction ledger. Of the retrieved cutouts, 13 had too few finite pixels, two failed timing and one failed a profile requirement. Four fields lost an early night. The supplemental field lost night three. The surviving sequence had a one-day gap followed by a three-day gap.

## Stress test on the same field

We selected this check **after** seeing the eight original results. [Increasing the integration density](sensitivity.py) from 1,600 to 20,736 proposed states changed no original decision. We then generated 128 further paired draws using the unchanged methods.

| New draws in the same cell | Entered forecast | Grid recoveries | Mean recoveries | Integrated recoveries | Misplaced integrated acceptances |
|---|---:|---:|---:|---:|---:|
| 128 bright | 128 | 22 | 79 | 123 | 5 |
| 128 faint | 18 | 1 | 0 | 6 | 1 |

The integrated method accepted every additional bright case, including five whose reported positions missed the one-arcsecond tolerance. The nominal 90% forecast radius contained the true third-night path for 117/128 bright cases and 16/18 faint forecasts. The mean bright radius was 0.918″. No method accepted any of 128 additional crossings or 128 disappearances. Reusing one set of pixels can make every control similarly easy. These draws cannot establish reliability on other fields.

This sample isolates a useful mechanism and two risks. A broad prediction can recover flux without accurate localization. Most faint cases fail before any forecast can help. A new experiment should use independent nights and fields, model source variability and require accurate positions as well as recovery. The numerical development also used already spent round-nine images for a trial run before scoring this field.

## What we changed

A single estimate from two nights can miss a moving source by several pixels when extrapolated. [Bernstein & Khushalani](https://arxiv.org/abs/astro-ph/0008348) discuss the large degeneracies of short observed arcs. [Smotherman et al.](https://doi.org/10.3847/1538-3881/ac22ff) describe motion searches using stacked information from difference images. Here we form **one predictive distribution per existing detection**, then average the evidence from predicted locations on the next night. The later image cannot add an orbit, refit a position or change any forecast weight.

Three methods use the same initial nomination.

1. **Grid.** Extrapolate the single winning orbit and inspect one predicted pixel per exposure.
2. **Mean.** Refit astrometry, retain a weighted distribution of orbits, and inspect one pixel per exposure at the predicted mean. This isolates the effect of recentering.
3. **Marginal.** Keep that mean as the submitted position, but integrate the third-night flux evidence over the entire weighted distribution. Accepting a sky location inconsistent with the injected track still counts as an error.

[Measurement code](study.py) · [Orbit and flux calculation](posterior.py) · [Numerical checks](verify.py) · [Sample selection](acquire.py)

## Which sky did we use?

We sampled 450 proposals uniformly in right ascension and sine of declination (−26° to +7°), then applied a southern ecliptic band, historical masks and pairwise spacing. Proposed points have ecliptic latitudes between −44.5° and −15.5°. Each lies more than 0.5° from earlier stellar positions, 1.5° from historical motion pointings and 1.1° from other proposals. Exclusions include the previous motion sample, its unused proposals, current station snapshots and previously used stellar observations. These checks establish separation from the recorded histories only.

Using the [PS1 archive](https://outerspace.stsci.edu/spaces/PANSTARRS/pages/298812251/PS1%2BImage%2BCutout%2BService), we looked for disjoint dates with three suitable exposures per night. We ranked short arcs with extra exposures first. The original five selected fields allow gaps up to nine and fourteen days, with total span at most sixteen days. On seeing the small number of qualifying fields, we added one supplementary field before scoring any injections. We extended the limits to twelve, twenty-one and twenty-eight days, while excluding the first sample's locations and dates. This was an adaptive development study.

Each 896 × 896 cutout follows a fiducial orbit. An independent Astropy check of the actual anchors and pointings found 18 distinct planned dates absent from the historical mask, at least 0.51° from 119,872 recorded stellar positions and 1.44° from 3,295 earlier motion positions. Ecliptic latitudes ranged from −41.72° to −16.75°. An unusable triplet stops later requests for that field. A listing can lead to a mostly blank cutout. Retain images with at least 40% finite pixels and an admissible three-exposure span of at least 30 minutes. We reused the [three-mask coverage planner](../../round-nine/motion/README.md) to freeze one 4″ × 4″ cell per usable field before the flux search. The masks convey geometry, including which pixels on night three are finite.

## Conditional distribution of short arcs

Run the [original two-night grid](../../round-eight/motion/README.md) and keep the winner only if its weaker night scores at least six. Distribute simulated trajectories independently of the search grid, with eight draws per field. Recoveries require valid injected coverage, flux acceptance and predicted error at most one arcsecond at each of nine exposures. Each method uses its own footprint. A missed alert, missing coverage or unresolved forecast contributes zero recoveries. The denominator includes all draws in the scheduled fields. Fields without suitable visits are documented separately.

For the two new methods, refine each training position in a 5 × 5 stamp around the winning pixel. Use a local maximum and a one-dimensional quadratic interpolation along each pixel axis for internal maxima. Invert the local astrometric Jacobian. Approximate isotropic position uncertainty by the filtered image width divided by peak strength, bounded between 0.10″ and 0.45″. This is a working measurement model conditional on one selected branch. Selection of peaks, correlations and errors in the assumed profiles can invalidate its nominal uncertainty.

Use independent uniform priors for speed in units of circular speed (0.95 to 1.05) and radial velocity in the same units (−0.08 to +0.08). At fixed velocities let $q$ contain four independent standard normal coordinates truncated to $[-2,2]$ before observation. Inverse distance in inverse AU is $1/40+0.003q_1$. Velocity tilt is $0.3q_2$ radians. The two offsets about the cell are $2(q_3,q_4)$ arcseconds. For predicted training astrometry $g_i$ and measured centers $y_i$, stack residuals $r_i=(g_i-y_i)/\sigma_i$. The weight density is proportional to

$$
\exp[-(\|q\|^2+\|r(q)\|^2)/2].
$$

Use five Gauss–Legendre nodes per velocity dimension. At each of their 25 combinations take four regularized Gauss–Newton steps from the selected branch. Let $\mu$ be the resulting center and $J$ the residual Jacobian there. Factor $H=I+J^\top J=LL^\top$. Draw 64 scrambled Sobol points converted to standard normals $z$ and map them to $q=\mu+L^{-\top}z$. Reject out-of-prior draws. At a velocity node of weight $w$, the unnormalized log importance weight is

$$
\log w-\sum_j\log L_{jj}+
\tfrac12(\|z\|^2-\|q\|^2-\|r(q)\|^2).
$$

The Cholesky term corrects for the proposal volume. Normalize across **all** nodes. Normalizing within each velocity would discard information about which velocities fit. Propagate the weighted states with the [earlier short-arc model](../../round-seven/motion/orbits.py), accounting for observer motion and differential light travel time. The planted paths use velocity Verlet integration. With fewer than 16 effective weights $1/\sum_i p_i^2$, both new methods abstain. This is a weight concentration diagnostic, with no independence interpretation.

## Missing pixels and flux integration

For each forecast path use the nearest pixel in each of three standardized, sky-subtracted, filtered images. Sum these signed responses clipped to ±6 to obtain $S$. Approximate them as unit-variance Gaussian observations with common nonnegative mean $a$ and give $a$ a half-normal prior of scale $\tau=4$. The likelihood ratio at fixed amplitude is $\exp(aS-3a^2/2)$. Integration gives

$$
B(S)=\frac{2\Phi(z)}{\sqrt{1+3\tau^2}}\exp(z^2/2),
\qquad z=S/\sqrt{3+\tau^{-2}}.
$$

The score of a mixture is $\sum_i p_i B(S_i)$. A path lacking any required pixel contributes a neutral factor of one. If less than half the probability has three valid pixels the marginal method abstains. Compare the mixture to $B(6\sqrt{3})$, matching the original single-path decision at a point mass. This does not take the highest flux among many locations. Duplicating a path and splitting its weight leaves the score unchanged. It costs more than scoring a point forecast, with at most 1,600 weighted paths after the common nomination.

In real difference images clipping, correlations, reference subtraction and residual artifacts violate this simple noise and flux model. The score is a working statistic. It cannot certify a false-alarm probability or a calibrated magnitude. The nominal 90% radius is the weighted 90th percentile of the maximum displacement from the mean across the three forecast exposures. We check it against planted tracks with physical coverage and a testable marginal forecast, regardless of flux acceptance.

## Reproduction

From this directory, with the [scientific Python environment](../../round-four/README.md), run

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
python -BI verify.py
```

Direct integration of the positive amplitude likelihood across 49 synthetic sums agreed within $2\times10^{-14}$ log units locally. Replacing 1,600 proposal points with 61,952 in three synthetic geometries shifted the predicted means by at most 0.0074″. These are numerical checks on illustrative inputs. Real masked pixels can produce more sensitivity.

To replay the same field decisions from the custodian's private archive, run

```sh
python -BI study.py "$ROOT" | cmp - summary.json
python -BI sensitivity.py "$ROOT" | cmp - sensitivity.json
```

For a separate development sample, prepare an empty private motion directory outside Git as `ROOT`, with new [motion history](../../round-five/motion/history.py) in `$ROOT/recent.json` and [stellar history](../../round-five/exposure.py) in `$ROOT/../history.json`. Include all newer study fields and observing dates in the exclusions before comparing any new methodology.

```sh
python -BI acquire.py "$ROOT" --freeze "$NINE" --fetch
python -BI acquire.py "$ROOT" --wide --fetch
python -BI study.py "$ROOT" --freeze
python -BI study.py "$ROOT"
```

The private seed, target coordinates, product names, observing dates and original cutouts remain outside the repository. Public aggregate counts cannot reproduce pixel measurements without those inputs.
