# What escaped the Kepler vetting rules?

**A better secondary-eclipse search cannot fix most of the missed binaries in this simulation.** In 148 of 203 cleared binary injections, the orbit never puts the companion behind the stellar disk. This is a development result from previously examined controls. It changes no survey decisions.

## The spent sample

[Anonymous counts and software hashes](histogram.json) reproduce the paired audit cutoff of 15 December 2026 at 16:03:24 UTC. Inclusion requires CPU review and a recovered period within 0.02% of the injection, except for inversions. Clear means both the aperture and secondary diagnostics completed without a hold.

| Control already clear | Hosts | Additional inspection flags | Hosts in bins shared with planet injections | Flags there | Planet hosts in those bins |
|---|---:|---:|---:|---:|---:|
| Binary | 203 | 7 | 158 | 6 | 500 |
| Blend | 11 | 4 | 11 | 4 | 2,325 |
| Inverted flux | 6 | 0 | 6 | 0 | 1,172 |
| Planet | 6,862 | 0 | — | — | — |

The [summary](summary.json) counts each host once. The final three columns restrict comparisons to shared factor-of-two bins of measured period and early PSF depth, with tails grouped. Planet sets can overlap between comparisons.

## A geometric limit

| Matched binary injections | No occultation | Partial only | Full possible |
|---|---:|---:|---:|
| Clear | 148 | 35 | 20 |
| Already flagged | 0 | 426 | 1,724 |
| Incomplete | 1 | 4 | 24 |

Using the [projected orbit geometry](https://arxiv.org/abs/1001.2010), we bracketed the minimum sky separation on the entire back half of each injected orbit. With true longitude θ, inclination i, eccentricity e and argument of periastron ω, separation in stellar radii is

    z = (a/R) (1−e²) √(cos²θ + cos²i sin²θ) / (1 + e cos(θ−ω)).

[The extractor](audit.py) subdivides π ≤ θ ≤ 2π, bounds the two factors interval by interval and seeks a witness below 1+k or 1−k, where k is the companion-to-star radius ratio. Floating-point brackets use a 10⁻⁹ margin. Contacts unresolved at the subdivision limit remain open. A possible occultation still needs actual exposure coverage. Of 55 clear binary cases with a possible occultation, 38 had the nominal [BATMAN](https://lkreidberg.github.io/batman/docs/html/tutorial.html) secondary conjunction inside the selected phase window. This comparison assumes an accurate primary phase and neglects epoch drift.

**Two generated labels can produce identical flux.** [Run the example](twin.py) with the station's injection equations. Choose a four-day orbit, e = 0.5, ω = 90°, stellar mass and radius each 0.45 in solar units, dilution 0.85 and k = 0.12210267. The same k is allowed by both the six-Earth-radius planet branch and the binary branch. At primary impact b = 0.90 the entire back-half orbit satisfies z ≥ b(1+e) = 1.35 > 1+k. The planet and binary branches apply identical factors to both apertures. Their [1,028 sampled values](twin.json) agree exactly. At b = 0.20 the same calculation yields a secondary signal up to 4,435 ppm. With equal prior odds on the identical pair, any forced binary decision from these fluxes alone succeeds half the time. This is an engineered example. It gives no frequency for such pairs in nature. The injector omits other physical signatures of a luminous companion.

The station also assigns planet injections a maximum size of six Earth radii. All 89 clear binaries with non-default stellar properties exceeded that size in the simulator. The other 114 used assumed stellar properties. A classifier could exploit this design choice and discard real large planets. A useful fresh test should overlap the size and dilution distributions and include a separate observation, such as a radial velocity or a spatial constraint.

## A limited review rule

The existing signal-to-noise cutoffs for early and late measurements are 5 and 3 for excess aperture depth, 6 and 3 for a secondary dip. The experimental advisory only inspects already clear controls. It requires both windows at least 3 and a sum of at least 8 or 9 respectively. This uses the measured scores alone. It is a workload heuristic with no calibrated significance.

An exploratory weaker rule required two positive scores and the same sums. It would flag 11 binaries and 9 blends. The stronger floor in the table preserves support from each window. Both variants were examined on these data. The simulator adds three times the blend signal to the wide aperture and identical fractional planet signals to both apertures. All 11 surviving blends and none of 6,862 planet controls show positive wide-aperture excess in both windows. That striking contrast demands a new independent test with physical pixel mixtures before any use.

## Inverting a real curve

For all six clear inversions, the [replay](inverse.py) verified the original [KBONUS-BKG](https://archive.stsci.edu/hlsps/kbonus-bkg/) FITS bytes by SHA-256. It held the CPU period fixed and recovered the duration and epoch on quarters through Q11. Reversing flux reproduced both archived vetting windows exactly. On the original data all six showed **repeated brightening** at these phases in both apertures and both time windows. In each window the majority of PSF events brighten and the mean stays positive after removing the strongest event. Two periods agree within 0.2% with an original screen period or a tested harmonic. The [counts](inverse.json) establish a pattern in selected data. The transformation reverses the sign by construction. These cases cannot establish an independent brightening detection or a noise-only false-alarm rate.

## Replay

Run from this folder with Python 3.10 or later. The first command uses only the standard library. The second uses NumPy, setuptools and batman-package 2.5.3.

```sh
python -I audit.py | diff - summary.json
python -B twin.py | diff - twin.json
```

The original extraction additionally requires authorized read-only access to the historical station database and matching software manifest. From its data directory, run `python -B /path/to/audit.py --extract` to reproduce the histogram. The optional `python -B inverse.py HOST /path/to/forbit` requires that SSH host, the matching checkout, NumPy, Astropy and public MAST access. This reads six archive references in memory and downloads about 28 MB. The public materials support the aggregate calculation and synthetic example. Repeating the inversion and orbital extraction needs the original records, which remain private.
