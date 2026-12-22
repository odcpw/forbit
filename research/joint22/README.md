# Give the interfering signal a location

The [earlier experiment](../separation/) filtered an interfering clock
everywhere and removed the neighbouring image at every instant. Both
steps can throw away real transit light. This experiment asks whether
it helps to remove only a variation at **that location and that clock**.
The period and duration of the proposed transit are supplied to every
method, including on controls. The phase and source are hidden.

## Decision on 22 December 2026

**Keep the joint model experimental.** The [protocol](https://github.com/odcpw/forbit/commit/514236a)
and [anonymous prediction digest](https://github.com/odcpw/forbit/commit/087fe09)
precede scoring. Each comparison below uses the same fields, with 160
target dips, 80 neighbour dips and 80 empty controls per version.
The matched serial method isolates the effect of fitting time and
position together. [Full results](result.json) include both older controls.

| Scene and method | Correct phases | Shallow subset | Wrong phases | Neighbour alerts | Empty alerts |
| --- | ---: | ---: | ---: | ---: | ---: |
| Resolved, serial | 76 | 20 | 3 | 5 | 5 |
| Resolved, joint | 79 | 20 | 6 | 6 | 10 |
| Artificial close pair, serial | 32 | 1 | 4 | 4 | 5 |
| Artificial close pair, joint | 43 | 3 | 10 | 6 | 6 |

For resolved sources the joint fit gained five phases and lost two
(one-sided paired p = 0.227). For artificial pairs it gained fourteen
and lost three (p = 0.00636). In both versions it raised every error
count. The crowded case warrants studying whether the method can
recognize an ambiguous source and abstain. These fields and labels
are now development data. Any new rule needs fresh blind fields.

## Freeze the fields before creating a seed

Use real 9 × 9 TESSCut images already held by the station. The
[selection](fields.py) reads original digests in ascending order.
Exclude centres within five arcminutes of any field in the prior
576-stamp sector 14 test and of earlier accepted fields. The prior
private roster must match its published commitment. Use sectors 15
and 26, one FITS file per stamp, native half-hour time bins and at
least 850 clean frames. Require quality zero, finite time and pixels,
positive finite uncertainties and increasing retained times. Preserve
all remaining observing gaps.

A static median image defines the scenes before any injection.
Use its twentieth percentile as a background floor. Take local
3 × 3 maxima exceeding the floor by eight median pixel errors. Use
the maximum nearest the centre within 2.9 pixels, and its nearest
neighbour within 4.01 pixels. Require the two estimated centroids to
be at least 0.5 pixel apart. At each pixel divide the positive excess
above the floor between **all** peaks with weights equal to their
excess heights times a Gaussian of width 0.8 pixel. Include a diffuse
remainder of weight three times the median error. A source's assigned
image gives both its measured light and its flux-weighted centre.

This enrolled the first 320 qualifying fields, 210 from sector 15
and 110 from sector 26. The archive and the static images were
available for development. These are new injections on disjoint test
fields relative to the earlier sector 14 trial. Neither a peak nor a
partition of its light establishes the identity of a star.

## How much light disappears?

[Inject](trial.py) a fractional loss in the measured electrons per
second from each affected source. For pixel j and time t,

    Y′(t,j) = Y(t,j) − L₁(t) F₁(j) − L₂(t) F₂(j).

Keep the recorded fluctuations and uncertainties. Adding another
independent simulated sky would count noise twice. Fixed noise also
means that we do not reduce the shot variance during the injected
dips. The profiles ignore pointing changes, use approximate background
subtraction and may include blends. This is a conditional test of
phase recovery in measured noise, with no survey completeness claim.

Make two versions of every field with identical clocks, gaps and noise.

* **Resolved.** Use the two estimated images and their centroids.
* **Split.** Divide the first image into a virtual close pair while
  preserving every pixel's total light. Split each pixel in proportion
  to two pixel-integrated Gaussian responses of equal nominal strength
  and common width uniform from 0.64 to 0.84 pixel. Their nominal
  locations lie symmetrically about the measured centre, separated
  by 0.5–1.2 pixels at a random angle. Give the detector the nominal
  positions. The resulting profiles need not have those exact centroids.
  This is an artificial crowding test.

Assign fields by a fresh random permutation of balanced cells. In each
version 160 fields receive a target dip, 80 a neighbour dip and 80 no
proposed dip. Half in each cell use shallow depth 500–3,000 ppm and
half 3,000–20,000 ppm, log-uniform relative to that source. Periods
are log-uniform over 1.4–6 days, full duration uniform over
0.073–0.13 times the cube root of the period in days, and ingress
fraction uniform over 0.09–0.4. Use uniform random phase and the
[three-point exposure average](../joint/challenge.py).

In equal numbers independently of class and depth, add no further
signal, smooth dimming, a binary eclipse train or a binary close
to a period alias on the neighbour. Amplitudes span 1.5–12%
log-uniformly. The binary has a 55% secondary at phase 0.48.
Non-alias periods span 0.4–4 days log-uniformly. The alias case is
within 1% of the proposed period divided by an integer from 1 to 4.
This additive stress model can put two signals at one location.
Existing variable stars remain in every version.

## The joint model

Compare the [original time-filtered and separated arms](../separation/detector.py)
unchanged, using zero attitude offsets. Also compare a matched serial
control and the [joint estimator](joint.py). Both new arms fit a
linear spline with daily knots independently in every pixel. This
four-way design separates the effect of fitting a clock at a location
from improvement due to the common slow trend.

Whiten each pixel by its median uncertainty and project out a uniform
sky. Let u and v be the resulting unit response vectors at target and
neighbour, using the old detector's fixed 0.74 pixel width, and set
ρ = uᵀv. Let M remove the spline in time. For whitened pixel series Y
write U = MYu, V = MYv. Estimate the nuisance frequency from V − ρU
with the old peak finder. H contains an orthonormal basis for the
first six harmonic sine and cosine pairs after applying M, or no
columns if the peak is too weak.

For a transit indicator b set I = bᵀMb and L = ‖Hᵀb‖². The nuisance
images h ⊗ v for columns h of H are orthonormal. Each overlap with
the candidate image Mb ⊗ u is ρ hᵀb. Projecting out only those images
gives a signed target score and the corresponding rival score

    Z₁ = −bᵀ(U − ρHHᵀV) / √(I − ρ²L)
    Z₂ = −bᵀ(V − HHᵀV) / √(I − L).

The matched serial control instead scores

    −bᵀ(1 − HHᵀ)(U − ρV) / √((1 − ρ²)(I − L)),

where 1 denotes the identity. It compares locations using the two
individual traces filtered by 1 − HHᵀ. The joint approach retains
more nominal information but can leave unmodelled binary structure.
The gain assumes correct footprints, a fixed nuisance clock and white
residuals. The observed data can violate all three assumptions.

Use the previous circular box grid, at least six in-box samples and
I − L above 40% of the box count even for the joint fit, to keep the
rival measurable. Require a peak of at least 5.5 times the larger of
one and the robust per-frame scale (1.4826 times the median absolute
deviation of the corresponding normalized series). Require three
positive cycles and no cycle supplying over 65% of the deficit. At the
selected phase require a positive target contrast and a squared positive
contrast advantage of at least nine over the rival. Every failure means
abstention. These scores serve for ranking and source comparison only.

## Frozen decisions

Use one field per paired decision. Success requires a target injection
and circular error no larger than one quarter of the full duration.
Against **each** of the three comparators in **both** versions require

* at least eight additional correct phases out of 160 targets,
* one-sided paired sign probability at most 0.01,
* no loss among the 80 shallow targets,
* no increase separately in wrong phases, neighbour alerts and null alerts.

The sign calculation is Pr[Binomial(wins + losses, 1/2) ≥ wins]
under independent fair discordant signs. Shared sector effects,
heterogeneous fields and fixed allocation limit the generalization of
that assumption. The count safeguards check the observed draw. Never
pool the two versions of the same fields as independent replicates.
No automatic promotion or outreach follows a pass.

## Custody and reproduction

From the repository root use one BLAS thread per worker. The small
check compares the factored calculation with a dense projection and
tests one synthetic target and two controls. The public score command
regenerates labels and verifies the anonymous predictions after release.

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
q=research/joint22
python -BI "$q/trial.py" check
python -BI "$q/trial.py" score
```

Reconstructing pixels requires the original station archive and watch
manifests. Use `python -BI "$q/fields.py" "$ROOT"` on the station. It
rebuilds the previous sector 14 roster from manifests created before
18:37 UTC on 19 December 2026 and verifies its earlier public hash.
It then selects the new fields from manifests created before 15:30 UTC
on 22 December 2026 and prints the new roster digest only. Rebuilding
can fail if old images have been retired.

For this run the operator can seal the matching preflight roster and
fresh random seed with `python -BI "$q/trial.py" prepare "$private"`,
where `$private/roster.json` contains the ordered JSON array of digests
with a trailing newline. Commit both tags in `seals.sha256` together
with the methods before drawing. On the station, pipe only the fresh
32-byte experiment seed into `python -BI "$q/trial.py" predict "$ROOT"`.
The worker derives its own roster and checks the commitment locally.
Commit the output digest tagged `predictions` before scoring. Publish
those exact anonymous bytes as `predictions.json`, the retired seed as
`retired.hex` and the score as `result.json`. A single operator controls
these stages. The forecasts are bound before labels are joined, without
independent custody.
