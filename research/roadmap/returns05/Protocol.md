# 05 · Does a later observation actually distinguish the proposed orbits?

**Prospective visit test on previously studied systems.** Reuse the
original [TESS and Gaia study](../blind/) and its complete early choices.
The early measurements and reference periods have already been analyzed.
The new observations are later TESS sectors. Freeze the code, selection,
forecast parameters and rules before retrieving those products.

Compare two procedures that can each evaluate **one** later visit per
case. Each can support the original winner or abstain. They cannot
propose a different period. The practical question is whether information
about sampling and clock errors helps decide when to check for a repeat.

## Enrollment and predictions

Recheck the 96 original two-minute target lists and SPOC product
manifests. Take the first and last qualifying sector strictly after the
original one, using a single visit if those coincide. Require the same
TIC and product, over 90 arcseconds from another two-minute target and
the [previous position and history rules](../blind/enroll.py), including
the current station history snapshot. Use 360 arcseconds from the
recorded external stellar positions and 1,440 from the old field centers.
Check the spectroscopic match again. Keep a comparison star more than
360 arcseconds from the spectra. No substitutions.

* Of 260 Gaia systems, 117 have a later sector. Of these, 62 have a
  second option. Retain the previous main, short-period and Gaia
  photometric groups separately as well as the total.
* Of 192 comparison stars, 110 have a later sector, 83 with two options.
  Continue the original synthetic eclipses at the original absolute times,
  using the original seed and two-minute integration. Each background
  has three versions, unchanged, primary alone and both eclipses.
  A signal on an unchanged star could be real.
* The 372 products give 447 forecast cases across 227 previously studied
  stars. No combination of these cases creates a new stellar sample.

Use the original winner and the distinct rival with the best held-day
predictive improvement in the early sector. Require at least 1% period
separation. The earlier search also considered a flat light curve.
Reconstruct and verify all fitted periods, the winning period, held
improvement and margin against the sealed predictions before proceeding.
Preserve both offsets in the original time coordinate. The synthetic
period starts at the first good native sample, and eclipse fits use
the first retained bin as their time origin. Keep the original time
of that native sample in BJD minus 2,457,000 on the TDB scale.

## What may enter the visit choice?

Check identity, FITS checksums and time base. Keep quality-zero samples
with finite times and positive finite PDCSAP flux. Give the planner
only the times of available cadences and the frozen forecast for this
case. Require at least 7,200 good cadences and 1,440 ten-minute bins
containing at least four cadences, spanning at least 18 days. Missing
measurements cannot earn credit. This tests a choice **given the
availability mask**. It does not forecast gaps or price the cost of
acquiring both archive products.

As in the earlier fit, project out a constant and a slope within
each day and divide by the earlier noise scale. Use a fixed integrated
ten-minute box per bin. Write the resulting projected vectors as $x_i$
for plausible versions of the winner, and $y_j$ for versions of the
rival plus a flat prediction. Keep eclipse depth, width and secondary
phase fixed. Hold the phase at the middle of the early training span
fixed and scale the period by $1+e$.

* Nominal uses $e=0$ in the first visit.
* Robust uses $e$ in −250, −125, 0, 125 and 250 parts per million
  in the first visit. This spans one step of the original local period
  grid on either side. The grid is a stress assumption, not an
  uncertainty interval.
* Selected uses the same robust rule. It changes to the last visit
  only if both visits have data and the lower separation there exceeds
  the upper separation of the first by more than $10^{-8}$. It never
  replaces an unavailable first visit. No late flux comparison determines
  the choice.

## A lower and an upper bound for each visit

Let $X,Y$ be the two convex hulls. Their distance is
$D=\min_{z\in X-Y}\|z\|$. The difference set is the convex hull of
all vectors $x_i-y_j$, since any pair of convex combinations gives
product weights and conversely the marginals give one point in each
hull. For every feasible difference $z$ with unit direction $u$,

$$
\max(0,\min_i u^\top x_i-\max_j u^\top y_j)
\ \le D\le\ \|z\|.
$$

The left side follows by projecting every pair along $u$. At the
closest nonzero difference the projection is exact by the first-order
optimality condition. Start at the shortest vertex, choose the vertex
with smallest scalar product with the current difference and minimize
squared distance on that segment. Stop after 256 iterations or the
[specified tolerance](contrast.py). Use the feasible upper bound and
the measured directional lower bound in sample space. At a numerically
zero difference return zero separation. An incomplete optimization
can cost an opportunity. It need not make a confident choice.
The bounds concern only the finite grid and are subject to rounding.

Before unmasking later flux, seal each direction's lower and upper
bounds and the midpoint between the two support planes. Recompute
and verify these during scoring. If the lower separation is below
3.29, abstain. Otherwise, a later light curve supports the original
winner when its projected deficit along the same direction strictly
exceeds that midpoint. Normalize by the later visit's median, then
apply the same projection and earlier noise scale. No period, depth,
epoch or score threshold is refitted on this visit.

For independent Gaussian noise of unit variance in the projected
space and means in the two hulls, midpoint error on either side is at
most $\Phi(-3.29/2)$, about 5%. Correlated flux, evolving binary
shapes, a poor ephemeris or an omitted rival can invalidate that
calculation. Do not use it as the observed error rate.

## Locked interpretation

Count support on a correct reference period (relative error at most
1%), support on a disagreement, ambiguous measurements, contrary
measurements and absent measurements separately. No half or double
period credit. The words right and wrong in the output refer to
catalogue or injection agreement only. Count paired gains and losses
on the same host. Evaluate both candidate visits for the audit, using
only the chosen one for the selected policy. Evaluate the unchanged
stars as review burden. Keep synthetic versions separate.

Use all six pilot criteria to justify **another study**.

1. At least 105 of 117 spectroscopic and 99 of 110 unchanged stars
   have a measurable first visit.
2. Selected supports at least five more correctly matched real
   periods than nominal in total.
3. It supports no more real disagreements than nominal.
4. It issues no more alerts on unchanged controls than nominal.
5. It gains at least one net correct real match without adding net
   disagreements versus robust on the first visit alone.
6. It loses no net correct support versus nominal separately on
   primary and paired injections.

This is a small diagnostic. Only 62 spectroscopic hosts permit a
different visit even before missing data, and existing correct
predictions cap possible gains. No formal population superiority,
deployment, new-source claim or specialist request follows from it.

Publish input and assignment hashes before the timing analysis, choice
hashes before sending the flux to the scorer, and score hashes before
the only label join. The operator controls both sides. The historical
roster and its reference labels were known. Raw photometry, absolute
times, forecast parameters and identifying keys stay private.
