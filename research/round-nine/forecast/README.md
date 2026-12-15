# Will each proposed clock predict the next observations?

[Forward test](predict.py) · [Numerical verification](verify.py) · [Earlier joint derivation](../../round-eight/joint/Math.md)

Two fitted periods can describe the first observations and still fail on a later sector. This test asks which explanation predicted the later **flux**, including times when an alias predicted an extra eclipse. Earlier observations set the clocks, the candidate secondary eclipses and their timing ranges. The later sector cannot move the centers of those ranges, nominate a new clock or change the reported pair.

Call `predict(train_t, train_y, test_t, test_y, clocks)` with increasing times on one relative day axis, per-sector median-normalized fractional flux deviations around zero and two rows of period, epoch and total duration in days. Every training time must precede every test time. The exposure is 1,560 seconds, corresponding to thirteen consecutive two-minute TESS samples. A false result includes inadequate coverage and ambiguous cases.

## What can change between seasons?

The same two clocks can imply different predicted depths, signs or even the disappearance of a signal. Let $T$ denote the training observations and $F$ the later ones. Compare the following families, giving both components a turn as the possible impostor.

| Family | Training and forecast |
|---|---|
| Background | Blockwise linear drift and correlated noise |
| Repeating pair | Two independent trains with depths shared across both intervals |
| Single | One of the trains alone |
| Binary | One train and a secondary at a different phase of its period, with independent depths |
| Half period | Extra events halfway between the proposed events at the same depth |
| Alternating | Separate depths for even and odd events of the clock, giving a period twice as long |
| Smooth variation | Replace one train by sine and cosine at its frequency and twice its frequency, retaining the other train |
| Disappearance | Fit both trains early but switch one off in the forecast |
| Isolated coincidence | Fit both trains early but include only one observable event of one train later, averaging over the possible event index |

The last two rivals control a subtle error. A single-clock fit to the early data can absorb the omitted dips into its noise estimate and produce very broad predictions. Under disappearance, the training residuals, fitted depths and uncertainty are identical to the repeating pair. The contest then concerns what happened later. The isolated rival gives a chance alignment one opportunity to look convincing.

## Propagating timing uncertainty

The working ephemeris has epoch $h$ near the training midpoint, period $P$, full width $w$ and exposure duration $D$. Index the training span by $L$. Use all combinations

$$
P'=P(1+uD/L),\qquad h'=h+vD,
$$

with $u$ in $\{-1.5,-0.75,0,0.75,1.5\}$ and $v$ in $\{-0.5,0,0.5\}$. This yields 225 possible pairs. A timing displacement $vD+jPuD/L$ at cycle $j$ propagates coherently to all events associated with that clock. Moving each later transit independently would let the test follow noise. Keep the training duration fixed and integrate a trapezoid with 18% ingress and egress over the exposure.

For a binary proposal, remove samples near the proposed primary and use Astropy box least squares at the primary period on the remaining training samples. A 101-point running median is used only to propose that secondary. Search widths of 2, 4, 6, 9 and 14 exposures below half a period. With fewer than 20 remaining samples or no eligible width, use the opposite phase and primary width. Perturb both eclipse epochs independently and tie their period perturbations. Each binary family thus has 45 timing alternatives. The smooth-wave basis needs only five frequencies because sine and cosine span all phases.

## Conditional evidence

Within each interval remove independent linear drifts after whitening an exponential covariance $C_{ij}=\exp(-|t_i-t_j|/0.03)$. Reset the covariance and drift at 1.5-day block boundaries, gaps above 0.15 days and the train/test split. Apply the same linear operation to the templates and to the negative flux deviations. The resulting contrasts are a lower-dimensional observation. Comparing families on the same contrasts removes the common coordinate Jacobian.

For one timing choice $j$ and family $M$, use $y=X\beta+\epsilon$ in these coordinates with $\epsilon\sim N(0,s^2 I)$, $\beta\mid s^2\sim N(0,s^2 I/\lambda)$, $\lambda=1/32^2$ and $s^2\sim\operatorname{InvGamma}(2,10^{-6})$. These are signed amplitude priors. The inverse-gamma density has an exponential term $\exp(-10^{-6}/s^2)$. The working residual scale is shared by the early and later intervals. For $n$ contrasts define

$$
A=X^\top X+\lambda I,\quad c=X^\top y,\quad Q=2\cdot 10^{-6}+y^\top y.
$$

After integrating amplitudes and scale, the log likelihood ratio against background is

$$
\ell_M(j)=-(2+n/2)\log\left(1-\frac{c^\top A^{-1}c}{Q}\right)
           -\tfrac12\log\det(A/\lambda).
$$

The forecasts use one common timing choice and the same coefficients across intervals. For each family, with fixed masses $w_j$ summing to one, compute

$$
S_M=\log\sum_j w_j\exp\ell_M^{T,F}(j)
       -\log\sum_j w_j\exp\ell_M^{T}(j)
   =\log\frac{q_M(F\mid T)}{q_0(F\mid T)}.
$$

The joint term uses the **sum of the two Gram matrices**. Subtract the early log evidence *after* each mixture is formed. Equivalently, the late density is averaged with the posterior timing weights learned from the early data. Choosing the most favorable timing after seeing the later observations would give a different statistic. The gain over rival $R$ is $S_{\rm pair}-S_R$.

For disappearance the appropriate future column is zero. For a one-event coincidence, split the forecast template into the $m_j$ separate cycles that intersect a real exposure at timing choice $j$. Average their likelihoods with conditional mass $1/m_j$ before mixing timing choices. If every such event falls in a gap, use one zero column. The early likelihood is identical for all those event indices. Their number therefore cannot increase the prior mass of a timing choice. Covered quiet flux can count against a predicted event. Missing samples contribute no such measurement.

## Decision and interpretation

The full pair must beat every rival, including background, by at least $\log 20$ in the later observations. Require positive fitted depths at the most supported **training** timing choice. For each train, require at least two later cycles with a lower mean central flux than the average of the two surrounding means. A cycle must have a sample within $0.4w$ and at least two on each side between $w/2+D$ and $1.5w+2D$ from center. Exclude samples within half a duration plus one cadence of the other train. This extra consistency check reuses the same later observations.

There is a useful model-conditional bound. Fix the training data and observing schedule. If any rival $R$ gives the actual normalized future density, the likelihood ratio $q_{\rm pair}/q_R$ has conditional mean one. The minimum over rivals is no larger than that ratio. Markov's inequality then bounds the probability of passing by $1/20$ under that rival. The same bound holds for any mixture of the specified rivals with weights fixed before looking at future flux. The consistency rule can only reduce acceptance.

**This bound is conditional on a correctly specified future density.** The actual stars need not obey any of these models. The threshold gives neither a calibrated astronomical false-alarm rate nor a posterior probability. Upstream selection must use early data alone. Timing support is local, the waveform is approximate, and noise may change across sectors. Missing data can depend on the source. Sector normalization and real calibration systematics may leave temporal dependence. The empirical blind test, with one unit per star and explicit controls, governs the decision.

The conditioning includes enrollment and the realized observation times. The distribution in this argument is the distribution of projected contrasts, with amplitudes and scale integrated under their priors. It need not hold at every fixed value of those parameters. It gives no 5% guarantee for the union of three controls, a catalogue of selected candidates or a real survey. This is one chronological split on archival data with adequate later coverage. For broader context see [Bürkner, Gabry & Vehtari on leave-future-out validation](https://arxiv.org/abs/1902.06281).

## Numerical check

Run from this directory with the [scientific Python environment](../../round-four/README.md).

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
python -BI verify.py
```

The independent calculation removes the drift in original coordinates, forms dense covariances and computes a conditional Student distribution by a Schur complement. It uses the same local profiles. Write $V_T=C_T+32^2 X_TX_T^\top$ in drift-free coordinates, define $V_F$ similarly, and put $K=32^2 X_F X_T^\top$. For $n_T$ training contrasts the conditional mean is $KV_T^{-1}y_T$, the degrees of freedom are $4+n_T$ and the scale matrix is

$$
\frac{2\cdot 10^{-6}+y_T^\top V_T^{-1}y_T}{4+n_T}
\left(V_F-KV_T^{-1}K^\top\right).
$$

This computes the future density directly. Across the pair, disappearance and isolated coincidence the largest difference from the log evidence calculation was below $10^{-10}$ locally. A separate deterministic demonstration used exposure quadrature with a different ingress fraction. It accepted a repeating synthetic pair and withheld judgment when the second train disappeared, appeared only once or had its later dips removed by gaps. The modal training timing choice was unchanged across those tests. These checks establish numerical agreement and behavior on illustrative cases only.
