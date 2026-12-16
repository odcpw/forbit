# When a star's own rotation has a different period

[Model](rotation10.py) · [Independent numerical check](verify_rotation.py) · [Primary test](Protocol.md)

The [frozen activity test](../../round-nine/rotation/README.md) asks whether either *proposed transit period* could be due to a rotating star. Here we give the stellar signal an independent rate. The same nuisance process competes under the no-transit, single A, single B and two-transit hypotheses. This new method is an exploratory comparator. Its rotation grid cannot move either proposed transit or create a new one.

Recent work by [Birky, Agol & Barnes](https://arxiv.org/abs/2612.08333) derives a physical starspot kernel with latitude-dependent rotation. [Nicholson & Aigrain](https://arxiv.org/abs/2207.12164) examine the connection between physical spot properties and quasi-periodic covariance parameters. Our calculation is a deliberately small approximation motivated by that distinction. We cannot infer the latitude, inclination or actual rotation period of a particular star from this vote.

## From a rotating patch to a covariance

Assume a star seen equator-on. At latitude $\lambda$ and longitude $\phi$ from the central meridian the projected area of a small patch scales with $\mu=\max(0,\cos\lambda\cos\phi)$. Linear limb darkening with coefficient 0.6 gives the patch a weight $g(\phi)=0.4\mu+0.6\mu^2$. Hide the patch behind the star for $|\phi|>\pi/2$ on the principal cycle.

To keep smooth rotational structure, retain only harmonics $j=1,2$. Up to a common constant, integrate $g(\phi)\cos(j\phi)$ on the visible hemisphere. For $k=\cos\lambda$, the coefficients are

$$
b_{\lambda,1}=0.4k\frac{\pi}{2}+0.6k^2\frac43,\qquad
b_{\lambda,2}=0.4k\frac23+0.6k^2\frac{\pi}{4}.
$$

Use latitude bands at $0^\circ$ and $45^\circ$, with $f_\lambda=f(1-0.12\sin^2\lambda)$. A single equatorial frequency $f$ therefore predicts two rates $f$ and $0.94f$. A rotating pattern can drift in phase relative to the transit clock even if each band remains perfectly coherent. The two rates differ by one cycle after $1/(0.06f)$ days. At $f=0.2$ cycles per day this is about 83 days, longer than a typical training span. A flexible amplitude envelope can absorb the same drift. Identifying differential rotation itself would require more information.

Let $D=1560/86400$ days and $a_{\lambda j}=b_{\lambda j}\operatorname{sinc}(j f_\lambda D)/\|b\|_2$ with $\operatorname{sinc}(x)=\sin(\pi x)/(\pi x)$. These factors integrate each sinusoid over a finite exposure. Give each sine and cosine an independent standard Gaussian coefficient. Equivalently, this covariance follows from averaging a wave over uniform phase and normalizing its variance. Before whitening, the coherent kernel is

$$
K_f(t,t')=\sum_{\lambda,j} a_{\lambda j}^2\cos(2\pi j f_\lambda(t-t')).
$$

There is no independent fit of the rate for each band or harmonic. Tying the rates reduces the number of ways for the nuisance model to absorb a dip.

## Evolving amplitudes and a small solve

For an alternative to coherence, draw each harmonic coefficient at five equally spaced times $u_r$ across the two visits with covariance

$$
C_{rs}=\exp\left[-\frac12\left((u_r-u_s)f/2\right)^2\right].
$$

Interpolate linearly with matrix $B$. Write $LL^\top=C$ and normalize each row of $BL$ to length one to obtain $E$. This preserves marginal variance across interpolated positions. The covariance of changing amplitudes is $K_f(t_i,t_k)(EE^\top)_{ik}$. Let $S$ be the eight weighted trigonometric columns. Each row of the new feature matrix is $S_i\otimes E_i$. Its pairwise inner products give exactly the product kernel, proving positive semidefiniteness and a rank bound of 40. Coherence alone costs eight columns.

Apply the same exponential-noise whitening and block drift projection to every column, the two dip templates and the response. For the resulting response and template matrix $U$ and the transformed activity features $F$, the relevant Gram matrix is

$$
U^\top U - (aF^\top U)^\top(I+a^2F^\top F)^{-1}(aF^\top U).
$$

Integrate the stellar coefficients including their log determinant, then the signed depths and common residual scale using the [original derivation](../../round-nine/rotation/README.md). The covariance determinant is essential when marginalizing over rates and amplitudes. Removing it would reward unnecessarily flexible explanations.

## A fixed finite prior

The 96 frequencies are $f_i=0.05+(i+1/2)/96$ cycles per day for $i=0,\ldots,95$. Give half the prior probability to no additional rotation and divide the other half equally among 96 rates, two envelope choices and three relative scales $a=0.5,2,8$. For each of the four explanations $J$, average likelihoods over all 577 settings before taking logs,

$$
L_J=\log\left[\tfrac12\exp(\ell_{J,0})+
 \frac{1}{1152}\sum_{m=1}^{576}\exp(\ell_{J,m})\right].
$$

Retain only pairs with positive posterior mean depths and $L_{AB}-\max(L_\emptyset,L_A,L_B)\ge\log 20$. Selection uses the same two sectors, so these scores are conditional diagnostics. They do not certify discovery odds.

This is an exact finite mixture for a simplified star. The grid can miss a continuous rotation rate, particularly for coherent high harmonics. Five amplitude knots cannot track arbitrarily rapid spot evolution. Both bands share an equator-on geometry, a prescribed shear and a prescribed limb law. The exposure calculation treats each local envelope as constant through an exposure. The experiments cannot separate these approximations from errors in the original clock search.

## Verification

Use `python -BI research/round-ten/trial/verify_rotation.py` from the repository root. The independent calculation integrates longitude and exposure numerically, forms dense covariance matrices in the original coordinates, removes drift with a null-space basis and evaluates a Student density plus conditional mean depths. It checks three synthetic examples, including coincident and 2:1 clocks, on a four-frequency subset. Maximum absolute errors were $4.16\times10^{-11}$ over 12 log scores and $1.75\times10^{-15}$ over six depths. This checks the algebra on those examples. It supplies no empirical guarantee about real stars.
