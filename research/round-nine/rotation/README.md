# Could the second period be a changing starspot pattern?

[Activity calculation](activity.py) · [Dense reference](verify.py) · [Registered test](../trial/Protocol.md) · [Earlier joint fit](../../round-eight/joint/Math.md)

A broad rotational trough can look like a transit after filtering. Test the proposed periods again on the original sector-normalized flux. Let a smooth, evolving pattern explain variability at either proposed period **even under a single-transit explanation**. Ask how much evidence remains for two distinct trains of dips.

This is a veto on an already proposed pair. Neither the search grid nor the two reported clocks changes. It cannot recover a clock that the initial search missed. It receives the first two sectors only.

## An explicit covariance with a small factorization

For time lag $\Delta$, set $\theta=2\pi\Delta/P$. Start from the Fourier expansion

$$
\exp(\cos\theta-1)=e^{-1}\left[I_0(1)+2\sum_{j\ge1}I_j(1)\cos(j\theta)\right],
$$

where $I_j$ is a modified Bessel function. Drop the constant and retain $j=1,2,3$. Normalize $w_j=I_j(1)/\sum_{r=1}^3I_r(1)$. Limiting harmonics makes the rival smooth and restricts its ability to mimic a narrow dip with sharp ingress. This choice can also miss a sharply structured real star. Averaging a sinusoid over one exposure $D=1560/86400$ days multiplies its amplitude by $\operatorname{sinc}(jD/P)$, using $\operatorname{sinc}(x)=\sin(\pi x)/(\pi x)$.

Allow the coefficients of each sine and cosine to evolve independently. Put nine equally spaced knots $u_r$ across the training baseline. Give each coefficient a unit variance Ornstein–Uhlenbeck process on those knots, with $C_{rs}=\exp(-|u_r-u_s|/\tau)$. If $B$ linearly interpolates from the knots and $LL^\top=C$, form

$$
E=\operatorname{diag}(BCB^\top)^{-1/2}BL.
$$

Here the diagonal is used as a diagonal matrix. Normalizing each row prevents the interpolated amplitude variance from shrinking between knots. A constant envelope $E_i=1$ gives the coherent alternative. The final activity covariance at observation times $t_i,t_k$ is

$$
K_{ik}=(E_i E_k^\top)\sum_{j=1}^3w_j\operatorname{sinc}^2(jD/P)
             \cos\left(2\pi j(t_i-t_k)/P\right).
$$

Take the row-wise tensor product of $E$ with the six weighted sine and cosine columns to obtain $F$. Then $K=FF^\top$ is positive semidefinite with rank at most 54, or six for a coherent wave. The factorization is exact for the interpolated model. A continuous process between knots and changes within an exposure are approximated. Fast evolution on timescales shorter than the knot spacing is poorly resolved.

For context, see [Angus et al. on rotation and evolving spots](https://arxiv.org/abs/1706.05459), [Nicholson & Aigrain on interpreting quasi-periodic kernels](https://arxiv.org/abs/2207.12164) and [Foreman-Mackey et al. on efficient astronomical Gaussian processes](https://arxiv.org/abs/1703.09710). The small finite basis here is a separate modeling choice. Its lifetimes are nuisance settings, with no estimate of a physical spot lifetime.

## Integrating the stellar pattern, dip depths and noise

Use the [same linear contrasts](../../round-eight/joint/model.py) on flux, transit templates and activity columns. Whiten the exponential noise with a 0.03-day time scale, reset in each 1.5-day block, then project out the whitened constant and slope of each block. Use the actual residual dimension $n$. All hypotheses share the projected coordinates. Let $y$ be the resulting **negative** fractional flux deviation, $x_A,x_B$ the two exposure-integrated dip templates and $F$ the transformed activity basis. For each subset $J$ of the two clocks, write

$$
y=X_J\beta + aFz+\epsilon,\quad
z\sim N(0,s^2 I),\quad \epsilon\sim N(0,s^2 I),\quad
\beta\sim N(0,s^2 I/\lambda).
$$

The terms are conditionally independent given $s^2$. Use $\lambda=1/32^2$ and $s^2\sim\mathrm{InvGamma}(\alpha=2,b=10^{-6})$ with exponential term $\exp(-b/s^2)$. The depth priors are signed. A positivity check follows integration.

After integrating $z$, the noise covariance in units of $s^2$ is $V=I+a^2FF^\top$. Set $U=[y,x_A,x_B]$. A Cholesky solve and the matrix determinant lemma give

$$
RR^\top=I+a^2F^\top F,\qquad W=R^{-1}aF^\top U,
$$

$$
H=U^\top V^{-1}U=U^\top U-W^\top W,\qquad
\tfrac12\log|V|=\sum_i\log R_{ii}.
$$

Only small matrices are factored. With $A=H_{JJ}+\lambda I$, $c=H_{J0}$ and $Q=y^\top y+2b$, the log evidence relative to the **same** drift-plus-noise reference for all settings is

$$
\ell_{J,m}=(\alpha+n/2)\log\frac{Q}{H_{00}+2b-c^\top A^{-1}c}
              -\sum_i\log R_{ii}-\tfrac12\log|A/\lambda|.
$$

The last determinant comes from integrating the depths. The power on the residual energy comes from integrating the unknown scale. For the empty family the depth correction and its log determinant vanish. Retaining the covariance determinant and using the common numerator matter. Dropping them would let a flexible activity fit change the weights of the competing explanations without paying for its predictive spread.

## How the vote works

Assign half the prior to no added activity and split the other half equally among 18 settings. Choose one of the two proposed periods, a coherent envelope or a lifetime of $2P$ or $6P$, and a scale $a$ of 0.5, 2 or 8. All four families use this same grid, including the family with no transits. For each family calculate $L_J=\log\sum_m \pi_m\exp(\ell_{J,m})$. Average the pair depths $A^{-1}c$ with weights $\pi_m\exp(\ell_{AB,m}-L_{AB})$.

Keep the pair only when both mean depths are positive and $L_{AB}-\max(L_\emptyset,L_A,L_B)\ge\log 20$. A star rotating at an unrelated period, multiple active latitudes, eclipses and stellar flares can fall outside this comparison. Earlier selection uses the same flux. The threshold has no interpretation as discovery odds. The [later forecast](../forecast/README.md) is a separate check. The two scores share information and must never be multiplied as independent evidence.

## Independent numerical route

Run `python -BI research/round-nine/rotation/verify.py` from the repository root with the [scientific Python environment](../../round-four/README.md). The check integrates Fourier weights by quadrature, constructs dense covariances, removes block drift in original coordinates and evaluates a four-degree-of-freedom Student density including the template covariance. Across twelve family comparisons, including coincident clocks, the maximum absolute log-score discrepancy on the station was $6.36\times10^{-11}$. Numerical agreement checks the integral. The blind trial checks whether using it helps.
