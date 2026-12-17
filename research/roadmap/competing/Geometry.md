# When several periods explain the same dips

A catalogue of candidate periods can contain the right answer and
still be impossible to interpret. Here is one way to tell how much
information ties two periods together, why a gap can destroy that
information, and how the [selector](Methods.md) uses the result.

## Complete observations give a simple arithmetic rule

Count the shorter eclipses by integers $j$. If every $m$th eclipse has
an extra loss, starting in class $a$, its indicator is

$$
x_j=\mathbf{1}\{j\equiv a\pmod m\}.
$$

For the rival $y_j$ use class $b$ modulo $n$. First assume equal
precision, constant short depth, and one or more complete repeats of
the least common multiple. Remove the common baseline by centering both
columns. The means were $1/m$ and $1/n$. With $g=\gcd(m,n)$, the
simultaneous equations have a solution exactly when $g$ divides $a-b$.
When they do, one event in each block of $mn/g$ belongs to both. Thus

$$
\rho=\frac{g\,\mathbf{1}\{g\mid(a-b)\}-1}
               {\sqrt{(m-1)(n-1)}}.
$$

Two coprime periods in units of the short clock are orthogonal after
centering. For aligned fourth and eighth eclipses the correlation is
$3/\sqrt{21}$. If the excess must be nonnegative, the squared fraction
of the target column left after fitting that rival is
$1-\max(0,\rho)^2$, here $4/7$. An incompatible phase gives negative
correlation. In that case the best rival amplitude is zero.

There is also an exact result for a finite list with **distinct**
multipliers greater than one. With every cycle of a common multiple
observed and a constant baseline, the centered columns are linearly
independent. Pick a multiplier $m$ that divides no other remaining
multiplier. At frequency $1/m$ its discrete Fourier coefficient has
magnitude $1/m$. Each other column has coefficient zero since it has
no harmonic at that frequency. The baseline contributes zero too.
Any vanishing combination must therefore have zero coefficient on this
column. Remove it and repeat. A complete common multiple can be far
longer than a mission. This proof cannot be applied to a partial one.

## A gap can defeat every pairwise check

Suppose the short eclipse repeats every 32 days. The candidates are
64, 96 and 128 days, aligned at cycle zero. In every twelve short
cycles suppose we observe only indices 1, 4, 5, 6, 7, 8 and 11.

| Observed short cycles | 64 days | 96 days | 128 days |
|---|---:|---:|---:|
| 1, 5, 7, 11 | 0 | 0 | 0 |
| 4, 8 | 1 | 0 | 1 |
| 6 | 1 | 1 | 0 |

Every pair is distinguishable in this idealization. Yet the 64-day
column equals the **sum** of the other two on every observed event.
The equality survives any common weighting or linear drift removal.
No amount of precision on just those events can tell a single
64-day extra dip from a suitable combination of 96- and 128-day dips.
An observation at cycle 2 would separate the two predictions. The
example assumes identical dip shapes and additive depths. It is a
constructed counterexample, with no claim about the actual sampling
of Kepler or the existence of such a system.

The example can be verified directly with NumPy.

```python
import numpy as np

j = np.array([1, 4, 5, 6, 7, 8, 11])
x = (j[:, None] % np.array([2, 3, 4]) == 0).astype(float)
assert np.array_equal(x[:, 0], x[:, 1] + x[:, 2])
x -= x.mean(axis=0)
for i in range(3):
    assert np.linalg.matrix_rank(np.delete(x, i, axis=1)) == 2
```

## The cost of ambiguity with real sampling

For observed-event columns $M$, positive diagonal precision $W$ and
common drift basis $B$, take $X=W^{1/2}B$. The matrix of weighted
inner products after drift removal is

$$
K=M^\top W^{1/2}(I-XX^+)W^{1/2}M .
$$

Normalize its entries by $\sqrt{K_{ii}K_{jj}}$ for the observed
correlations. The denominators can vanish. Even the sign of a
correlation can change from the arithmetic case when times are missing.
The implementation uses the actual rows and solves the projection with
least squares. It then allows a nonnegative **mixture** of rival columns.
For target $i$ the squared separation for unit extra depth is

$$
D_i^2=\min_{b\ge0}
\left(K_{ii}-2b^\top K_{-i,i}+b^\top K_{-i,-i} b\right).
$$

If we add one event of weight $w$, with fixed basis functions and a
fixed list of rivals, every candidate residual sum of squares increases
by $w$ times one squared residual. Taking the minimum cannot decrease
$D_i^2$. The gain can be zero even for precise data if a previous best
explanation predicts the new event too. This monotonicity is conditional.
Adding a time block may change the fitted short period, the noise model,
the proposed rivals and the number of drift parameters.

As a scale check imagine independent Gaussian noise with exactly the
specified precision. Compare two fixed mean light curves, one with
amplitude $A$ on $i$ and one with the closest mixture and allowed drift.
In whitened coordinates their separation is $A D_i$ for $A\ge0$.
With equal prior odds and equal loss the optimal rule cuts halfway
between the means on their connecting line. Its error is
$\Phi(-A D_i/2)$, where $\Phi$ is the standard normal distribution
function. No decision rule can have a smaller worst-case error over a
family containing this pair. At $D_i=0$ it is a coin toss.

Here the search selects peaks on the same data used to estimate
noise and shapes. Stellar noise need not be Gaussian. The distinction
between fixed and selected hypotheses is why our [test](Protocol.md)
measures mistakes after the full search instead of interpreting the
selector threshold as a tail probability.
