# 05 · Can two eclipse forecasts explain the same observations?

A light curve can predict the next dip exactly and still give the wrong
orbital period. A dip every P days and two identical eclipses every 2P
days agree at **every** time. No extra visits in that same observable
can distinguish those two idealized systems.

[ambiguity.py](ambiguity.py) measures the smallest separation of two
forecasts on the available exposures. It extends the [fixed alternating
case](../orbits/Contrast.md) to mixed blocks, unequal noise, a background
that can drift within each block and rival eclipses with free depths.

## What goes into the distance

Use one common time mask for both explanations. Include exposures where
only the rival predicts an eclipse, exposures between detected dips and
observed quiet intervals. Gaps have no rows. Use the exposure average of
each template when modelling finite exposures.

* The vector x fixes the proposed signal, including depth. Letting both
  models shrink to zero would always give zero distance.
* Each column of Y describes one rival signal with the same sign convention.
  One column allows an overall nonnegative scale with fixed depth ratio.
  Two columns allow separate nonnegative primary and secondary depths.
  The same coefficients apply across all blocks. The comparison is
  directional. Reversing the roles can change the answer.
* Both explanations may add an arbitrary intercept and slope per block.
  The i-th observation has a positive noise scale σᵢ. Each explanation
  may also replace up to b whole blocks with arbitrary values. Block
  membership and the observation mask must be fixed for the comparison.

For each block g, divide its rows by their noise scales and project out
the similarly scaled columns 1 and t. Write R_g for this operation.
Weighted centering followed by removal of the centered time direction
does this even at irregular times. With one distinct time the slope
adds nothing. With only two observations at distinct times the affine
fit consumes all the information.

The distance for B blocks is

    k = min(2b, B)
    d² = min over cuts |D| = k and depths a ≥ 0
         Σ_{g outside D} ||R_g x_g − (R_g Y_g) a||².

Why twice the budget? If both explanations can fit one observation, the
union of their bad blocks has size at most 2b. Removing extra blocks cannot
increase the minimum. On common good blocks the difference of the two
backgrounds is itself an arbitrary affine function, so projection gives
the smallest attainable residual. Conversely, split any cut between the
two explanations, at most b each, and let each corrupted side copy the
good one. On the remainder choose the minimizing background difference.
Giving both models the midpoint of the resulting forecasts costs d/2 in
weighted Euclidean norm for each. By the triangle inequality, any shared
observation within error ε of each good forecast requires d ≤ 2ε. The
midpoint attains this condition, including equality.

## Computing the minimum

For every block accumulate the Gram matrix of the projected columns
[x, Y]. Sum matrices of retained blocks for each cut. With one rival
column y the optimal scale is max(0, x·y / (y·y)), or zero for a zero
column, where the vectors now refer to retained, projected samples.
With two columns, compare both rays and any feasible interior solution of
the two normal equations. For a singular pair the cone is a line, a ray
or zero, so its two rays suffice. Taking the lowest energy over the cuts
solves the stated problem exactly in real arithmetic.

Removing the largest residuals **before** refitting can miss an exact
ambiguity. Consider four blocks with identical unit-norm projected rival
shape and proposed depths 1, 1, 3, 4. The fit using all blocks gives 2.25.
Removing the two largest squared residuals leaves 1 and 3. Removing 3 and
4 instead leaves two exactly equal depths.

There are B choose k cuts. The implementation batches masks and sums
retained terms directly. The intended budgets are 0 and 1. Near collinearity
triggers a sample-space least-squares check. A projected column within
64 machine epsilons of zero relative to its original weighted norm in a
block is treated as zero, since scaling pure rounding error can introduce
a spurious signal. The winning residual is evaluated in sample space.
These floating-point safeguards do not establish interval arithmetic
guarantees. Avoid interpreting small numerical differences at a tie.

## What changes if the timing can move?

The executable comparison fixes timing at the supplied values. Minimizing
over a finite list of rival epochs gives an **upper** bound on the distance
to the whole continuous family. A small grid distance supplies a witness.
A large grid distance alone cannot rule out an overlooked epoch.

Here is a complementary lower bound for a future continuous timing test.
Hold x and the mask fixed. For one retained set write X and A for the
projected proposed vector and the projected rival matrix at a grid point.
Suppose every projected rival M in that point's cell satisfies

    ||M − A||₂ ≤ η       (operator norm)
    m = min_{a ≥ 0, ||a|| = 1} ||A a||.

For two columns with nonnegative inner product, m² is the smaller column
energy. With negative inner product the smaller eigenvalue of the Gram
matrix works exactly, since taking absolute values of an eigenvector's
entries cannot increase the quadratic form. For a single column m is
its norm.

Let w = M a be the nearest point in the rival cone to X. Projection onto
a closed convex cone gives ||w|| ≤ ||X||. If η < m and w is nonzero,
w and A a make an acute angle since ||w − A a|| ≤ η ||a|| < ||A a||.
The sine of this angle is at most η/m by projecting A a onto the line
through w. Hence w lies within ||X|| η/m of the ray through A a.
The triangle inequality gives

    dist(X, cone(M)) ≥ max(0, dist(X, cone(A)) − ||X|| η/m).

If w vanishes the same bound follows from dist(X, cone(A)) ≤ ||X||.
For η ≥ m use zero. Minimize the lower bounds over **all** cuts and
cells. Choosing the cut that won at the grid point need not suffice.

One way to obtain η for a unit-height box shifted by at most h is to
bound the change of each exposure fraction by min(1, h / exposure length).
Shifting a window integral by h moves at most h of unit-height area in
either direction. Divide these bounds by the noise scales and take the
Frobenius norm across rows and columns. Orthogonal projection cannot
increase that bound. This can be very loose. No continuous timing
guarantee is inferred for the present run.

## Interpretation and independent check

For two fixed Gaussian means with independent known noise scales and equal
prior weights, the closest pair admits average forced-choice error Φ(−d/2).
On corrupted blocks allow imitation of the other distribution. On good
blocks the normalized log likelihood comparison reduces to projection onto
the mean difference with the midpoint threshold. This is a difficult pair
within the specified model. Fitting signals on the same data, correlated
noise, additional aliases, source confusion and selection can all change
the actual error. The score gives no posterior probability or survey
false-alarm rate. Independent labels and matched decision coverage are
needed to test whether ranking by it helps.

Run `python -BI research/roadmap/blind/ambiguity.py` from the repository
root. Six observed dips leave one unexplained after two block deletions
under an alternate-only forecast. One missing visit or an equal secondary
can remove that distinction. A further 96 small irregular examples compare
the implementation against direct fits with explicit signed baseline
columns, independent nonnegative least squares and exhaustive cuts.
