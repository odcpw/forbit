# 05 and 17 · Which extra dips deserve a closer look?

A large excess in the first years can carry a marginal excess in the
last years over the joint threshold. Sorting by distance above that
threshold also gives the first slots to cases that already look clear.
We test whether repeated, moderately uncertain dips make better use of
a fixed number of reviews.

[The rule](priority.py) orders only extra dips that already passed the
[fit](../joint17/Methods.md) and all other checks. It cannot change the
chosen period or alter eligibility. Build the margin and value orders
within each round, breaking ties by increasing sealed token rank. For
each cap (40 and 32), every policy takes the minimum of that cap and
the smallest eligible count among policies in that round.

## Three numbers from one fit

For each time block $b$, read the recorded excess $A_b$, error $s_b$,
standardized excess $Z_b$, timing leakage bound $U_b$ and consistency
$c_b$. Consistency is the fraction of intervening dips deeper than a
quarter of the median depth at the proposed long-period events.
Keep the fit's recorded rounding, including that of $Z_b$.

$$
z=\max\left(0,\min_b (Z_b-U_b/s_b)\right),\qquad
c=\min_b c_b,\qquad
h=\frac{|A_1-A_2|}{\sqrt{s_1^2+s_2^2}}.
$$

The weaker time block limits support. A second check asks how well one
extra depth fits both blocks. Completing the square gives

$$
\min_a\sum_{b=1}^2 (A_b-a)^2/s_b^2=h^2.
$$

One fitted depth leaves one residual degree of freedom. Use
$v=\max(1,h^2)$ as a working variance multiplier. Disagreement can
inflate the nominal noise scale. Close agreement cannot shrink it.
The public triple $(z,c,h)$ and tie rank suffice to replay the order.

## A bounded premium for uncertainty

Consider a hypothetical repeat measurement $X$ in standardized units
with mean at least $z>0$ and variance at most $v$. Put
$D=X-\mathbb E X$. On $X\le0$, $(D-t)^2\ge(z+t)^2$ for any $t\ge0$.
Taking expectations and minimizing $(v+t^2)/(z+t)^2$ at $t=v/z$ gives

$$
\Pr(X>0)\ge R=\frac{z^2}{z^2+v}.
$$

The bound is sharp under these assumptions. Place mass $R$ at
$z+v/z$ and the rest at zero. Give zero support to $z=0$ and keep that
call in the queue. The measured support and scatter are plug-in
estimates. Period selection, time-correlated noise and changing eclipse
shapes can all break the repeat model. **No probability of an
astrophysical signal follows from this calculation.**

Assign one unit of value to a positive repeat, plus a premium
$q=1/\sqrt{1+z^2}$. This is one nominal error divided by the root mean
square of a unit-variance measurement centered at $z$. The premium
rewards remaining uncertainty, with no bonus for excess scatter.
Weight the sum by the observed recurrence $c$. Our ranking value is

$$
V=c\,R(1+q).
$$

This is a choice of utility. A fixed number of equal-cost reviews
maximizes the sum of these working lower values by taking the largest
first. For $h\le1$, $V/c=(1-q^2)(1+q)$ peaks at $q=1/3$, or
$z=\sqrt{8}$, with value $32/27$. It tends to one for overwhelming
support and to zero for vanishing support. No faint or strong label
enters the order. A genuine change in depth can lower the rank.

## Protecting at least 95% of the original reviews

In a development replay on the retired hosts, switching from the
six-period margin queue to expanded periods with unrestricted value
ordering cost 72 strong recoveries in 280 slots. That comparison changes
both generation and ranking. To limit displacement by ranking alone,
the primary rule allows at most one newcomer per 20 occupied slots.
The unrestricted value order is descriptive only.

For each period policy separately, let $k$ be the common occupied count.
The baseline set $B$ contains its first $k$ calls in decreasing order of
the previous margin, joint score minus the larger of 3.5 and the timing
limit. Scan in decreasing value order. Accept each call until $k$ have
been selected, skipping calls outside $B$ once $b=\lfloor k/20\rfloor$
outsiders have entered. A round of 40 allows two entrants, a round of
32 allows one. Recompute the set for each cap and host deletion.

To see why this maximizes total value subject to the limit, take any
prefix of the value order. If it contains $i$ members of $B$ and $j$
outsiders, no feasible selection can use more than
$\min(k,i+\min(j,b))$ of them. The scan attains that bound at every
prefix and fills $k$ slots because $B$ alone suffices. Its first,
second and all subsequent choices therefore have value at least as
high as the corresponding choices in any feasible selection, with ties
resolved by the sealed order.

At least $k-b$ **calls** survive from the same selector's margin queue.
Any particular success count can fall by at most $b$ within that round.
There is no such overlap guarantee between different period selectors,
and the retained fraction of strong signals can be below 95%.

## Development check on the retired six-period experiment

We inspected the earlier labelled diagnostics to design this rule.
Keeping the [cone selector](../competing/Methods.md) fixed gives 351
eligible calls across seven rotations. Counts below use the same
occupied slots in each pair. Unlabelled calls also consume slots.

| Cap | Order | Used | Faint correct | Strong correct | Both combined | Off target | Unlabelled |
| ---: | --- | ---: | ---: | ---: | ---: | ---: | ---: |
| 40 | Previous margin | 280 | 33 | 234 | 267 | 10 | 3 |
| 40 | Constrained value | 280 | 40 | 237 | 277 | 2 | 1 |
| 40 | Unrestricted value | 280 | 54 | 225 | 279 | 1 | 0 |
| 32 | Previous margin | 224 | 5 | 214 | 219 | 4 | 1 |
| 32 | Constrained value | 224 | 12 | 212 | 224 | 0 | 0 |
| 32 | Unrestricted value | 224 | 49 | 175 | 224 | 0 | 0 |

At the tighter cap, unrestricted ordering yielded 39 fewer strong
recoveries and 44 more faint ones. The constrained rule yielded two
fewer strong recoveries and seven more faint ones. The four previous
off-target reviews at this cap came from a single underlying
star. Rotations reuse stars, so a few backgrounds can drive the apparent
improvement. These development numbers do not establish performance on
fresh stars or the value of actual follow-up observations.
