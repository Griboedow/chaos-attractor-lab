# Positive entropy outside every basin in sign Yogi

For Cases **44** and **7590**, there are bounded regular orbits whose
accumulation sets have positive topological entropy and lie outside the
basin of **every** compact attracting set. In particular these accumulation
sets cannot attract neighborhoods. The same holds for all parameters in
the closed boxes of radius $`10^{-7}`$ in each of $`b,c,e`$ around the
[registered values](../results/yogi-geometry/render/analysis.json), using
either decimal or binary64 centers.

| Case | Dimension of the set of such starts | Entropy on each resulting limit set, nats per update |
| --- | --- | --- |
| 44 | $`>2.17`$ | $`>0.08727`$ |
| 7590 | $`>2.09`$ | $`>0.08711`$ |

Each fixed parameter triple admits a **continuum of pairwise disjoint**
limit sets satisfying the entropy and basin conclusions. The dimension
bounds concern a family of starts. Membership of the two archived portrait
starts in that family remains undecided.

[Portraits](../README.md) · [Attraction](attraction-extensions.md) · [Switching obstruction](optimizer-closures.md#switching-obstruction) · [Verifier](../research/frontier/optimizer_switches.py)

## Two strips per case

For $`s=\mathrm{sgn}(v-x^2)`$, use the autonomous update

```math
M=bm+(1-b)x,\qquad V=v-(1-c)s x^2,\qquad
F(x,m,v)=\left(x-\frac{M}{\sqrt V+e},M,V\right).
```

Write physical coordinates as $`Z+B(u,y,w)^\mathsf{T}`$. The verifier
gives the exact binary chart constants, the section half-widths
$`R,Y,W`$ and two disjoint closed intervals strictly inside $`(-R,R)`$.
Strip $`H_i`$ is the product of interval $`i`$ with the entire rectangle
$`[-Y,Y]\times[-W,W]`$. In the table, a 1 denotes the strictly positive
switch and a 0 the strictly negative switch.

| Case | Strip | Sign word | Duration $`n_i`$ | Left image | Right image | Lipschitz bound $`D_i`$ |
| --- | --- | --- | --- | --- | --- | --- |
| 44 | A | `1011` | 4 | $`u'>R`$ | $`u'<-R`$ | 24 |
| 44 | B | `10110110101101` | 14 | $`u'<-R`$ | $`u'>R`$ | 165 |
| 7590 | A | `1100111` | 7 | $`u'>R`$ | $`u'<-R`$ | 500 |
| 7590 | B | `111100111` | 9 | $`u'>R`$ | $`u'<-R`$ | 12000 |

On each whole strip the prescribed word holds strictly and the memory
remains positive. The two end faces satisfy the inequalities shown after
$`n_i`$ steps. Whenever $`|u'|\le R`$, both transverse outputs are
strictly inside the section. The Lipschitz bounds apply to the entire
strip in the chart maximum norm.

A continuous path joining the opposite first-coordinate faces inside
the section contains a subpath crossing either chosen strip. By taking
the first hit of the far face and the preceding last hit of the near
face, the image of this subpath contains a path crossing the section.
Iteration imposes any finite sequence of blocks. Nested closed parameter
intervals on the original path realize each infinite sequence. This
works on **every** straight horizontal line of the section.

## A limit set disjoint from all compact attracting basins

Use any universal sequence of blocks, meaning every finite block word
occurs infinitely often. All the intermediate states lie in the compact
union of $`F^j H_i`$ for $`0\le j<n_i`$. This union avoids the switch,
so the map is continuous there. The accumulation set $`L`$ is nonempty,
compact and satisfies $`FL=L`$. For surjectivity take a converging
subsequence of predecessors of visits approaching the chosen point.

The two blocks have different proportions of positive signs. Arbitrarily
long repetitions of either occur arbitrarily late. An eventually periodic
sign tail would have the same limiting proportion on all such long
intervals. Thus the sign sequence cannot become periodic. The
[switching obstruction](optimizer-closures.md#switching-obstruction)
applies throughout these parameter boxes since $`0<c<1/2`$.
Consequently the orbit cannot approach any compact attracting set $`K`$.
If a point of $`L`$ approached $`K`$, some iterate would enter its open
attracted neighborhood. The same finite iterate is continuous at that
point because all intervening switches are strict. Nearby visits by the
original orbit would then enter the neighborhood too, a contradiction.

Each finite block word occurs starting at some point of $`L`$. Pass to
a limit along its occurrences at increasing times and use continuity and
closedness of the strips. Among words of the same total duration $`n`$,
two distinct words first differ at a common block boundary before time
$`n`$. Their points are separated there by the fixed gap between strips.
Thus the number $`a_n`$ of such words bounds from below a separated-set
count on $`L`$. For the stated bound $`h`$ the verifier checks

```math
\sum_i e^{-h n_i}>1,\qquad
\sum_{n\ge0}a_n e^{-hn}=\sum_{k\ge0}
\left(\sum_i e^{-h n_i}\right)^k=\infty .
```

Divergence persists at some larger exponent by strictness. The upper
exponential growth rate of $`a_n`$, hence also the entropy, exceeds
$`h`$.

## Dimension of the exceptional starts

Choose $`d`$ slightly above 0.17 or 0.09 respectively so that
$`S=\sum_i D_i^{-d}>1`$, possible by the checked strict inequalities.
Give the block sequence independent probabilities $`D_i^{-d}/S`$
and the transverse rectangle normalized area. Almost every sequence is
universal, since disjoint trials of each finite word have positive success
probability. Every such sequence and every transverse coordinate have
at least one realizing start.

Let $`\delta`$ be the gap between the first-coordinate intervals.
A box of diameter $`r<\delta`$ meeting these starts determines a
common block prefix. For one start in the box choose the least $`k`$
with $`D_{i_1}\cdots D_{i_k}r\ge\delta`$. Before that boundary the
Lipschitz estimates keep all other starts in the box within the strip
gap at successive block entries. Induction forces agreement through
block $`k`$. The probability of that prefix is at most
$`(r/\delta)^d`$. Its product with the area fraction of the projected
box is at most $`r^{2+d}/(4YW\delta^d)`$. Thus any countable cover
of the starts gives a cover of a full-measure family of codes and
transverse coordinates with this cost bound. The Hausdorff dimension
is at least $`2+d`$. An invertible affine chart preserves the dimension.

## A continuum of disjoint limit sets at one parameter value

Fix any one admissible triple. Keep the entropy bound $`h`$ and define
$`p_i=e^{-hn_i}/S_h`$ with $`S_h=\sum_i e^{-hn_i}>1`$. Then

```math
-\sum_i p_i\log p_i=h\sum_i p_i n_i+\log S_h .
```

Choose $`h'>h`$ close enough that the left side exceeds
$`h'\sum_i p_i n_i`$. For large $`N`$, put $`k=\lfloor Np_A\rfloor`$.
For both $`t=k,k+1`$ we have

```math
\log\binom Nt > h'\big(t n_A+(N-t)n_B\big).
```

Indeed with $`q=t/N`$ the probability of $`t`$ successes in $`N`$
independent trials of probability $`q`$ is maximal among the possible
counts by the ratio of successive terms. It is at least $`1/(N+1)`$.
Taking logarithms and using $`q\to p_A`$ gives the inequality.

For each irrational $`\alpha\in(k/N,(k+1)/N)`$, group consecutive
blocks in batches of $`N`$. Batch $`j`$ contains exactly

```math
t_j=\lfloor(j+1)N\alpha\rfloor-\lfloor jN\alpha\rfloor
```

copies of A in any order, with the remaining places occupied by B.
For each length $`m`$ choose a string of $`m`$ consecutive counts
that occurs infinitely often. Prescribe every compatible ordering of
these batches infinitely often. These countably many tasks can use
disjoint intervals, since each next occurrence can be chosen beyond
all previously assigned batches. Fill all unused batches arbitrarily.

Take a realizing start and its accumulation set $`L_\alpha`$. Each
prescribed ordering occurs in this set by the same compactness argument
as above. For fixed $`m`$ all these orderings have the same total
duration $`n`$, and their number exceeds $`e^{h'n}`$ by multiplying
the binomial bounds. The strip gap again gives separation. As
$`m\to\infty`$, the entropy is at least $`h'>h`$.

Let $`r_i`$ be the number of positive signs in block $`i`$. The
frequency of positive signs converges uniformly over all starting
times to

```math
\rho(\alpha)=\frac{\alpha r_A+(1-\alpha)r_B}
{\alpha n_A+(1-\alpha)n_B}.
```

The floor differences telescope with an error less than one in the
count of A over complete batches. Two cut batches have uniformly
bounded duration. The same frequency holds at every point of
$`L_\alpha`$, since each finite sign string there occurs along the
realizing orbit by strictness of the switches. The two sign proportions
differ, so this fractional linear function has an inverse with rational
coefficients. The frequencies are distinct and irrational. Thus the
$`L_\alpha`$ are pairwise disjoint, and the switching obstruction
excludes every one of their points from all compact attracting basins.

## Interval verification

Run `python research/frontier/optimizer_switches.py` with NumPy and
python-flint. Arb bounds the parameter boxes and all tests at 128-bit
precision. For local state and parameter deviations $`\Delta,\eta`$
the enclosed state is $`z+P(L\Delta+E\eta)`$. Start with
$`P=B,L=I,E=0`$. Advance the center $`z`$ at center parameters.
With $`J,H`$ the state and parameter derivatives on the enclosed box,
change to a proposed frame $`Q`$ by

```math
L'=Q^{-1}JPL,\qquad E'=Q^{-1}(JPE+H),\qquad P'=Q .
```

This follows by the chain rule and the mean value bound in state and
parameters together. Each sign is verified before using its derivatives.
At the end the maximum absolute row sum of $`B^{-1}PL`$ bounds the
derivative in the original chart. The strips are convex. Floating point
QR and splitting weights only propose frames and subdivisions. The
inverse enclosures and the acceptance tests use interval arithmetic.

The reference run tested 41 and 701 boxes in Case 44, then 8,673 and
61,759 boxes in Case 7590, counting parent boxes and face checks.
