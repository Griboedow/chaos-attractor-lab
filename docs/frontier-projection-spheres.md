# Coexisting attracting cycles, thin expanding sets and singular returns

**2026-12-12.** At the [exact archived sphere parameters](soft-sphere/manuscript.md), Case 155 has **two distinct attracting cycles of least period two**. Case 251 has **at least three distinct cycles of every least period from 27 onward**. Both maps have compact invariant sets with positive entropy whose points are excluded from every regular attracting set and its open basin. In both maps there are uncountably many pairwise disjoint compact invariant sets with positive entropy.

The results do not identify the irregular numerical portrait with an attracting set. In particular, the two periodic sinks occur at the same parameters as Case 155's portrait. The calculations do not place its archived start in either basin.

| Case | Certified object | Return times | Entropy exceeds, per step | Other conclusions |
| --- | --- | --- | ---: | --- |
| 155 | Two disjoint sinks | 2 each | | Explicit open basins near each cycle |
| 155 | Uniformly expanding set | 1, 7 | 0.22747 | Hausdorff dimension below 0.12, every least period from 7 |
| 251 | Uniformly expanding set | 2, 12 | 0.12545 | Hausdorff dimension below 0.10, every even least period from 12 |
| 251 | Saddle graph A | 1, 27 | 0.09060 | Every least period from 27 |
| 251 | Saddle graphs B and C | 1, 23 each | 0.10160 each | Every least period from 23 in each graph |

Within each case the different objects in the table have pairwise max-norm distance greater than 0.01. The entropy and period bounds concern the indicated invariant sets. The finite lengths of the returns do not bound how soon a plotted orbit will approach one of them.

## Model and certificates

Use the [stored hexadecimal sites and parameters](../results/soft-sphere/runs/soft-sphere-verification01/report.json) as exact reals. For sites $`b_i`$, inverse temperature $`q=1/\tau`$ and relaxation $`\beta`$ put

```math
p_i(x)=\frac{\exp(-q\|x-b_i\|^2)}{\sum_j\exp(-q\|x-b_j\|^2)},\qquad
m(x)=\sum_i p_i(x)b_i,\qquad V(x)=2m(x)-x,
```

```math
F(x)=\beta x+(1-2\beta)m(x)+\beta V(x)/\|V(x)\|.
```

The regular domain excludes $`V=0`$. The [verifier](../research/frontier/projection_spheres.py) uses the [compact proposals](../records/frontier-projection-spheres.json) and the [inverse and derivative tests](../research/closures/product.py). Run `python research/frontier/projection_spheres.py` with Python 3.11 or later and `python-flint==0.9.0`. Every strict comparison uses Arb ball arithmetic at 220 bits.

To reduce cancellation on a box with midpoint $`x_0`$, choose a fixed vector $`a`$ close to $`m(x_0)`$. Compute the weights with log scores

```math
q\left[b_i\cdot(2x_0-b_i)+2(b_i-a)\cdot(x-x_0)\right].
```

They differ from the original log scores by a common term. Thus $`m=a+\sum_i p_i(b_i-a)`$, and the derivative is $`2q\sum_i p_i(b_i-m)(b_i-m)^\top`$. The derivative of normalization at $`V`$ is $`(I-uu^\top)/\|V\|`$ for $`u=V/\|V\|`$. Each evaluated box excludes the normalization pole, except at the explicit terminal zero of the separate escape test where only $`V`$ is evaluated.

## Two positive attraction results in Case 155

For each sink use the proposed chart matrix $`B`$, the refined center $`c`$ and radius $`r=10^{-5}`$. The refinement need only supply a point. The proof works in the ellipsoid $`D=c+B\{y:\|y\|_2\le r\}`$. Enclose the derivative over its containing chart cube. With $`G=F^2`$ the checked inequalities are

```math
\sup_D\|B^{-1}DG\,B\|_2\le L<0.999,\qquad
\|B^{-1}(G(c)-c)\|_2+Lr\lt r .
```

The norm bounds use $`\|M\|_2^2\le\|M^\top M\|_\infty`$. The two certified upper bounds are below 0.99579 and 0.99877 respectively. The contraction theorem gives a unique fixed point of the return in each ellipsoid. Each ellipsoid lies more than 0.1 in max norm from its one-step image, so both least periods are two. The two pairs of enclosures are disjoint. Convergence on the closed ellipsoids is uniform by the contraction estimate. Strict return inclusion and continuity extend attraction to neighborhoods of the entire cycles. Representative centers rounded to six decimals are

| Cycle | First phase | Second phase |
| --- | --- | --- |
| A | (−0.999620, 0.816794, −0.547596) | (−0.780490, 1.030373, −0.543528) |
| B | (−0.917565, 0.979518, −0.405835) | (−0.862457, 0.867551, −0.685264) |

## Expanding sets and finite-time poles

Apply the [inverse test](product-closures.md#inverse-test) to $`F^s`$ with $`s=1`$ for Case 155 and $`s=2`$ for Case 251. Each base is a chart ball of radius $`10^{-6}`$. The test gives two strict inverse returns $`g,h`$ on that ball of lengths $`s,L`$ as in the table, with Lipschitz bounds $`a,b<1`$. Every infinite sequence of returns defines a point by nested inverse images. Their compact set $`K_0`$ satisfies $`K_0=g(K_0)\cup h(K_0)`$. Add all intermediate forward phases of those branches to form $`K`$. Then $`F(K)=K`$. The first inverse ball on the long return is separated from all other phases. It supplies a marker that occurs once per long return and nowhere on a short return. The [expansion argument](product-closures.md#constructing-the-invariant-set) applies since each complete forward branch has inverse derivative norm at most $`\max(a,b)<1`$ and the finite intermediate pieces have bounded inverse derivatives.

For $`d=0.12`$ and $`d=0.10`$ respectively the verifier checks $`a^d+b^d<1`$. The strict inequality persists for some $`d'<d`$. The length-$`n`$ prefix cover of $`K_0`$ has sum of $`d'`$ powers of diameters bounded by

```math
(2\cdot10^{-6})^{d'}(a^{d'}+b^{d'})^n
```

in chart coordinates. This tends to zero, proving the dimension upper bound. Invertible linear changes and the finitely many smooth forward phases preserve this upper bound. In particular neither expanding set contains a nontrivial connected curve.

A separate inverse test solves $`V(y)=0`$ with nonsingular derivative and pulls this solution back into the base through **21 regular forward steps in Case 155** and **10 in Case 251**. The different radial limits near the final point make the singularity nonremovable. Applying every finite inverse word to that initial escape point gives new escape points. By shrinking diameters they accumulate at every point of $`K_0`$. Continuity through each regular intermediate phase gives the same conclusion at every point of $`K`$. No open neighborhood of any such point supports all forward iterates. This excludes these sets and every one of their points from open basins of regular attractors. Consequently neither map has a regular compact global attractor attracting all bounded regular orbits. Such an attractor would have to contain $`K`$ by invariance and uniform attraction.

## Three separate saddle constructions in Case 251

Each graph consists of a self-loop at box zero and a single long cycle visiting the other boxes in order. In each prescribed affine chart the source is $`[-1,1]^3`$. For the edge map $`H`$ in target coordinates choose $`d`$ near the first horizontal derivative and bound

```math
R_i=|H_i(0)|+\sum_{j=1}^3
\sup_{[-1,1]^3}|\partial_jH_i-d\,\mathbf1_{i=j=1}|.
```

The tests $`1+R_1<|d|,\ R_2<1,\ R_3<1`$ give the [sequence contraction](product-closures.md#two-sided-orbits-in-the-trap) for every bi-infinite graph path. A marker on each long loop is separated by more than 0.05 in max norm from every other box in that graph. Separate interval comparisons between all boxes of different graphs, and all forward phases of the expanding construction, give the gaps stated above. These graphs cannot individually attract a neighborhood. Their marker histories give arbitrarily fine finite partitions into separated compact classes, incompatible with uniform attraction of finitely many connected neighborhoods as in the [connected-image argument](product-closures.md#why-the-coded-subsystems-themselves-cannot-attract).

## Entropy, least periods and a continuum of disjoint invariant sets

In every construction a word with one long loop and $`k`$ short loops, repeated periodically, gives a periodic orbit with exactly one marker per word. Its least period is $`L+ks`$. Distinct words with equal total duration are separated by a marker at some time before that duration. Counting words by their last loop gives the lower bound $`h`$ whenever $`e^{-sh}+e^{-Lh}>1`$. The strict inequalities verified at the tabulated rates give strict lower bounds by continuity.

For a stronger multiplicity statement denote the short and long loops by $`S,T`$. Pick any $`\alpha\in[0,1]`$. For integer $`i`$ put $`a_i=\lfloor(i+1)\alpha\rfloor-\lfloor i\alpha\rfloor`$. In each superblock use $`S^L`$ when $`a_i=0`$ or $`T^s`$ when $`a_i=1`$, then independently choose either $`ST`$ or $`TS`$. Its total duration is $`H=sL+s+L`$ and its marker count is $`1+s a_i`$. Take the shift closure of these bi-infinite paths, including all time phases, and their realized points. The resulting set is compact and maps onto itself. Compactness follows by matching labels on successively longer finite windows and taking a diagonal limit of the corresponding orbit segments in the compact enclosures.

Each run of $`m`$ complete superblocks has marker count within $`s`$ of $`m(1+s\alpha)`$ by telescoping. This bounded discrepancy, allowing two partial blocks, persists in the closure. Every orbit in the set therefore has marker frequency $`(1+s\alpha)/H`$. The marker is detected by the physical state, so distinct values of $`\alpha`$ give disjoint sets. The independent last choice supplies $`2^m`$ separated segments of length $`mH`$, proving entropy at least $`(\log2)/H`$ on each. In particular the expanding branch alone gives a continuum of disjoint positive-entropy sets of dimension below 0.12 in Case 155 and below 0.10 in Case 251. None of these thin sets belongs to an open regular basin.
