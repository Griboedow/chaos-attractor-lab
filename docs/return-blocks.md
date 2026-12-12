# Positive entropy in six archived attracting sets

[Portrait register](attraction-audit.md#case-index) · [Verification](#reproduction) · [FastICA inputs](fastica-dynamics.md#map-and-input-conventions)

**Result.** Each attracting set below contains a subsystem with a choice between two return paths, independently at every visit. This gives exponentially many distinct periodic points along a subsequence of times. The lower bounds are in nats per update of the original map. They concern the attracting set reached from a neighborhood of the archived start. They do not predict the Lyapunov exponent of that start.

| Case and certificate | Map | Components | Block lengths | Entropy greater than |
| --- | --- | ---: | --- | ---: |
| [2303801](../records/return-2303801.json) | Three-axis twist | 4 | 4, 76 | 0.029 |
| [2401313](../records/return-2401313.json) | Three-axis twist | 5 | 20, 130 | 0.0119 |
| [2000254](../records/return-2000254.json) | Three-axis twist | 14 | 56, 672 | 0.00284 |
| [2302642](../records/return-2302642.json) | Three-axis twist | 12 | 24, 336 | 0.00598 |
| [204](../records/return-204.json) | Gaussian FastICA | 2 | 8, 68 | 0.025 |
| [351](../records/return-351.json) | Gaussian FastICA, positive chart | 1 | 8, 63 | 0.0263 |

In Case 204 the components exchange places every step. In Case 351 the negative of the positive-chart attractor is another disjoint attractor. The map also has two attracting fixed points and an attracting antipodal pair outside these two sets.

## Two choices inside the same trap

A frame $`(c_i,A_i)`$ represents the image of the closed unit max-norm cube under $`u\mapsto c_i+A_i u`$. Its first coordinate is longitudinal. All centers and matrix entries are the exact binary64 numbers read from the linked JSON, with matrices stored row by row. The key `first` gives the length of block A. Block B uses the remaining rows. Each row points to the next in its block. Each last row points to **both** initial rows.

I located nearby returns numerically, refined the two cycles by Newton iteration on all their points simultaneously, and transported tangent directions along the cycles. These computations propose the frames. The proof starts over with the stored numbers. It uses no accuracy assumption on the Newton process.

For an edge $`i\to j`$, write $`G(u)=A_j^{-1}(F(c_i+A_i u)-c_j)`$. Let $`d=G(0)`$. Use Arb to bound $`D=DG`$ on the whole cube, with coordinate indices starting at one. The following strict inequalities and separation of the two initial frames are checked directly.

```math
\begin{aligned}
 \inf |D_{11}| &> 1+|d_1|+\sum_{j=2}^3\sup |D_{1j}|,\\
 |d_k|+\sum_{j=1}^3\sup |D_{kj}| &< 1,\qquad k=2,3.
\end{aligned}
```

Write a frame coordinate as $`(u,v)`$ with $`u`$ scalar. For fixed $`v`$ the first output is strictly monotone and covers the whole unit interval $`[-1,1]`$. Solve it for $`u`$ given $`v`$ and the next longitudinal coordinate. This solution has max-norm Lipschitz constant bounded by

```math
\frac{1+\sup|D_{12}|+\sup|D_{13}|}{\inf|D_{11}|}<1.
```

The other two outputs are strict contractions in the full input max norm. On the complete space of doubly infinite cube sequences following **any** block word, update each longitudinal coordinate by this inverse rule from its successor and its own transverse coordinate. Update each transverse coordinate from the preceding full state. The resulting operator is a contraction in the supremum distance, since there are finitely many edges. Its unique fixed sequence follows the given dynamics. Periodic words give periodic orbits by uniqueness. The realization is continuous in the product topology by compactness, passing to subsequences and uniqueness. Distinct pasts need not give distinct present states for a noninjective map.

The first frames are positively separated. Two words of the same total length $`n`$ differ at a common block boundary before time $`n`$. Periodically repeating each word therefore gives distinct fixed points of $`F^n`$ with a common orbit-separation scale. In particular restricting to equal-duration choices AB and BA gives the full one-sided binary shift as a factor for the corresponding iterate on a compact invariant subsystem. If $`a_n`$ counts words of total length $`n`$ including the empty word, then

```math
\sum_{n\ge0}a_n t^n=\sum_{j\ge0}(t^m+t^k)^j
```

for block lengths $`m,k`$. The radius of convergence is the positive root of $`t^m+t^k=1`$. Thus $`\limsup n^{-1}\log a_n`$ equals minus its logarithm, a lower bound for entropy. For each stated bound $`h`$, the verifier checks $`e^{-mh}+e^{-kh}>1`$ by lower Taylor sums through degree 13. For Case 204 both lengths are even, so all these periodic points lift to periodic points on the sphere at the claimed times.

**Location matters.** The [first two twist traps](../results/shape_search_20261121/maps/README.md) and [the other two](../results/shape_search_20261121/extension/maps/README.md) use a return box $`T`$ with $`F^q(T)\subset\mathrm{int}\,T`$. Each of our two blocks contains at least one full frame inside $`T`$. Every constructed full orbit visits the box arbitrarily far in the past. Taking earlier visits in a fixed residue class modulo $`q`$ puts the present state in one of the first $`q`$ images of $`\bigcap_{j\ge0} F^{qj}(T)`$. Each component therefore contains infinitely many periodic points, since the map cycles the components. For the two empirical FastICA cases every frame is checked inside the new trapping region below.

## A regular domain for Gaussian FastICA

Take the actual stored rows $`a`$ as exact dyadics, without rewhitening. Every stored starting vector $`v`$ represents the unit direction $`v/\|v\|`$. Write $`g(t)=t\exp(-t^2/2)`$ and $`h(w)=\sum_a(a g(a^T w)-w g'(a^T w))`$ for unit $`w`$. The update normalizes $`h`$. The sample count factor cancels. In Case 204 the pivot is coordinate three, in Case 351 coordinate one, numbered from one. Move the pivot last, keeping the others in order. With $`v=(x,1)`$, put $`t=a^Tv`$, $`s=v^Tv`$, $`r=t^2/s`$. The following homogeneous expression avoids square roots.

```math
H(v)=\sqrt{s}\,h(v/\sqrt{s})
     =\sum_a e^{-r/2}\big(at+(r-1)v\big),\qquad
P(x)=H_{1:3}(v)/H_4(v).
```

Both antipodal points have the same chart coordinates. A negative last component switches sheets. The checker verifies the sign throughout each trap. All finite prefixes used for entry have nonzero denominators. No global definition across unrelated zeros of $`h`$ is required.

| Case | Grid side | Closed cubes | Sign of $`H_4`$ | Lower bound on $`\lvert H_4\rvert`$ |
| --- | --- | ---: | --- | ---: |
| 204 | 1/256 | 1,406,642 | negative | 2.23 |
| 351 | 1/2048 | 1,693,920 | positive | 1.26 |

The [grid verifier](../research/closures/gauss_grid.cpp) starts from the interval enclosure of step 19 of the original orbit. It adds all closed grid cubes meeting a strictly enlarged box image and iterates until the queue is exhausted. Each image lies in the interior of the final union $`U`$, including at grid planes. Connectivity is checked with face, edge and corner contacts. The nested sets $`P^n(U)`$ are connected compacta. The intersection is connected, invariant with equality and uniformly attracting by the [compactness argument](attraction-extensions.md). Each point in the intersection has both signed lifts in the two-sheet construction. This follows by lifting each backward step using the common sign. The compact sheets are disjoint. The same argument on a single sheet applies to Case 351. Entry into the closed trap implies interior entry one step later and persists on a neighborhood by continuity.

### Image error bound

Let $`N`$ be the row count. The checker verifies $`\max\|a\|<3.5`$ and $`\|\sum aa^T\|_2<1.001N`$ by absolute row sums. For unit $`u`$ put $`b=a^Tu`$. Then $`\sum b^2<1.001N`$ and $`\sum|b|<1.001N`$. The bounds on $`|g|,|g'|,|g''|,|g'''|`$ are respectively $`1,1,2,3`$. For instance differentiate the characteristic function of a standard normal, using its absolute moments of orders one through four.

For a fixed unit test direction, Cauchy–Schwarz and these bounds give $`\|h\|\le2.001N`$, $`\|Dh\|\le4.004N`$. For the second derivative on a unit vector twice, the three terms are sums of $`a g''b^2`$, $`-2u g''b`$ and $`-w g'''b^2`$, hence the norm is at most $`14.014N`$. Write $`w=v/\|v\|`$ and $`p=u-(u^Tw)w`$. Homogeneity cancels the mixed radial derivative terms, giving

```math
 D^2H(v)[u,u]=
 \frac{D^2h(w)[p,p]+(h(w)-Dh(w)w)\|p\|^2}{\|v\|}.
```

On the chart $`\|v\|\ge1`$, so $`21N`$ is an upper bound. With cube half-side $`b_0`$, the first-order vector remainder has norm at most $`32Nb_0^2`$. The checker subtracts the full linear and remainder bounds from the center pivot magnitude. For row $`i`$ it bounds the difference $`H_i-z_iH_4`$ using the common derivative before division, where $`z=P(x_\mathrm{center})`$. The numerator remainder is bounded by $`(1+|z_i|)32Nb_0^2`$.

The grid uses adjacent binary64 endpoints for every rounded arithmetic operation on intervals. Integer grid centers times the dyadic grid scale are exact. Exponentials use degree ten for $`\exp(-r/128)`$ with a radius $`2^{-57}`$ for the omitted terms, then six squarings. The checked argument magnitude is at most $`1/8`$, and $`(1/8)^{11}/11!<2^{-57}`$. Use IEEE binary64 with gradual underflow, round to nearest, and no fast math or fused contraction.

## Outcomes of the other starts

The [additional inputs](../results/fastica/basin-01/starts.json) are 64 fixed directions per data set. For the continued exact map, the [basin check](../research/closures/gauss_basins.py) certifies the following outcomes.

| Case | In the chart trap at step 100, counting both signs | Positive-pivot fixed sink | Negative-pivot fixed sink | Antipodal two-cycle |
| --- | ---: | ---: | ---: | ---: |
| 204 | 64 | — | — | — |
| 351 | 10 | 11 | 6 | 37 |

In Case 351 each sink certificate uses a small affine box $`C+A[-b,b]^3`$ around an approximate fixed direction in a pivot chart. The verifier bounds the center displacement plus the derivative row sums in that frame, proving strict inclusion and contraction. The pivot sign of the image distinguishes a fixed direction from an exchanged antipodal pair. The fixed sinks have third-to-first coordinate ratio above one half, the trap below one half. The two-cycle has absolute first-to-fourth ratio below one half, impossible in either chart trap where the reciprocal has magnitude at most two.

For each regular start the initial hundred steps are enclosed by Arb. Subsequent intervals are recentered at every step. Given a center $`c`$ and an error box $`E`$ in the basis $`A`$, the next error in the same basis around a numerical center $`c'`$ lies in

```math
 A^{-1}(P(c)-c') + A^{-1} DP(c+AE) A E .
```

The checker verifies $`0\in E`$ at every step, so the entire mean-value segment stays in the evaluation box. It encloses all denominators and verifies entry. The bound of 7,000 further steps is a verification budget. The conclusion about convergence follows from the invariant contracting box, and holds for all subsequent time. The trap entries alone give no assertion about individual asymptotic tangent growth.

## Reproduction

From the repository root with Python 3.12, python-flint 0.9 and a C++20 compiler, run

```sh
python research/closures/return_blocks.py
```

The [verifier](../research/closures/return_blocks.py) rebuilds the two grids in memory and checks all six word constructions. With `--words-only` it skips the grids and extra starts, so the FastICA location claim requires the full run. Use `--case 351` or another identifier to check one row. The archived twist box proofs are independent prerequisites for the component counts.
