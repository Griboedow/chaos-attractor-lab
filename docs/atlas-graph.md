# Two attracting tori can agree on every orbit of a grid

Take any integer grid size $`M\ge 1`$. There are two analytic maps which give
**exactly the same trajectory for every start over that grid, for all time**.
One has a smooth attracting torus. The other's attracting torus has box
dimension strictly greater than two. Both have mixing dynamics and the same
period counts. The example explains why even exact orbit data can miss the
geometry of an attractor.

[All cases](atlas.md#rough-tori) · [Parameters and checker](../research/atlas/graph.py) · [Interactive view](https://griboedow.github.io/research/chaos-attractor-lab/?case=graph-04#explore)

## A map in three coordinates

Write $`x=(u,v)\in\mathbb T^2=\mathbb R^2/\mathbb Z^2`$. Let $`t\ge 3`$ be an
integer. The automorphism and its larger eigenvalue are

```math
A(u,v)=(v,tv-u)\pmod 1,\qquad L=\frac{t+\sqrt{t^2-4}}2.
```

Choose a real trigonometric polynomial $`P`$ bounded in absolute value by 1,
$`0<e<1`$, $`L^{-1}<r<1`$ and $`s\in[0,1]`$. Set $`C=(1-e)P`$.
The state consists of two angles and a height.

```math
x'=Ax,\qquad z'=C(x')+r(z-C(x))+se(1-r)\sin(2\pi M u').
```

The exact parameters in the [registry](../records/atlas.json) use $`M=s=1`$.
The integer fields `r` and `e` are percentages. The checker requires $`0\le c\le 10`$ and $`p\ge 1`$. With $`X=2\pi u`$ and
$`Y=2\pi v`$, the profile is

```math
P=2\left(\frac{1+\cos(aX+bY)}{2}\right)^p
\frac{10+c\cos(dX+hY+f\pi/6)}{10+c}-1.
```

Both factors before rescaling are in $`[0,1]`$. The display embeds the state
as $`((2.1+R\cos Y)\cos X,(2.1+R\cos Y)\sin X,R\sin Y)`$, with
$`R=1+0.9z`$. On the block below, $`|z|\le 1.05`$, so the minor radius
is at least $`11/200`$ and the distance from the axis is at least $`31/200`$.
The angles and height can be recovered uniquely. This smooth embedding is
bi-Lipschitz on the compact block, by its nonsingular differential locally
and compactness away from the diagonal. It preserves box dimension.

## Which set attracts?

The block $`|z-C(x)|\le e+1/20`$ maps strictly inside itself, with a height
margin at least $`(1-r)/20`$. There is a uniformly convergent graph

```math
G(x)=C(x)+se(1-r)\sum_{j=0}^{\infty}r^j
\sin\!\left(2\pi M(A^{-j}x)_1\right).
```

Substitution gives $`z'-G(Ax)=r(z-G(x))`$. Thus distance in the height
coordinate decreases geometrically, uniformly on bounded sets. The graph
maps onto itself because the base is invertible. Every point in all forward
images of the block has height error at most $`(2e+1/20)r^n`$ for **every**
$`n`$. Hence the graph is precisely their intersection. The basin in the
original cylinder is the entire cylinder.

Projection to the base conjugates the graph map to $`A`$. Rational grids are
finite and permuted, so periodic points are dense. There are exactly
$`|\det(A^n-I)|=L^n+L^{-n}-2`$ fixed points of the nth iterate, by the
index of the corresponding integer lattice. Characters of the torus mix
under Haar measure because every nonzero integer frequency escapes to
infinity under powers of the transpose (the stable line has irrational
slope). Approximation by trigonometric polynomials gives mixing for continuous
observables. Every open set has positive Haar measure, giving topological
mixing. Almost every base orbit visits every element of a countable open
basis infinitely often. Consequently almost every initial state has the
entire graph as its limit set.

For entropy, use small Bowen balls, where distances must stay below a fixed
$`\delta`$ for the first $`n`$ iterates. Choose
$`(1+\lVert A\rVert)\delta<1`$ so shortest lifts of successive differences
cannot differ from the linear recurrence by a nonzero lattice vector.
In eigen-coordinates a ball then has widths comparable to
$`\delta`$ and $`\delta L^{1-n}`$, with constants independent of $`n`$.
The lower inclusion follows by taking a sufficiently small rectangle of
those widths and the upper by testing times zero and $`n-1`$. Packing and
covering with Haar measure give entropy $`\log L`$. The 24 selected maps
therefore have pairwise distinct dynamics even though their attractors are
all topological tori.

## Exact box dimension

For $`s>0`$ write $`\alpha=-\log r/\log L\in(0,1)`$. The frequencies
$`k_j=M(A^{-j})^{\mathsf T}(1,0)^{\mathsf T}`$ satisfy
$`|k_j|\asymp L^j`$ by diagonalization and irrational eigendirections.
No two are equal up to sign since no positive power has eigenvalue
$`\pm1`$. Outside the finite spectrum of $`C`$ we have

```math
|\widehat G(k_j)|=\tfrac12 se(1-r)r^j.
```

At displacement $`\delta`$, each term changes by at most a constant times
$`r^j\min(1,L^j\delta)`$. Split the sum where $`L^j\delta`$ passes 1.
The two geometric series give a bound of order $`\delta^\alpha`$.
A grid of squares of side comparable to $`\delta`$ therefore requires at
most $`O(\delta^{-3+\alpha})`$ cubes for the graph.

For the matching lower bound let $`w_j=k_j/(2|k_j|^2)`$,
$`\delta_j=|w_j|`$. Translation by $`w_j`$ reverses the sign of that Fourier
mode. The integral of the absolute change is at least the magnitude of
the corresponding Fourier coefficient, hence

```math
\int |G(x+w_j)-G(x)|\,dx\ \ge\ se(1-r)r^j
\ \asymp\ \delta_j^\alpha .
```

For clarity, let $`N`$ cubes of side $`\delta_j`$ cover the graph.
Over the segment from $`x`$ to $`x+w_j`$ the graph is continuous, so its
height change is at most $`\delta_j`$ times the number of cubes whose
base meets that segment. Each cube can contribute for starting positions
of area at most $`9\delta_j^2`$ on the torus. Integration gives an upper
bound $`9N\delta_j^3`$ on the same integral. Thus
$`N\gtrsim\delta_j^{-3+\alpha}`$ and the lower bound extends to every
small scale by bounded ratios of consecutive scales and monotonicity.
The resulting dimension is

```math
\dim_{\mathrm B}\mathrm{graph}G=3+\frac{\log r}{\log L}.
```

This argument concerns box dimension. It leaves Hausdorff dimension open.
The general study of attracting fractal tori goes back to
[Kaplan, Mallet-Paret and Yorke](https://www.cambridge.org/core/journals/ergodic-theory-and-dynamical-systems/article/lyapunov-dimension-of-a-nowhere-differentiable-attracting-torus/97D75CD2E163BEF02B0E4A1F59D22FB5).
Here the single escaping frequency gives a direct check for every listed
choice. For background on toral dynamics see
[Periodic orbits of toral endomorphisms](https://web.maths.unsw.edu.au/~jagr/BRW08.pdf).

## The invisible ripple

Set $`s=0`$ and $`s=1`$ in two copies with the **same** $`M`$. On the
$`M`$-grid the sine term vanishes forever since $`A`$ permutes this grid.
Even the inverse iterates stay in the grid, so the two graphs themselves
agree there. One is smooth with box dimension 2 and the other has the
dimension above. Taking a common denominator works for any finite list of
rational base starts. The counterpart can be arbitrarily close in uniform
norm by taking $`s>0`$ arbitrarily small. For a finite number of derivatives,
one can also choose $`s`$ after fixing $`M`$ to make the two maps close in
that norm.

The viewer uses frequency **one** and a different base denominator
1,000,000,007. The counterexample would use the denominator itself as
frequency. The plot is a finite rational orbit, so the almost-everywhere
conclusion does not apply to this particular seed.

## Reproduction

The search tests eight profiles at each trace 3 through 26. The retained
trial per trace was chosen visually. `certificate` checks the positive
quantity $`tr-r^2-1`$ by rational arithmetic, equivalent to $`r>L^{-1}`$
when $`0<r<1`$. It also checks the profile hypotheses. The sampler starts
the phase numerators at (161803399, 141421357) and $`z=C(x)`$, updates
phases by integer modular arithmetic, and discards 64 steps. No floating
point estimate enters the dimension argument.

```sh
python research/atlas/check.py
```

## What the finite sample resolves

The retained phases visit every square of a $`99\times99`$ partition by 120,000 samples and every square of a $`171\times171`$ partition by 400,000 samples. The check uses integer numerators, the stated seed and all 24 traces. All eight profiles at a given trace share this phase sequence.

To translate coverage to a bound on the graph, measure distance in **phase and residual height** $`(u,v,z-C(x))`$, taking the largest of the two circular phase distances in turns and the absolute residual difference. This separates uncertainty in the rough signal from changes in the smooth profile. The result is a bound for the exact recurrence, before floating-point evaluation, embedding and rendering.

| Samples after burn-in | Squares per axis | Latest first complete prefix | Hausdorff distance at most |
|---:|---:|---:|---:|
| 120,000 | 99 | 111,724 | 0.174493 |
| 400,000 | 171 | 391,626 | 0.144328 |

These conservative upper bounds hold for all 192 trials. A fine grid in the base still leaves considerable uncertainty in residual height.

**Derivation.** For a graph point, take a sampled phase in the same square of the $`g\times g`$ partition. The two phase differences have lifts bounded by $`1/g`$. With $`M=s=1`$, the change in the $`j`$th sine term is at most

```math
\min\!\left(2,\frac{2\pi}{g}(|a_j|+|b_j|)\right),
\qquad(a_0,b_0)=(1,0),\quad
(a_{j+1},b_{j+1})=(ta_j+b_j,-a_j).
```

Indeed $`(a_j,b_j)`$ is the first row of $`A^{-j}`$. Replace $`2\pi`$ by the rational upper bound $`44/7`$. Let $`J`$ be the first index at which this linear estimate reaches two. Use the universal bound two for all later terms. The finite trajectory starts at zero residual. The first retained state comes after 65 updates, so the omitted initial residual contributes at most $`er^{65}`$ there and less thereafter. Summing gives a pointwise residual error bound

```math
E=e\left(r^{65}+(1-r)\sum_{j=0}^{J-1}r^j
\frac{44(|a_j|+|b_j|)}{7g}+2r^J\right).
```

Conversely, each sampled state has a graph point at precisely its phase with error at most $`er^{65}`$. The Hausdorff distance in the specified metric is therefore at most $`\max(1/g,E)`$. To replay the phase coverage and rational bounds by trace, run

```sh
python research/atlas/graph.py --nets
```

The last two columns give bounds rounded up in millionths for the selected profile and the worst of all eight profiles.
