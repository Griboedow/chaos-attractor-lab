# The same orbit statistics can hide infinitely many holes

[All cases](atlas.md) · [Compare the first pair](https://griboedow.github.io/research/chaos-attractor-lab/?case=lace-01#explore) · [Exact checker](../research/atlas/lace.py) · [Digit lists](../records/atlas.json)

The two systems in each pair have the same entropy, Hausdorff dimension, uniform contraction bound and count of periodic points at every period. They are also isomorphic as measure-preserving systems for their physical measures. Yet the first attractor in each pair **contracts continuously to a point**. The second has **infinitely many independent classes in second homology**. Both are topologically mixing.

There is also an [infinite family](#one-cube-is-enough) for which the two trajectories from **every common initial state** stay arbitrarily close for all time. One can change the topology by moving a single cube one lattice step.

## The map and its central section

Choose an odd mesh $`m=2r+1`$. Pick $`k`$ distinct ordered digits $`D_i`$ in $`\{0,\ldots,m-1\}^3`$. A digit labels a first-level subcube of the unit cube. In the table, a case number identifies the full ordered list, stored as `params.digits`.

Use phase space $`[0,1]\times\mathbb R^3`$ with coordinates $`(t,Y)`$. On lap $`i=0,\ldots,k-1`$, where $`i\le kt\le i+1`$, put

```math
T(t)=\begin{cases}
kt-i & i\text{ even},\\
i+1-kt & i\text{ odd},
\end{cases}
\qquad h(t)=\big(4t(1-t)\big)^{1/4}.
```

```math
F(t,Y)=\left(T(t),\ \frac{h(T(t))}{m h(t)}Y+
                         \frac{h(T(t))}{m}D_i\right).
```

The ratio $`h(T(t))/h(t)`$ at either endpoint is defined as $`k^{1/4}`$, its one-sided limit. At an interior lap boundary both formulas send the spatial coordinate to zero. This defines a continuous map, including the two endpoint fibers.

Write $`f_i(z)=(D_i+z)/m`$. The section $`K`$ consists of the sums

```math
K=\left\{\sum_{j=1}^{\infty}m^{-j}D_{a_j}:0\le a_j\lt k\right\},
\qquad A=\{(t,h(t)z):0\le t\le1,\ z\in K\}.
```

The image shows $`K`$, the exact $`t=1/2`$ section of the four-dimensional attractor $`A`$. Each interior slice is a scaled copy. The two end slices collapse to separate points. Thus $`A`$ is homeomorphic to the unreduced suspension of $`K`$, by the continuous bijection from that compact quotient. Suspension here describes the space, not a flow.

## Why this exact set attracts

The digit series is uniformly convergent on the compact sequence space, so $`K`$ is compact and $`K=\bigcup_i f_i(K)`$. Substitution shows

```math
F(t,h(t)z)=(T(t),h(T(t)) f_i(z)).
```

Each lap covers the base, and the set equation supplies a predecessor in the matching lap. This gives $`F(A)=A`$ including the tips. On the first lap, the fourth power of the ratio is $`k(1-kt)/(1-t)\le k`$. The last follows by reflection. Between these laps $`t(1-t)\ge (1-1/k)/k`$ and $`T(t)(1-T(t))\le1/4`$. Thus two trajectories with the same initial phase satisfy

```math
\lVert Y_n-\widetilde Y_n\rVert_\infty\le
\rho^n\lVert Y_0-\widetilde Y_0\rVert_\infty,\qquad
\rho=\frac{k^{1/4}}{m}<1.
```

Compare with any point of $`A`$ at the same phase. Every bounded set approaches $`A`$ uniformly, from the entire phase space. For a strict trapping block, the distance $`\delta(t,Y)`$ from $`Y`$ to $`h(t)K`$ is continuous and satisfies $`\delta\circ F\le\rho\delta`$. Any positive sublevel $`\delta\le c`$ maps into its relative interior and the intersection of its forward images is exactly $`A`$. This also proves stability. For the listed cases the simpler block $`\lVert Y\rVert_\infty\le2`$ works since $`2\rho+(m-1)/m<2`$.

## Dynamics on the attractor

Take a two-sided word on the $`k`$ digits. Its future from index zero determines the phase by nested inverse laps of $`T`$, of lengths $`k^{-n}`$. Read the past from index $`-1`$ backwards for the sum defining $`z`$. The two parts can be chosen independently, giving a continuous surjection onto $`A`$. The substitution formula intertwines the shift and $`F`$. Even ambiguous lap choices give the same forward image at the join.

Finite words can be placed at every sufficiently large separation and repeated periodically. Passing to the factor gives topological mixing and dense periodic points. The shift has entropy $`\log k`$ by counting words. Conversely $`T^j`$ has $`k^j`$ full laps. Keep every other lap so that distinct retained intervals are a positive distance apart. Every finite word in these laps is realized, giving entropy at least $`j^{-1}\log\lceil k^j/2\rceil`$ for $`T`$ and hence for $`F|_A`$. Taking $`j`$ to infinity gives equality with the shift bound.

Each lap of $`T^n`$ contains one fixed point, with no shared interior endpoint fixed since its image is zero or one. Each such phase has precisely one fixed lift under $`F^n`$ by fiber contraction and compact forward invariance. Consequently

```math
h_{\mathrm{top}}(F|_A)=\log k,\qquad
\#\mathrm{Fix}(F^n|_A)=k^n.
```

These counts include shorter periods. Subtract the counts of points of smaller least period dividing $`n`$ to obtain exact-period counts.

Lebesgue-almost every phase has each finite word with frequency $`k^{-\ell}`$ for words of length $`\ell`$. Indeed each cylinder of length $`n`$ has length $`k^{-n}`$, giving independent uniform digits up to null endpoints. Apply the strong law on each residue class modulo $`\ell`$ and intersect the countably many full-measure events. Any choice of past then gives the same limiting frequencies for two-sided cylinders. Uniform approximation by functions of finitely many digits gives convergence of time averages for continuous observables to the pushforward of the uniform product measure. That measure has full support. Fiber contraction carries both the averages and the entire limit set $`A`$ to **every** initial $`Y`$ at such a phase.

## Dimension

Let $`s=\log k/\log m`$. The $`k^n`$ address cubes of side $`m^{-n}`$ cover $`K`$. With independent uniform address digits each word has probability $`k^{-n}`$. A ball of radius between $`m^{-(n+1)}`$ and $`m^{-n}`$ meets at most $`4^3`$ level-$`n`$ grid cubes. Thus its mass is bounded by a constant times the radius to the power $`s`$. Summing this bound over covers and using the cube covers in reverse gives $`\dim_{\mathrm H}K=s`$.

On a nondegenerate closed interval inside $`(0,1)`$ the parameterization $`(t,z)\mapsto(t,h(t)z)`$ and its inverse are Lipschitz. Multiplying the address measure by interval length and subdividing that interval at the grid scale give lower and upper dimension bounds of $`1+s`$ there. Countably many such strips and two points exhaust $`A`$. Hence

```math
\dim_{\mathrm H}A=1+\frac{\log k}{\log m}.
```

## From digit adjacency to exact topology

The verifier imposes two additional tests.

1. The only occupied boundary cubes are the six axial terminals. In coordinates centered by subtracting $`(r,r,r)`$, they are precisely $`\pm r e_j`$.
2. The graph joining occupied face neighbors is connected.

Each outer face of the unit cube meets $`K`$ in exactly its center. For example, an address with first coordinate zero uses only the unique digit with first coordinate zero at every level. The other coordinates then both equal $`r/(m-1)=1/2`$. Consequently two first-level copies of $`K`$ meet exactly at the center of a shared face for adjacent digits, and nowhere else. Edge and corner touches of the enclosing cubes produce no contact in the limit.

**What the physical measures see.** A past address can be ambiguous only at a contact of some finite level. There are countably many such points, of zero mass by the ball estimate. Future ambiguities at lap endpoints and their preimages also have measure zero, as do the tips. Discard these exceptions at every shift of the coding word. On the resulting invariant set of full product measure one can recover every digit measurably from the phase laps and nested closed spatial cells. This identifies each system, modulo null sets, with the two-sided uniform Bernoulli shift on $`k`$ symbols. Within each pair, the branch counts agree. This identifies the measured dynamics without asserting equality of the distributions of the Cartesian coordinates.

At level $`n`$ use one vertex per copy of $`K`$ and one edge per contact. Refinement replaces each vertex by a new copy of the first graph and retains exactly one edge per old contact, since each terminal lies in exactly one child. Write $`b=E-k+1`$ for the first graph's cycle rank. The graphs stay connected with

```math
b_n=b(1+k+\cdots+k^{n-1}).
```

At each level the connected union of enclosing closed cubes contains $`K`$, and the nested intersection equals $`K`$ by shrinking diameters. Thus $`K`$ and all its copies are connected.

They are also path connected. Between any two points in a copy, choose a chain of children joining their locations and use the contacts as intermediate points. Subdivide a time interval into equal parts for the successive children, repeating the sole child if necessary to give at least two parts. Repeat inside each child with its prescribed endpoints. Piecewise linear interpolation stays inside the corresponding enclosing cubes. All later refinements stay in the same cubes, whose diameters tend uniformly to zero. The uniform limit is a path in the copy.

### Tree case

Suppose $`b=0`$, so every level graph is a tree. Here is a direct contraction, avoiding any assumption about the lengths of paths.

Fix a root $`x\in K`$. For $`y\in K`$, choose nested cells containing each endpoint. At every level take the union of cells on the unique tree path between those choices. The unions are compact, connected and nested, since collapsing the child trees recovers the parent path. Their intersection $`L(y)`$ is the **smallest connected compact set** containing $`x,y`$. Indeed the cells meeting any connected compact set containing both form a connected subgraph containing that path. Every point on the path is therefore within one cell diameter of the set. Taking the limit proves minimality and independence of choices.

The map $`y\mapsto L(y)`$ is Hausdorff-continuous. At any fixed level, all sufficiently close $`y'`$ lie in a cell also containing $`y`$, by finiteness and closedness. Adjoining this one cell to either minimal set contains the other by minimality.

For $`u,v\in L(y)`$ distinct, the sets $`L(u),L(v)`$ are strictly ordered by inclusion. At sufficiently fine levels their chosen cells on the path are disjoint. Along an infinite subsequence one comes first, say the cell for $`u`$. Then every connected compact set joining $`x`$ to $`v`$ passes within a cell diameter of $`u`$, hence contains $`u`$. In the other direction the truncated path up to the cell for $`u`$ excludes $`v`$ at a sufficiently fine such level. Indeed all cells containing $`v`$ are equal or adjacent to its chosen cell, and the two locations are separated by more than two cell diameters. This proves strictness.

Take a dense sequence $`p_j`$ in $`K`$ indexed from one. The function

```math
w(C)=-\sum_{j=1}^{\infty}2^{-j}\mathrm{dist}(p_j,C)
```

is continuous on nonempty compact sets and strictly increases under proper inclusion by density. Therefore $`u\mapsto w(L(u))`$ maps $`L(y)`$ continuously and bijectively onto the interval from $`w(\{x\})`$ to $`w(L(y))`$, by connectedness and the strict order. Move to the unique point a fraction $`t`$ along this interval. This depends continuously on $`(y,t)`$ since any convergent subsequence of outputs must lie in the limiting $`L(y)`$ with the prescribed value, and $`K`$ is compact. This contracts $`K`$ to $`x`$ by running $`t`$ from one to zero. Applying the contraction on every slice of $`A`$ leaves an interval, which also contracts.

### Cyclic case

Suppose $`b>0`$. At level $`n`$ choose a spanning tree and the $`b_n`$ fundamental cycles, one per non-tree edge. Realize each as a loop in $`K`$ by joining the successive contacts inside each cell along paths as above.

For each non-tree edge, select one incident cell. Define a continuous function on that cell equal to one at the chosen contact and zero at all its other contacts, for example by a small distance bump. Exponentiate by $`u\mapsto e^{2\pi i u}`$ and extend by one on the remaining cells. This gives a continuous circle map. Its degree along its own fundamental loop is one after orientation, because the path in the selected cell has endpoint values zero and one. Its degree along every other fundamental loop is zero, since neither endpoint in that cell uses the chosen contact. Thus the loops represent $`b_n`$ independent integral homology classes in $`K`$.

The two open cones obtained by omitting opposite tips of $`A`$ are contractible. Their intersection retracts onto $`K`$. The Mayer–Vietoris sequence gives $`H_2(A;\mathbb Z)\cong H_1(K;\mathbb Z)`$. Since $`b_n`$ grows without bound, the second homology of $`A`$ has infinite rank. In particular no cyclic example is homeomorphic to any tree example.

## One cube is enough

For **any odd** $`m\ge7`$, take all three coordinate axes in the centered grid. These $`3m-2`$ cells form a tree. Keep the same order in two maps and append one final cell in each.

- $`(2,1,0)`$ has one neighbor on the axes. The graph remains a tree.
- $`(1,1,0)`$ has two neighbors on the axes. The graph gains one cycle.

Both obey the boundary test. Their common branch count is $`k=3m-1`$. The maps share the phase orbit. Starting at identical states they satisfy, in max norm,

```math
\lVert Y_n-\widetilde Y_n\rVert_\infty
\le\frac{h(t_n)}{m-1}\le\frac1{m-1}
\quad\text{for every }n\ge0.
```

Indeed the digits differ by at most one. At an interior phase the preceding bound propagates by $`((m-1)^{-1}+1)/m=(m-1)^{-1}`$. At the endpoints both spatial coordinates already agree by induction. Matching digit sequences in the two series gives the same Hausdorff distance bound for the attractors. This proves the claimed all-time closeness at arbitrarily small tolerance, with different topology.

## Selected cases

| Cases | Tree section | Cyclic section | Mesh | Branches | Cyclic rank at level 1 | Dimension of each attractor |
|---|---|---|---:|---:|---:|---:|
| 01 and 02 | Split frame | Box kite | 9 | 43 | 3 | 2.711 |
| 03 and 04 | Broken crown | Ice crystal | 7 | 28 | 6 | 2.712 |
| 05 and 06 | Hinged window | Rising steps | 11 | 55 | 1 | 2.671 |
| 07 and 08 | Coral shelf | Embroidered ring | 7 | 30 | 3 | 2.747 |
| 09 and 10 | Forked lightning | Trident | 9 | 40 | 1 | 2.678 |
| 11 and 12 | Six hooks | Crossed pennants | 11 | 53 | 2 | 2.655 |
| 13 and 14 | Tuning forks | Stacked bows | 11 | 51 | 2 | 2.639 |
| 15 and 16 | Double gate | Staircase | 13 | 59 | 1 | 2.589 |
| 17 and 18 | Open lantern | Bat wings | 13 | 69 | 2 | 2.650 |
| 19 and 20 | Side door | Double triangle | 15 | 81 | 2 | 2.622 |
| 21 and 22 | Three vanes | Six elbows | 15 | 79 | 12 | 2.613 |
| 23 and 24 | Torn envelope | Braided trident | 15 | 91 | 6 | 2.665 |

The dimension column rounds **down** to three decimal places by integer powers. Distinct rows lie in disjoint intervals of width 0.001. Within a row the homology test separates the two sets. The 24 attractors are therefore pairwise inequivalent under bi-Lipschitz maps. The dimension argument alone does not distinguish homeomorphism types between rows.

## Reproduction

Run from the [project root](../README.md).

```sh
python research/atlas/lace.py
python research/atlas/lace.py --search
```

The first command reconstructs each selected case and verifies all integer tests. The second repeats **3,000 trials**, numbered 0 through 599 at each of five meshes. Each trial joins the axial terminals by paths of least integer cost and copies each path under a selected grid symmetry. The path costs vary with radius and seeded random weights. Matching mesh and branch count across the two topological outcomes yielded **6,589 pairs of trial IDs** before visual selection. Different trials can yield identical digits. This count measures search results before deduplication.

The checker computes the edge count by visiting occupied neighbors. It independently counts shared face centers at level two and checks $`b_2=(k+1)b`$ for all selected cases. It bounds $`\rho`$ above by $`u/1000`$ using $`(mu)^4>10^{12}k`$ and checks the dimension by bracketing $`k^{1000}`$ between consecutive powers of $`m`$. The analytic arguments above convert these finite tests into statements about the limit. The function `close_pair(m)` generates the one-cube construction for any admissible mesh.

## How much of the section does the sample cover?

For plotting, `points` starts at the origin and iterates $`f_i`$ using a 32-bit linear congruential generator with seed `0x9e3779b9`, multiplier 1664525 and increment 1013904223. The next unsigned state $`x`$ selects $`i=\lfloor kx/2^{32}\rfloor`$. Discard the first 32 samples. This samples addresses of the section. The points are not consecutive states of the four-dimensional system.

The checker records every ordered pair of consecutive retained indices, latest index first. This order matters because the last map supplies the outermost digit. Cases 01 and 02 cover all $`43^2`$ pairs within 14,537 retained samples. The largest required prefix is **84,754** for the selected 24 and **187,763** over all 1,567 distinct digit lists. The `--search` option replays the latter test. The 190,000-point viewer and the 400,000-point static sample both clear the bound.

Every point of $`K`$ has a two-digit prefix. In exact arithmetic a sample with that prefix belongs to the same closed cube, of max-norm diameter $`m^{-2}`$. In the other direction, the entire finite word of any retained sample has a continuation in $`K`$, putting it within $`m^{-32}`$ of the section. Thus the Hausdorff distance in the original three coordinates satisfies

```math
d_{\mathrm H,\infty}(\mathrm{sample},K)\le m^{-2}.
```

With IEEE binary64 round-to-nearest addition and division, add at most $`2^{-51}`$ to this bound. Indeed each computed coordinate stays in $`[0,1]`$ by monotonicity of rounding. Adding a digit incurs error at most $`2^{-50}`$ since $`m\le15`$, then division by $`m\ge7`$ contributes at most $`2^{-54}`$. Thus absolute error evolves by $`e'\le e/7+2^{-52}`$ from zero. The address decisions use the exact low 32 bits and the product $`kx<2^{53}`$. These estimates precede camera projection, rasterization and any thumbnail subsampling. They certify spatial coverage without assuming statistically independent draws.
