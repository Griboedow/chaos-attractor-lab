# Chaotic dendrites with identical scalar observations

A single linear observation can hide the entire branching pattern of a planar attractor. For each binary sequence $`b`$, construct a continuous map $`F_b`$ of the plane with a globally attracting dendrite $`A_b`$. All the maps satisfy

```math
S(F_b^n p)=T^n(S p),\qquad S(x,y)=x+y
```

for the **same** interval dynamics, every common initial point $`p`$ and every time $`n\ge 0`$. Nevertheless $`A_b`$ and $`A_c`$ are homeomorphic only if $`b=c`$. The sequence records whether cutting at each successive junction leaves three or four components.

**Theorem.** Fix any member of this family and any $`\varepsilon>0`$. There is a subfamily containing that member, indexed injectively by all binary sequences, such that

- Every pair of maps has identical scalar observations. Starting at the same point anywhere in the plane, their full trajectories remain within $`\varepsilon`$ of one another at every forward time.
- Each attractor is connected, locally connected and contains no simple closed curve. There are infinitely many branch points. Distinct members have nonhomeomorphic attractors.
- Every nonempty relatively open subset eventually covers the entire attractor at every subsequent step. Periodic points are dense. For each $`n\ge 1`$,

```math
h_{\mathrm{top}}(F_b|_{A_b})=\log 4,\qquad
\#\mathrm{Fix}(F_b^n)=4^n-3^n+1.
```

- A common dense $`G_\delta`$ set of phases in $`[0,1]`$ works for all the maps simultaneously. Every trajectory over such a phase visits every neighborhood meeting its attractor arbitrarily late. For every pair, the accumulation values of their simultaneous distances fill exactly the interval from zero to the Hausdorff distance between their attractors.

The [Lean theorem](../research/frontier/formal/CombTheorem.lean) is `Comb.Tree.continuum`. It uses the maximum metric on the plane. The full family has an additional exact [Fibonacci covering law](#the-geometry-of-the-family). The construction uses countably many affine pieces. No assertion about smooth or polynomial planar dynamics is needed.

## Drawing the path

Set $`I=[0,1]`$, $`r_j=2^{-j}`$ and $`C_j=[r_{j+1},r_j]`$. Replace each bit of $`b`$ by a block of letters, in order.

| Bit | Junction order | Block |
|---|---:|---|
| 0 | 3 | U |
| 1 | 4 | UD |

Number the resulting letters starting at zero. The first is always U. Define a path $`P_b:\mathbb R\to\mathbb R^2`$ by zero outside $`I`$ and at zero. On $`C_0`$ use $`P_b(s)=(2-2s,0)`$. On $`C_{k+1}=[a/2,a]`$ with $`a=r_{k+1}`$, read letter $`k`$. Travel linearly between successive vertices, taking one third of the parameter interval for each segment.

```math
\begin{aligned}
\mathrm U:\quad &(a,0)\to(a,a)\to(a,0)\to(2a,0),\\
\mathrm D:\quad &(a,0)\to(2a,0)\to(2a,-a)\to(2a,0).
\end{aligned}
```

The endpoints match. The maximum absolute coordinate on a tile is at most $`2a`$, so the path is also continuous at the accumulation point zero. Both choices give the same scalar values at the four vertices, in order $`a,2a,a,2a`$. Therefore $`T=S\circ P_b`$ is independent of every letter. On $`C_0`$ it covers $`I`$ once with slope $`-2`$. Each other cell covers its predecessor three times with slopes $`6,-6,6`$.

Let $`\ell_0=0`$, $`\ell_{j+1}=\ell_j+1+b_j`$ and $`u_j=r_{\ell_j+1}`$. Block $`j`$ starts at tile $`\ell_j`$. Its U creates an upward tooth at $`u_j`$. When present, the following D adds a downward tooth at that same abscissa. Thus the image is exactly

```math
A_b=P_b(I)
=(I\times\{0\})\ \cup\
\bigcup_{j\ge0}\{u_j\}\times[-b_j u_j/2,u_j].
```

Each tile contributes one vertical segment of length $`r_{k+1}`$. The total length of the vertical segments is one, equal to the spine length. Hence the dendrite has length two and Hausdorff dimension one.

## The update and its basin

Use the same transverse correction for every code. With $`p=(x,y)`$ let

```math
\begin{aligned}
E&=\{r_j:j\ge1\},\\
\delta(p)&=\min\{|y|,\mathrm{dist}(x,E)\},\\
F_b(p)&=P_b(S p)+\tfrac14\delta(p)(1,-1).
\end{aligned}
```

The distance to a nonempty set is 1-Lipschitz. Taking the minimum preserves this bound, so $`\delta`$ is continuous and 1-Lipschitz. It vanishes on $`A_b`$. The correction lies in the kernel of $`S`$, giving the identities

```math
S\circ F_b=T\circ S,\qquad
F_b\circ P_b=P_b\circ T.
```

Since $`T(I)=I`$, both $`S(A_b)=I`$ and $`F_b(A_b)=A_b`$. For any point of the plane the reference point $`P_b(S p)`$ is in the attractor. Its distance from $`F_b(p)`$ is $`\delta(p)/4`$. Consequently

```math
\mathrm{dist}(F_b^n p,A_b)\le 4^{-n}\mathrm{dist}(p,A_b).
```

This gives attraction uniformly on bounded sets. The common compact box $`N=[-1,2]^2`$ is strictly trapping. Every point in it is within distance two of the origin in $`A_b`$. Its image is therefore within one half of $`A_b\subset[0,1]\times[-1/4,1/2]`$ and lies in the interior of $`N`$. Invariance and exponential contraction give

```math
A_b=\bigcap_{n\ge0}F_b^n(N).
```

Any periodic point in the full plane must belong to $`A_b`$ by the same estimate.

## Why the branch orders are intrinsic

A dendrite is a compact connected locally connected metric space containing no simple closed curve. Compactness and connectedness follow from the parametrization. Every relative ball centered on the spine is connected. Each point in it can be joined vertically to the spine and along the spine to the center inside the ball. Off the spine, sufficiently small balls meet only the same vertical segment, since every positive tooth abscissa is isolated.

Any two distinct points are separated by a third. If their abscissae differ, cut the spine at a strictly intermediate abscissa. A vertical tooth there cannot bypass its joint. If the abscissae coincide, cut the vertical segment at a nonzero intermediate height. The part further out attaches only through that point. More explicitly, on the tooth at $`a`$ the continuous function

```math
(x,y)\longmapsto y\max\{a/2-|x-a|,0\}
```

is height times $`a/2`$ and vanishes on the rest of the tree. The intermediate value theorem forces every connected set joining the two heights to contain the cut. In a simple closed curve the two arcs between distinct points would both have to pass through the separating point, contradicting their disjoint interiors.

At $`(u_j,0)`$ the left and right parts of the spine with all attached teeth, the upper tooth and the optional lower tooth are precisely the components left by deletion. Each is connected and relatively open after the cut. Removing any other point leaves at most two components. This recovers the set of joints and their orders intrinsically.

For three joints, the middle one is characterized by separating the other two. Thus a homeomorphism would induce a betweenness-preserving bijection $`f`$ of the natural indices. If $`i\lt j`$ but $`f(j)\lt f(i)`$, injectivity gives a $`k>j`$ with $`f(k)>f(i)`$. This violates betweenness. An increasing bijection of the natural numbers is the identity. Preservation of the orders at the corresponding joints now gives $`b=c`$. This argument uses no preferred planar embedding.

## Exact dynamics and periodic counts

### Exactness

The inverse of the top lap is $`R(s)=1-s/2`$ on $`I`$. On a cell $`C_i=[a,2a]`$ the three other inverse choices are

```math
L_1(s)=(s+2a)/6,\qquad
L_2(s)=a-s/6,\qquad
L_3(s)=(s+4a)/6.
```

Each sends this cell into $`C_{i+1}`$. All inverse choices contract distances by at least a factor of two.

Take a relative interval neighborhood of radius $`\rho`$ inside any prescribed nonempty relatively open subset of $`I`$. The half-radius neighborhood meets some cell, even when centered at zero. If an open set meets $`C_{i+1}`$, one of the three inverse choices from $`C_i`$ has image meeting the open set. If it meets $`C_0`$, pull it back under $`R`$ and choose a cell meeting this open preimage. This last choice also handles the endpoint that maps to zero.

Continuing for $`k`$ steps gives an inverse image of some whole $`C_j`$, of diameter at most $`2^{-k}`$, meeting the half-radius neighborhood. For $`2^{-k}\lt\rho/2`$ it lies entirely in the original neighborhood. Since $`T^{j+1}(C_j)=I`$, the original neighborhood covers $`I`$ at time $`k+j+1`$ and every later time. The intermediate value theorem between preimages of zero and one in the same interval gives a periodic point there.

Pull a relatively open subset of $`A_b`$ back by $`P_b`$ and use $`F_b\circ P_b=P_b\circ T`$. This transfers exactness and density of periodic points. In particular the dynamics on every attractor are topologically mixing and transitive.

### How many periodic points?

For $`n\ge1`$, the projection $`S`$ is a bijection from $`\mathrm{Fix}(F_b^n)`$ to $`\mathrm{Fix}(T^n)`$ in $`I`$. Its inverse sends $`s`$ to $`P_b(T^{n-1}s)`$. These identities follow from the two intertwining relations and the formula for $`F_b`$ on the attractor.

A nonzero periodic point of $`T`$ avoids cell endpoints and turning points, all of which eventually reach zero. Its itinerary records the top lap R or one of the three other laps. Any length-$`n`$ word read around a periodic orbit must include R, since each step outside the top cell decreases the cell index. Conversely take any length-$`n`$ word containing R and repeat it. The cell index at each time is the distance forward to the next R, including the current position. This determines all inverse branches. Their composition around the cycle contracts the corresponding closed cell into itself and so has exactly one fixed point. It is positive and avoids endpoints, hence its word is unique.

There are $`4^n-3^n`$ such indexed words. Adding the fixed point zero gives $`4^n-3^n+1`$. The first four counts are 2, 8, 38 and 176. These count points whose periods divide $`n`$. In particular the Artin–Mazur zeta function is the same rational function for every code,

```math
\exp\left(\sum_{n\ge1}\#\mathrm{Fix}(F_b^n)\,\frac{z^n}{n}\right)
=\frac{1-3z}{(1-z)(1-4z)}.
```

### Entropy

Both intertwining maps are continuous surjections between the compact invariant sets. The topological entropy is therefore the same in both systems. Two independent bounds give its exact value on $`I`$.

**Upper bound.** Every point has at most four preimages in $`I`$. Inside a cell there are precisely the four inverse choices above. At a shared dyadic endpoint, the adjacent tiles each contribute two distinct preimages, with one shared endpoint in common, in addition to the reset. At zero and one the bound also holds. Fix a finite mesh such that two points at least $`\eta`$ apart have a mesh point strictly between them. Pull the mesh back at times zero through $`n-1`$ and add zero. There are at most $`C_\eta 4^n`$ cuts. Compare each point with its nearest cut to the left, allowing equality. If the two orbit segments differed by at least $`\eta`$ at any of those times, continuity would place another cut strictly between the two initial points. This proves an entropy upper bound of $`\log 4`$.

**Lower bound.** Let $`J=[5/8,3/4]`$. It lies inside the top cell. On an open cell the four inverse choices have disjoint images and each lands in an open cell. Iterating gives $`4^n`$ disjoint compact inverse images of $`J`$. Apply $`R`$ three more times. Since $`R^3(I)=J`$, these are disjoint return branches in $`J`$ for $`T^{n+3}`$. For fixed $`n`$ their minimum separation is positive. Concatenating $`k`$ such choices realizes $`4^{nk}`$ distinguishable orbit segments of length $`(n+3)k`$. The resulting entropy lower bound $`n\log(4)/(n+3)`$ tends to $`\log 4`$.

## What the two coordinates reveal

Let $`k`$ be the first tile where two paths differ and put $`a=2^{-k-1}`$. On that tile the D path differs from the U path by $`(w,-w)`$, where

```math
v=6s-3a,\qquad w=\min\{v,a,3a-v\}.
```

Thus the path discrepancy is at most $`a`$ there, smaller on later tiles and zero on earlier ones. The downward tip $`(2a,-a)`$ on the D side is at distance exactly $`a`$ from the other set. Every point on or above the spine is at least that far vertically. Every other downward tooth is at least that far horizontally. Consequently

```math
d_H(A_b,A_c)
=\max_{s\in I}d(P_b(s),P_c(s))
=\max_{p\in\mathbb R^2}d(F_b(p),F_c(p))
=a.
```

The correction cancels for a common starting point. Continuity and a common path endpoint give every one-step distance in $`[0,a]`$. For simultaneous trajectories from that same point, write $`d_n=d(F_b^n p,F_c^n p)`$. Their scalar phases agree exactly. Since $`\delta`$ is 1-Lipschitz,

```math
d_{n+1}\le a+d_n/4,\qquad d_0=0,\qquad d_n\le 4a/3.
```

Fixing the first $`m`$ bits fixes at least the first $`m+1`$ tiles. Choosing $`m`$ sufficiently large and appending every possible binary tail proves the uniform approximation assertion, including the prescribed reference member.

Choose a countable basis of $`I`$. For a basic nonempty open set $`V`$ and time $`m`$, the union of $`T^{-n}V`$ over $`n\ge m`$ is dense and open by exactness. Baire's theorem gives a dense $`G_\delta`$ intersection over the basis and the times. This step involves only the interval system. For every $`t`$ in that intersection, every point $`p`$ with $`S p=t`$ and every code $`b`$,

```math
d(F_b^{n+1}p,P_b(T^n t))
\le 4^{-n-1}\mathrm{dist}(p,A_b).
```

It follows that the trajectory accumulates on the entire attractor. The simultaneous distances at times $`n+1`$ differ by a vanishing amount from the continuous function $`s\mapsto d(P_b(s),P_c(s))`$ evaluated at $`T^n t`$. Every tail of that phase orbit is dense. Therefore the distance accumulation set is $`[0,d_H(A_b,A_c)]`$ and the limsup equals the Hausdorff distance. The same set of phases works for the entire uncountable family.

## The geometry of the family

Equip the set of all these attractors with the Hausdorff metric. If bit $`j`$ is the first disagreement, the first different tile is $`\ell_j+1`$. The distance is $`2^{-\ell_j-2}`$. This is an ultrametric, since two codes sharing a given prefix belong to one ball, and a first earlier difference strictly increases the distance.

The whole family has diameter $`1/4`$. Prepending a three-way junction multiplies all distances by $`1/2`$. Prepending a four-way junction multiplies them by $`1/4`$. Every distance between the two resulting classes is $`1/4`$. Hence for a cover by closed balls centered in this family, the minimum number $`N_m`$ at radius $`2^{-m}`$ satisfies

```math
N_1=N_2=1,\qquad N_{m+2}=N_{m+1}+N_m\quad(m\ge1).
```

Below radius $`1/4`$ every ball lies in a single class. Each class rescales to the whole space at the corresponding larger radius. This proves the recurrence and the optimality of the covers.

**Dimension consequence.** Put $`\varphi=(1+\sqrt5)/2`$ and $`s=\log_2\varphi`$. The Fibonacci recurrence gives box dimension $`s`$. Hausdorff dimension is also $`s`$. To see this, give the two bits independent probabilities $`2^{-s}`$ and $`4^{-s}`$ at each step. They sum to one. Each prefix cylinder of diameter $`d`$ has mass $`(4d)^s`$. Any nonsingleton subset lies in the cylinder of its longest common prefix, with that same diameter. Singletons have zero mass. Summing over a cover bounds the sum of the $`s`$-powers of diameters below by $`4^{-s}`$. Arbitrarily fine covers by prefix cylinders attain equality.

## Invariant sampling and eight examples

The natural distribution for the displays is the pushforward of uniform phase by $`P_b`$. Here is an analytic justification.

Label the laps as above by R and the three remaining choices. Except at a countable set of endpoints, each label leads bijectively onto $`I`$ when all cells carrying that label are combined. For any measurable target set the lengths of its four inverse images are the target length multiplied by

```math
1/2,\quad 1/6,\quad 1/6,\quad 1/6.
```

These weights sum to one. Thus normalized Lebesgue measure is invariant for $`T`$ and successive labels are independent with the stated probabilities. The labels generate the measurable dynamics up to a null set. Indeed, if a word of length $`n`$ ends in $`k`$ consecutive nonreset labels, the phase at the start of that suffix belongs to $`[0,2^{-k}]`$. Before the suffix each nonreset cell index is determined by the next R. Every inverse step there contracts by a factor at most $`1/2`$. The whole cylinder has diameter at most $`2^{-n}`$, including the case $`k=n`$. This proves ergodicity and gives metric entropy $`\log(2\sqrt3)`$ from the four probabilities. The two measure-preserving factor maps give the same metric entropy for the pushforward on the dendrite.

The spine has density $`1/2+1/6=2/3`$ per unit length, from its two traversals. Each vertical tooth has density $`2/6=1/3`$. Every relative open set has positive mass. By the ergodic theorem on a countable uniformly dense family of continuous test functions on $`I`$, one set of phases of full Lebesgue measure in $`I`$ is generic for all continuous functions. Composing with any $`P_b`$ and using the vanishing tracking error proves convergence of empirical measures for every code and every starting point over those phases. This gives a physical measure with a basin of full area in the strip $`0\le x+y\le 1`$. Outside this strip the scalar phase reaches zero in one step and the planar trajectory converges to the origin. Global attraction of the set and sampling of its full distribution are different statements.

The eight display cases use the indicated periodic junction orders read from right to left along the spine. Their first five tile letters are pairwise distinct.

| Case | Repeating orders | First five tiles |
|---|---|---|
| Case 1 | 3 | UUUUU |
| Case 2 | 4 | UDUDU |
| Case 3 | 34 | UUDUU |
| Case 4 | 43 | UDUUD |
| Case 5 | 334 | UUUDU |
| Case 6 | 433 | UDUUU |
| Case 7 | 3334 | UUUUD |
| Case 8 | 344 | UUDUD |

The display samples $`P_b(\{k(\sqrt5-1)/2\})`$ for positive integers $`k`$, using the fractional part. This is deterministic quadrature of the invariant law. Direct sampling avoids the eventual loss of significant bits under iteration of the expanding, dyadically aligned scalar map. The numerical cloud approximates a distribution. It does not test the infinitely many branch orders.

## Verification

The Lean development uses exact real arithmetic and arbitrary functions from the natural numbers to booleans. It does not limit the result to periodic codes. The statements for the whole family and the arbitrarily close subfamilies are distinct.

| Result | Main source |
|---|---|
| Path formula and image | [CombCodes.lean](../research/frontier/formal/CombCodes.lean), [CombEncoding.lean](../research/frontier/formal/CombEncoding.lean) |
| Attraction, equality of scalar signals, orbital bounds | [CombFamily.lean](../research/frontier/formal/CombFamily.lean) |
| Local connectedness and exclusion of simple loops | [CombDendrite.lean](../research/frontier/formal/CombDendrite.lean) |
| Orders and nonhomeomorphism | [CombValence.lean](../research/frontier/formal/CombValence.lean), [CombRigidity.lean](../research/frontier/formal/CombRigidity.lean) |
| Exactness and a common dense set of phases | [CombDynamics.lean](../research/frontier/formal/CombDynamics.lean), [CombVisits.lean](../research/frontier/formal/CombVisits.lean) |
| Counts for every positive iterate on the plane | [CombCycles.lean](../research/frontier/formal/CombCycles.lean), [CombCounts.lean](../research/frontier/formal/CombCounts.lean) |
| Exact topological entropy | [CombUpper.lean](../research/frontier/formal/CombUpper.lean), [CombBranches.lean](../research/frontier/formal/CombBranches.lean), [CombEntropy.lean](../research/frontier/formal/CombEntropy.lean) |
| Distance accumulation set and limsup | [CombDistances.lean](../research/frontier/formal/CombDistances.lean) |
| Similarity ratios and exact covering numbers | [CombScales.lean](../research/frontier/formal/CombScales.lean) |
| Combined theorem for any tolerance and any reference code | [CombTheorem.lean](../research/frontier/formal/CombTheorem.lean) |

Length, dimensions, the rational zeta function and the measure-theoretic sampling argument above are analytic consequences outside the kernel check. The floating-point renderer is also outside it.

### Reproduction

Use Python 3.10 or later, Git, Lean 4.24.0 and the [pinned Mathlib checkout](atlas-formal.md#reproduction). From the lab root fetch the additional compiled dependencies and run the [checker](../research/frontier/formal/comb_check.py).

```sh
(cd ../mathlib4 && lake exe cache get \
  Mathlib/Analysis/SpecificLimits/Basic.lean \
  Mathlib/Topology/MetricSpace/HausdorffDistance.lean \
  Mathlib/Topology/MetricSpace/Thickening.lean \
  Mathlib/Topology/Connected/LocallyConnected.lean \
  Mathlib/Topology/Baire/CompleteMetrizable.lean \
  Mathlib/Topology/Baire/Lemmas.lean \
  Mathlib/Dynamics/TopologicalEntropy/NetEntropy.lean \
  Mathlib/Dynamics/TopologicalEntropy/Semiconj.lean \
  Mathlib/Tactic/NormNum.lean Mathlib/Tactic/Linarith.lean \
  Mathlib/Tactic/Positivity.lean Mathlib/Tactic/Ring.lean \
  Mathlib/Tactic/FinCases.lean)
python research/frontier/formal/comb_check.py ../mathlib4
```

The checker rebuilds 20 local modules in an empty temporary directory with warnings treated as errors. It requires all 37 named axiom reports and accepts only `propext`, `Classical.choice` and `Quot.sound`.
