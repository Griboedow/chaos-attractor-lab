# Why several loops give no extra information on a thin hyperbolic attractor

[Three-dimensional constructions](frontier-three.md) · [Plykin neighborhoods](frontier-plykin.md) · [Attractors with interior](frontier-solid.md) · [The joint loop test](frontier-marked.md) · [Sharp sheet bounds](frontier-loop-cost.md)

On a nonsingular hyperbolic basic attractor of a three-dimensional flow, any number of genuine loops in the observed attractor can be tested using **one common permutation of the sheets** and its powers, separately at each base reading. If one loop at a time always agrees between two covers, all joint tests at that reading agree. If the observations respect time evolution, the necessary permutation can even be recovered up to relabeling from marked periodic data alone.

The distinction between paths on the attractor and paths in a neighborhood is essential. [Plykin neighborhoods](frontier-plykin.md) permit additional paths, however small the neighborhood. In the [examples with interior](frontier-solid.md) there is room for such paths on the attracting set itself.

## Precise hypotheses

Let $`A\subset\mathbb R^3`$ be compact, invariant, and free of equilibria for a $`C^1`$ flow $`\phi_t`$ defined near it. Assume a uniformly hyperbolic splitting

```math
 T_A\mathbb R^3=E^s\oplus\mathbb R X\oplus E^u,\qquad
 \dim E^s=\dim E^u=1
```

with generator $`X`$. Assume that $`A`$ attracts a neighborhood uniformly and has empty interior. The latter follows if the flow on $`A`$ is topologically transitive, as proved below. We use positive-time transitivity, so for each ordered pair of nonempty relatively open sets some positive time sends a point of the first into the second. Let $`p:A\to Y`$ be a finite covering onto a Hausdorff space. A loop test transports all points of a fiber along the same based loop in $`Y`$ by path lifting.

This covering hypothesis holds, for instance, if a continuous record map is locally injective on the compact set and has a constant finite number of preimages per realized record. Around the preimages of any one record choose disjoint compact neighborhoods of injectivity. Compactness excludes preimages outside their interiors for all nearby records. The constant count forces exactly one in each, and each local inverse is continuous by compactness.

**Theorem.** For each $`y\in Y`$ the ordinary fundamental group $`\pi_1(Y,y)`$ is trivial or infinite cyclic. If $`p\phi_t=\psi_t p`$ for a continuous flow on $`Y`$, every path component with nontrivial fundamental group contains exactly one periodic orbit. One circuit with its least period generates the fundamental group, after transporting the base point to that orbit.

The argument also applies in a three-manifold with the same local hypotheses and empty interior. The conclusions only require **one** of two covers being compared to come from such an attractor.

## The path components upstairs

Use the stable and unstable manifold theorem and local product structure for flows, as in Fisher and Hasselblatt, [*Hyperbolic Flows*, Theorems 6.1.1 and 6.2.7](https://www.ms.u-tokyo.ac.jp/publication/docs/lecturenotes16-hasselblatt.pdf#page=300). For a flow defined locally, multiply the generator by a smooth cutoff identically one near $`A`$ and work on a compact ambient manifold. Write $`W^{uu}(x)`$ for the strong unstable line, the points asymptotic to $`x`$ in reverse time without shifting their clocks. Specifically, by Theorem 6.1.1(4), once two backward asymptotic orbits have entered and stay in the uniform family of local neighborhoods, they belong to the same local strong unstable interval. Part (3) then gives exponential convergence. Transporting these intervals forward gives the global immersed lines, as on page 294 of the cited text.

The attracting property makes $`A`$ locally maximal. Any orbit staying in the attracting neighborhood for its entire past must be in $`A`$ now, by applying uniform attraction to the past points. The same argument after a time shift gives $`W^{uu}(x)\subset A`$. Its flow saturation is the weak unstable surface $`L(x)`$.

Here is why an interior point would contradict transitivity. For a transitive flow on a compact metric space there is a point in any nonempty relatively open set with dense negative tails. Indeed, for each basic open target and integer $`n`$, the points visiting that target backwards after time $`n`$ form an open dense set by transitivity, and one applies Baire's theorem. Choose such an interior point $`x`$. For any $`z\in A`$ take $`t_i\to+\infty`$ with $`\phi_{-t_i}x\to z`$. Uniform local strong stable intervals at $`\phi_{-t_i}x`$ map into the interior ball about $`x`$ after time $`t_i`$ by exponential contraction. Thus these intervals lie in $`A`$. Continuity gives a local strong stable interval at every $`z`$ in $`A`$. The local weak unstable disks through an interval of stable points fill a neighborhood by local product structure and invariance of domain. Hence $`A`$ would be open as well as compact in $`\mathbb R^3`$, which is impossible for a nonempty set.

More generally, empty interior excludes **any** interval in the intersection of $`A`$ with a local strong stable line. Such an interval would give the same three-dimensional product near an interior point of the interval. A subset of a line containing no interval is totally disconnected. Local product boxes on $`A`$ consequently have a disk coordinate in a weak unstable surface and a totally disconnected transverse coordinate.

A weak unstable surface may return to one box on many distinct disks. A path contained in the box stays on a single disk since its transverse projection is connected. For an arbitrary path the inverse images of the boxes form an open cover of the compact parameter interval. A Lebesgue number gives a finite subdivision into pieces lying in single boxes. Consecutive pieces share an endpoint and hence belong to the same global weak unstable surface, because the flow permutes the strong unstable equivalence classes. This rules out a jump even at a limit of homoclinic returns. Conversely every weak unstable surface is path connected by its definition as a flow saturation. Thus the path components are exactly these surfaces. We give each component its **leaf topology**, generated by the path components of open sets. In a box these are the individual disks, called plaques. This distinction matters for a surface that returns arbitrarily close to itself. Maps of intervals, disks and squares into $`A`$ that land on the component are still continuous in the leaf topology, since their domains are locally path connected. Thus this topology computes the ordinary fundamental group at each point.

## A line swept out by the flow

Set

```math
 P_x=\{s\in\mathbb R:\phi_s x\in W^{uu}(x)\}.
```

The strong unstable lines are equivalence classes for backward asymptoticity and the flow permutes them. Thus $`P_x`$ is a subgroup. For every sufficiently small nonzero $`s`$, the function $`z\mapsto d(z,\phi_s z)`$ has positive minimum on $`A`$ by compactness and nonsingular flow boxes. Taking $`z=\phi_{-t}x`$ excludes this $`s`$ from $`P_x`$. Hence $`P_x`$ is discrete.

The map $`(t,z)\mapsto\phi_t z`$ from $`\mathbb R\times W^{uu}(x)`$ onto $`L(x)`$ is a local homeomorphism in the leaf topology, by transversality. Its only identifications are

```math
 (t,z)\ \sim\ (t-s,\phi_s z),\qquad s\in P_x .
```

They act freely and properly discontinuously by the time translations. The source is a plane, so $`\pi_1(L(x))`$ is $`P_x`$. In either case the leaf is noncompact. For $`P_x=a\mathbb Z`$ with $`a>0`$, it fibers over the time circle with closed fiber a line.

If $`P_x=a\mathbb Z`$, then $`z_n=\phi_{-na}x`$ converges. Indeed $`x`$ and $`\phi_{-a}x`$ lie on a common strong unstable line, so the distances between successive $`z_n`$ decrease at least exponentially for large $`n`$. The limit $`z`$ satisfies $`\phi_a z=z`$ and is backward asymptotic to $`x`$ by uniform continuity for the remaining times in $`[0,a]`$. Two backward asymptotic periodic points coincide, since each returns arbitrarily close to its initial position at common arbitrarily large times by simultaneous approximation of the two periods. Thus the strong line contains exactly one periodic point, and the weak surface exactly one periodic orbit. Its least period is $`a`$, since every period belongs to $`P_x`$. One lap generates $`\pi_1(L(x))`$ by the displayed plane cover. If $`P_x=0`$, there is no periodic point on the leaf, since any period would stabilize the strong line.

## Passing to the readings

Take a path component $`B`$ of $`Y`$ and a leaf $`L`$ over it. In the topology generated by path components of open sets, $`B`$ is a surface and $`L\to B`$ is a finite covering. To see this, take a small evenly covered neighborhood contained in the image of a product box on one sheet. Each path component in this neighborhood is an open part of a plaque in the leaf topology. Its lifts lie entirely in individual leaves. Path lifting from a point in $`L`$ gives surjectivity onto $`B`$. The surface $`B`$ is Hausdorff and second countable, the latter by the open surjection from $`L`$. Paths and homotopies again compute $`\pi_1(Y,y)`$ in this topology.

The surface is noncompact, since a finite covering of a compact surface is compact. By [Johansson's theorem, in Putman's notes, Corollary 0.3](https://academicweb.nd.edu/~andyp/notes/NoncompactSurfaceFree.pdf), its fundamental group is free. This group contains $`\pi_1(L)`$ at finite index. A free group with a cyclic subgroup of finite index is trivial or infinite cyclic. For example, rank at least two would give a quotient $`\mathbb Z^2`$ with a cyclic subgroup of finite index.

Assume now that the observation respects the flows and $`\pi_1(B)`$ is infinite cyclic. Then every covering leaf has infinite cyclic fundamental group. Let $`d`$ be the degree of $`L\to B`$. The periodic orbit on $`L`$ projects onto a periodic orbit on $`B`$. There are no fixed readings since the continuous orbit of any lift of a fixed reading would stay in a finite fiber. Every lift of every periodic reading is periodic, because one circuit permutes a finite fiber. Hence there is exactly one periodic orbit on $`B`$ and all $`d`$ lifts in $`L`$ of a point on it are on the same periodic orbit upstairs. If $`g`$ denotes one primitive circuit downstairs, then $`g^d`$ generates the index-$`d`$ subgroup contributed by $`L`$. In an infinite cyclic group this makes $`g`$ a generator, proving the theorem.

## What a periodic record determines

For a periodic reading with least period $`T`$, each lifted orbit of least period $`jT`$ contributes one $`j`$-cycle to the return permutation. Matching the records, least periods and multiplicities therefore fixes this permutation up to conjugacy. Equal covering degrees handle the components with trivial fundamental group. One relabeling at a base point now intertwines **all words** in all based loops there. It can even be propagated along paths to give an isomorphism of coverings on that one component in its leaf topology. This conclusion gives no continuity across different components.

The obstruction concerns true loops on the realized reading space. It does not exclude distinct ambient knots, different ways the leaves accumulate, singular attractors, or experiments allowing paths through the surrounding basin.

## One obstruction that survives singularities

Suppose instead that the compact attracting set contains exactly $`m>0`$ equilibria, with $`m`$ finite. If a continuous observation respecting flows has constant finite fiber size $`d`$, then $`d`$ divides $`m`$. Equilibria project to fixed readings, and the whole fiber of each fixed reading consists of equilibria by connectedness of a time orbit. Thus a single equilibrium forces $`d=1`$, even without a covering assumption. With a covering and a finite joint threshold $`k`$, the [sheet bound](frontier-loop-cost.md) gives $`m\ge \prod_{i=0}^{k-1}(1+2^i)`$. This last inequality uses only the covering and the existence of a distinguishing test.

## A separate dimension bound for positive entropy

Even without the hyperbolic splitting, an ergodic flow-invariant probability on a compact invariant subset of a $`C^1`$ autonomous three-dimensional flow with positive time-one entropy has Lyapunov signs $`(+,0,-)`$. Use the same compact extension of the flow as above. The measure gives zero weight to equilibria by ergodicity and positive entropy. At recurrent regular points where Oseledets' theorem applies, the identity

```math
 D\phi_t(x)X(x)=X(\phi_t x)
```

gives exponent zero, since the right side is bounded and returns arbitrarily close to the nonzero initial vector along a subsequence. The Lyapunov spectrum of the time-one derivative is invariant under every time shift, since for fixed $`s`$ the derivatives at $`x`$ and $`\phi_s x`$ intertwine by $`D\phi_s`$ at the two ends of the orbit segment, with uniformly bounded norms and inverse norms. Flow ergodicity therefore makes the spectrum almost surely constant, even if the time-one map is not ergodic. Apply [Ruelle's inequality, Theorem 2(b)](https://www.ihes.fr/~ruelle/PUBLICATIONS/%5B51%5D.pdf) to the time-one map and its inverse, whose entropies agree and whose exponents have opposite signs. Counting multiplicities,

```math
 0\lt h_\mu(\phi_1)\le\min\left\{
   \sum_{\lambda_i>0}\lambda_i,\;
   \sum_{\lambda_i<0}(-\lambda_i)
 \right\}.
```

There must be a positive and a negative exponent. Thus two positive exponents at positive measure entropy cannot survive the move to an autonomous three-dimensional flow. This bound makes no claim about individual exceptional orbits.
