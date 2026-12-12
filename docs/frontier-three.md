# Two different attractors behind the same seven readings

[1 · Five dimensions](frontier-five.md) · [2 · One sensor](frontier-twelve.md) · [3 · Three-space](frontier-three.md) · [Sources and scope](frontier-priority.md)

Two smooth autonomous systems in ordinary space can produce exactly the same signal forever. The sensor measures the cosine of the angle around a vertical axis. Seven samples recover all three local coordinates, yet **even the complete record, least periods and local return maps cannot identify which attractor is present**.

There are seven states for each recovered reading. Imagine carrying all seven labels along a closed path in the observed space. Around any one loop the labels return with the same cycle lengths in both systems. Try a second loop without changing the labels. For loops A and B, **three labels** stay fixed in one system and **only one** in the other.

## Choose a geometry

| What attracts in three-space | What separates the spaces | Where to test loops |
| --- | --- | --- |
| [Two thin hyperbolic sets](frontier-plykin.md) with any chosen common Hausdorff dimension strictly between two and three | A count in their cohomology rings gives 85 and 517 | In arbitrarily small neighborhoods |
| [Two solids](frontier-solid.md) with dense orbits, dense periodic points and the same angle sensor | The same count, now on compact domains | On the observed domain itself |
| [Arbitrarily many solids](frontier-many.md) with a single smooth sensor | Incidences among the images of their boundary tori in homology | On the observed domain, with any threshold $`k\ge2`$ |

The first two rows use **the same seven-sheet experiment**. The angle sensor can be written as $`X/\sqrt{X^2+Y^2}`$ near both attractors, after coordinated placement away from the axis. Samples are spaced $`1/13`$ time units apart. For the solids, a [different placement and sampling design](frontier-solid.md#six-angle-readings-or-five-scalar-readings) needs only six angle readings, or five readings with a designed additive sensor. The latter also works in the third row. The common topological entropy in the first two examples is $`\log(57+\sqrt{3248})`$ per time unit. Given only the exact record under the specified laws, each sheet within a system has probability $`1/7`$. Given an entire state trajectory from the other system, the best possible success probability over all stationary matchings respecting the record rises to $`1/3`$.

The two systems do have different shapes in the intrinsic sense. Count the degree-one classes over the field of two elements for which multiplying all degree-one classes by that class gives an image of dimension one. A homeomorphism would preserve the answer. The [calculation](frontier-plykin.md#the-cup-product-test) works even on the fractal sets, using Čech cohomology. The numbers 85 and 517 concern this operation. They do not count holes visible from one camera direction.

## What the two-loop experiment can see

Use the seven nonzero binary vectors as labels in the first system. In the second use the seven nonzero linear forms, each describing a line in the Fano plane by its kernel. A loop acts by $`g`$ on vectors and $`g^{-\mathsf T}`$ on forms. The [four basic permutations](frontier-plykin.md#the-two-seven-sheeted-covers) generate a group of order 168. Products apply the rightmost letter first.

The [enumeration](../research/frontier/paired.py) takes every one of the $`7!=5040`$ relabelings. For each, it finds the set of loops it respects, then credits every ordered pair from that set. Thus the comparison is exhaustive, including loops with the same common fixed count.

| Result for two loops | Ordered pairs | Example |
| --- | ---: | --- |
| Different numbers of jointly fixed labels | 4,452 | A and B |
| Equal numbers, no simultaneous relabeling | 19,656 | A and C |
| One relabeling works for both | 4,116 | A and A |
| **Total** | **28,224** | |

A loop is an experiment with a path of possible readings and all its lifts. A general path need not be a free trajectory of the differential equation. Observing an extra period of the same orbit would never perform this test.

### A criterion for any number of loops

The labels can be matched on a list of loops **exactly when** the subgroup $`H\le\mathrm{GL}(3,2)`$ they generate contains no Klein four group.

For necessity, a nonidentity involution has form $`I+u\alpha`$, with $`u,\alpha`$ nonzero and $`\alpha u=0`$. Indeed the square of its difference from the identity is zero, so in dimension three this difference has rank one. For two distinct commuting involutions $`I+u\alpha,I+v\beta`$, comparison of products gives $`\alpha v=\beta u=0`$. Otherwise equality of nonzero rank-one products forces the involutions to coincide. Thus either $`u=v`$ or $`\alpha=\beta`$, since two independent forms cannot both kill two independent vectors. Exactly one equality holds. The jointly fixed vectors and forms then have dimensions one and two in some order, giving counts one and three. These involutions may be **words** in the selected loops.

Conversely, suppose $`H`$ contains no Klein four group. We show that for every $`J\le H`$ the two fixed counts agree. The upper unitriangular subgroup of order eight is a Sylow two-subgroup of the ambient group and contains a Klein four. Thus a Sylow two-subgroup of $`J`$ is cyclic of order at most four. If seven divides $`|J|`$, both counts vanish because the ambient stabilizers have order 24. Otherwise $`|J|`$ divides twelve. If three does not divide it, $`J`$ is cyclic and equality follows from the equal ranks of a matrix and its transpose after subtracting the identity.

If three divides $`|J|`$, a normal subgroup of order three fixes a unique nonzero vector and a unique nonzero form, by factorization of $`x^3-1`$ over the binary field. Normality makes both invariant under $`J`$. The only remaining possibility by Sylow's theorem is four subgroups of order three in a group of order twelve. Their eight nonidentity elements leave room for just one cyclic subgroup of order four, which is then normal. An element of order three must centralize it since its automorphism group has order two. But an order-three element has centralizer of order three in the ambient group, by the same factorization into a line and an irreducible plane with scalar field $`\mathbb F_4`$. This is impossible. The fixed counts for every subgroup determine the action by [descending stabilizer size](frontier-five.md#why-identifying-the-whole-family-takes-one-more-probe). This proves sufficiency.

## What can and cannot be carried into three dimensions

The [general construction](frontier-many.md) handles any finite number of systems, any number of hidden bits and any joint threshold of at least two in a fixed ambient dimension. It uses a punctured disk as a return section, a [simultaneous embedding by drilling](frontier-drill.md), a homological distinction that survives the change to a chaotic return, and [smooth realization with physical measures](frontier-smooth.md). Its interiors also give [hyperbolic link complements with matching spectra](frontier-links.md). The common base in this construction grows with the requested family.

Two restrictions are intrinsic under the hypotheses of the [obstruction theorem](frontier-three-limit.md).

- On a nonsingular thin hyperbolic flow attractor with one contracting and one expanding direction, the path components visible through a finite covering have trivial or cyclic fundamental group. Once all individual permutations agree up to relabeling, **no joint list of loops inside the observed attractor** can separate the two systems. The neighborhoods in the first row matter.
- A positive-entropy ergodic measure of a smooth three-dimensional flow requires a positive and a negative exponent and has a zero flow exponent. The two positive exponents of the five-dimensional examples cannot persist here.

These are smooth existence theorems with explicit finite data. The experiment visualizes actual sheet permutations. There is no numerical integration of a fitted three-dimensional vector field behind it.

[Return to the shape lab](frontier.md) · [Replay the checks](reproduction.md#verify-the-shape-lab)
