# A certified singular excursion in Case 2298665

[Lab](../README.md) · [Archived map](../results/shape_search_20261121/extension/projection/cases/case-2298665.json) · [Numerical excursions](../results/shape_search_20261121/frontiers/projection/README.md) · [Expanding subsystem](product-closures.md) · [Verifier](../research/frontier/projection_gate.py)

The quadratic shear map has a compact invariant subsystem with uniform expansion in all three directions. Its points alternate strictly across the [original separating plane](../results/shape_search_20261121/extension/projection/parity-2298665.json). **No point of this subsystem belongs to a regular attracting set or its open basin.** Every neighborhood of each point contains smooth arcs of starts that reach a nonremovable singularity.

The certificate uses 1,530 regular updates from a small region around the expanding two-cycle. The first 1,472 updates change sides. Of the final 58 updates, 29 preserve the side. The next update is undefined. Two regular perturbations can follow the same finite sign sequence and then separate by more than 2.80 in the second coordinate. These conclusions concern specified initial sets near the expanding subsystem. They do not assign a singularity time to any archived trajectory.

A consequence for [all twelve expanding examples](product-closures.md#singular-escapes) is that any compact set uniformly attracting all bounded families of permanently regular orbits must contain an **open neighborhood of a singular input**. Thus a global attractor entirely within the regular domain is impossible. Some of these maps also have [regular local attractors](frontier-projection-scroll.md).

## Verification

Run the following commands at the repository root with `python-flint==0.9.0`.

```sh
python research/closures/product.py
python research/frontier/projection_gate.py
```

The [map and chart](../research/closures/product.py) and [branch data](../records/product-branches.json) are shared with the expanding subsystem proof. The separate [gate record](../records/frontier-projection-gate.json) supplies one height and 125 approximate three-vectors for inverse continuation. The proposals were found by perturbing [observed departure states](../results/shape_search_20261121/frontiers/projection/gates.json), solving for an axis hit by multiple shooting and following numerical inverse branches. Verification needs only the supplied seeds. It trusts no orbit sample or optimizer.

Write $`V(X)=2m(X)-X`$, with Gaussian posterior mean $`m`$ as in the [exact map](product-closures.md#exact-maps-and-verification). Let $`P`$ project to a circular torus of major radius one and tube radius $`r`$. The quadratic deformation, with recorded diagonal scaling matrix $`S`$ and coefficient $`w`$, gives

```math
\Phi(x,y,z)=S(x,y,z+w(x^2-y^2)),\qquad
F(X)=\beta(X+\Phi P\Phi^{-1}(V(X)))+(1-2\beta)m(X).
```

Use the [inverse test](product-closures.md#inverse-test) in coordinates $`D(x,b)=\{x+Bu:\|u\|_2\le b\}`$. To match the original certificate exactly, the verifier reconstructs the base ball $`D(c,R)`$ at 220 bits and retains it when recomputing map coefficients at 620 bits. Here $`R`$ is the upper endpoint used for the recorded radius $`9\times10^{-10}`$.

The target ball is

```math
D((0,0,z_*),2^{-210}),\qquad z_*=-0.6237245205915499
```

with $`z_*`$ interpreted as binary64. Since $`\|B^{-1}\|_2\lt4`$, the ball contains the axial segment with $`|z-z_*|\le2^{-212}`$. The first inverse is for $`V`$. It is followed by 765 inverse steps for $`F^2`$. The last 641 proposals reuse the two-cycle seed. At each step with target $`D(y,\delta)`$, midpoint Newton iterations propose a center $`x`$ and a first estimate of the radius. The verifier then proves both inverse inequalities, checking all regular intermediate maps, and encloses the resulting inverse image. The final image is contained in $`D(c,3\times10^{-10})`$.

Consequently $`V\circ F^{1530}`$ maps a neighborhood in the base diffeomorphically over a neighborhood of the axial segment. Each point of that segment gives a singular input for the next update, because $`\Phi^{-1}`$ preserves the vertical axis. Pulling back the segment gives the promised smooth embedded arc. For all starts on it the checker verifies strict signs at each state from 0 through 1,530. The absolute signed value against the frozen plane exceeds 0.0036. There are 765 positive states. The initial state is positive, the last negative. The 29 equal-side pairs have left indices

```math
1472,\quad1474\text{–}1475,\quad1497,\quad1499\text{–}1501,\quad
1505\text{–}1510,\quad1512\text{–}1516,\quad
1518\text{–}1523,\quad1525\text{–}1529.
```

## Accessible limits

Near an axial target take undeformed horizontal directions $`(0,1)`$ and $`(0,-1)`$. Write $`Z=z/S_{33}`$, $`d=\sqrt{1+Z^2}`$ and $`a=1-r/d`$. In these directions the deformed projection approaches

```math
S(0,\pm a, r Z/d-w a^2).
```

The verifier encloses both limiting updates over the entire arc. They have opposite plane signs. Their second coordinates differ by $`2\beta S_{22}a>2.80`$. Local inversion of $`V\circ F^{1530}`$ makes both limits accessible. The first 1,531 strict signs persist on a neighborhood of each arc point. Thus arbitrarily close to each arc point there are open sets realizing the same first 1,531 signs, followed by either next sign with the stated separation. By [almost-everywhere avoidance](projection-closures.md#what-remains-true-in-the-presence-of-singularities), almost all points of these open sets have permanently regular forward trajectories.

## Arbitrary delays and exponentially many arcs

Let $`g,h`$ be the two contracting inverse returns on the base, of lengths 2 and 1,092. The checker reproduces the 546 two-step inverse balls for $`h`$ and the base itself. All these balls lie on the positive side and their first images lie on the negative side. This proves strict alternation on the entire coded subsystem, including intermediate phases. Prepending any word in $`g,h`$ to the singular arc delays the first same-side pair by precisely the length of the word.

Two distinct words of the same length give disjoint arcs. At their first differing loop one word takes the long return. The [marker ball](product-closures.md#constructing-the-invariant-set) is then visited two steps before that loop ends. The other word has first taken a short return, so cannot yet have reached the same marker. The marker separation was checked for the entire inverse balls.

After dividing lengths by two, the number $`N_j`$ of words of length $`j`$ satisfies $`N_0=1`$ and $`N_j=N_{j-1}+N_{j-546}`$ for $`j>0`$, with negative indices zero. The [entropy inequality](product-closures.md#entropy-from-the-markers) gives

```math
e^{-2h_0}+e^{-1092h_0}>1,\qquad h_0=0.00434.
```

Induction therefore gives $`N_j\ge C\exp(2h_0j)`$ for a fixed positive $`C`$, by choosing it small enough for the first 546 terms. All lengths $`2j`$ occur.

Fix a point of the coded base and a neighborhood. A sufficiently long prefix of its code sends the entire base into that neighborhood, by contraction. After this prefix one can append arbitrary words and then the singular arc. For an intermediate phase apply the corresponding fixed number of forward steps to the prefix. The prefix can include the full first loop, so these steps are injective on its image by the inverse identity. This proves that every such neighborhood contains exponentially many disjoint arcs for every sufficiently long delay of the appropriate parity. The two accessible limits persist as well.

## The obstruction survives removal of exceptional starts

Consider a closed set $`A`$ that uniformly attracts the permanently regular starts in a neighborhood of any point of this subsystem. For every $`y`$ in the base and any fixed number of regular steps $`k`$ from $`y`$, we claim

```math
F^k(y)\in A.
```

Indeed an arbitrarily long inverse prefix in the preceding construction can end at $`y`$ in forward time. The resulting initial point belongs to the prescribed neighborhood and the entire finite segment through $`F^k(y)`$ is regular. By continuity and density, replace each such initial point by a permanently regular one, making the final error tend to zero. Uniform attraction and closedness give the claim.

The inverse certificate makes $`F^{1530}`$ a local diffeomorphism at a point in the interior of the base. Its image contains an open neighborhood of the singular input, all of which must belong to $`A`$. This excludes a compact regular attracting set even if uniform attraction is tested only on permanently regular starts. For a usual open basin of a compact regular attractor, continuity along a finite entrance segment gives uniform attraction on a smaller neighborhood, yielding the same contradiction.

The argument applies without the alternation test to each of the [twelve expanding systems](product-closures.md). All have a verified regular inverse prefix and a finite diffeomorphic path from the interior of the base to a singular input. For product alphabets the posterior mean is the Gaussian mean on the finite Cartesian product, so the [same null-set argument](projection-closures.md#what-remains-true-in-the-presence-of-singularities) for posterior spheres applies. In particular any compact set uniformly attracting every bounded family of permanently regular starts must contain an open neighborhood of each certified singular endpoint. In Case 2298665 it also contains all the limiting successors, by closedness.
