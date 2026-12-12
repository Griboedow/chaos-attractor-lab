# A different trapping mechanism for the second FastICA portrait

[Both portraits](../README.md#structured-data-fastica) · [720 observations and exact cubic](fastica-tripling.md#data-and-update) · [Rational verifier](../research/atlas/fastica.py)

**Theorem.** For every $`0.147\le e\le 0.25`$, including the right panel's $`e=3/20`$, the structured FastICA update has a **proper connected attracting set** $`K`$ in the unit 3-sphere. Its basin consists of all points except four repelling fixed points. In particular the unit vector in the direction $`(0.83,0.29,-0.13,0.11)`$ lies in its basin. The topological entropy on $`K`$ is at least $`\log 3`$ per step, also after identifying opposite signs. From 0.18 through 0.25 this positive entropy coexists with four attracting fixed points.

The tube used in the [small-coupling theorem](fastica-tripling.md#attracting-set-and-entropy) fails here. The point $`(1,0,0,0)`$ maps to the direction $`(1,0,6e,0)`$, outside that tube. Instead, we exhibit four points with **no other predecessor anywhere**. Removing small neighborhoods of just these points gives a trap. Three intervals in a great circle give the entropy. [An expanding circle factor on the whole set is impossible](#why-the-old-tripling-factor-cannot-persist).

The result concerns the full attracting set. Whether the right-hand numerical orbit fills it or has a positive leading asymptotic Lyapunov exponent remains open. The proof uses the exact data model with real radicals and continued iteration of the normalized map.

## The map is defined on the whole sphere

Use $`w=(A,B,C,D)`$, $`e=\epsilon`$, and the homogeneous fourth cumulant $`P`$ in the [data derivation](fastica-tripling.md#data-and-update). Set $`h=\nabla P/4`$ and $`F=h/\lVert h\rVert`$. Write $`Lw=(p_1,q_1,p_2,q_2)`$ using

```math
p_1=\sqrt{2/5}(A-3eC),\qquad q_1=\sqrt{3/5}(A+2eC)
```

and the same expressions with $`B,D`$ for the second pair. This change is invertible when $`e\ne0`$. Direct substitution gives

```math
P(w)=\sum_{i=1}^2\left(\frac52 p_i^4+10q_i^4\right)-3\lVert Lw\rVert^4.
```

Indeed $`\lVert Lw\rVert^2=A^2+B^2+6e^2(C^2+D^2)`$, and the two fourth powers reproduce the weights $`2/5`$ and $`18/5`$ of the base fourth moment. From now on normalize the transformed coordinates to unit length, writing $`x=Lw/\lVert Lw\rVert`$ and reusing $`p_i,q_i`$ for its entries. Then $`h(w)=\lVert Lw\rVert^3 L^{\mathsf T}V(x)`$, where the two components per pair are

```math
V_p(p)=p\left(\tfrac52p^2-3\right),\qquad V_q(q)=q(10q^2-3).
```

For $`V`$ to vanish both $`p_i`$ would have to vanish and each $`q_i^2`$ would be either 0 or $`3/10`$. Their sum cannot reach 1. Thus the original update is smooth everywhere on the sphere for **all** $`0\lt e\lt1/\sqrt 6`$.

In fact the map has degree one. For normalized $`V`$, the preimages of $`(0,1,0,0)`$ have $`p_1=p_2=0`$, $`q_2=0,\pm\sqrt{3/10}`$ and $`q_1=\sqrt{1-q_2^2}`$. Using local coordinates $`p_1,p_2,q_2`$ in the positive $`q_1`$ hemisphere, the three local signs are the signs of $`(-3)^2(30q_2^2-3)`$, hence $`-1,+1,+1`$. Normalized $`L`$ and its normalized transpose have the same orientation sign. Their composition with normalized $`V`$ therefore has degree one. In particular $`F`$ is onto. A proper trap must exclude some starting points.

## Four repellers

At the direction $`w(t)=(1,1,t,t)`$, before input normalization, put $`u=et`$. The two distinct components of $`h`$ are $`B(u)`$ and $`eG(u)`$, where

```math
\begin{aligned}
B(u)&=2(-1+9u+9u^2+9u^3),\\
G(u)&=6+18u+54u^2-126u^3.
\end{aligned}
```

On $`0.1566\le u\le0.23`$, both polynomials are positive and $`u B(u)-e^2G(u)`$ has opposite endpoint signs, negative then positive. Choose a root and call the normalized direction $`w_*`$. This is a fixed point. Changing the sign of either coordinate pair $`(A,C)`$, $`(B,D)`$ commutes with the map, giving four fixed points from this construction.

To verify repulsion, let $`J=Dh`$ at the unnormalized direction. It is symmetric and $`Jw=3B(u)w`$ by homogeneity. Thus the tangent plane $`w^\perp`$ is invariant under $`J`$, and the derivative of the normalized sphere map there is $`J/B(u)`$. The powers of the input norm cancel.

The tangent direction symmetric under exchange of the two pairs has multiplier $`(e^2G'-uB')/B`$, by differentiation of the scaled slope update $`e^2G/B`$ at its fixed point. This multiplier is below $`-1`$ because $`B-uB'\le-2`$ and $`e^2G'\le (18+108^2/(4\cdot378))/16\lt2`$.

The antisymmetric tangent subspace consists of vectors $`(a,-a,c,-c)`$. In coordinates $`(a,c)`$ direct differentiation gives the following matrix for $`J`$.

```math
N=m\begin{pmatrix}1&3e\\3e&3e^2\end{pmatrix},
\qquad m=6+36u+18u^2.
```

Its largest eigenvalue is at least $`m\gt6\gt B`$. To bound the smaller one substitute $`e^2=uB/G`$ into the determinant.

```math
\begin{aligned}
\frac{G}{B}\det(N+BI)&=(B+m)G+3uBm-6um^2=-24H(u),\\
H(u)&=54u^6+108u^5+378u^4+156u^3+45u^2-6u-1.
\end{aligned}
```

The polynomial $`H`$ is positive at the lower endpoint and $`H'(u)\ge90u-6\gt0`$ throughout. Thus the smaller eigenvalue is below $`-B`$. Since the tangent derivative is self-adjoint, its smallest singular value exceeds one. In particular distance to the fixed point expands by a uniform factor greater than one on a sufficiently small neighborhood, by differentiability there. The same holds for the other three sign choices.

## A unique predecessor in the full sphere

At $`w_*`$, the normalized pairs are identical with $`p,q\gt0`$ and

```math
p^2=\frac{(1-3u)^2}{5(1+6u^2)}\lt\frac1{20},\qquad
q^2=\frac12-p^2\gt\frac9{20}.
```

Consequently $`R=V_q(q)/(-V_p(p))\gt3/2`$ since $`q/p\gt3`$ and $`10q^2-3\gt3/2`$.

For any other putative predecessor, $`V(x)`$ must be a positive multiple of its value at $`w_*`$, since $`L^{\mathsf T}`$ is invertible and $`F(w_*)=w_*`$. In particular both $`p_i`$ are positive. The two values $`V_p(p_i)`$ agree and are negative, and the two $`V_q(q_i)`$ agree and are positive, with the same ratio $`R`$.

Suppose some $`q_i`$ is negative. Then $`q_i^2\lt3/10`$ and both $`V_q`$ values are at most $`2/\sqrt{10}\lt0.64`$, by maximizing the negative-input branch. Hence both $`-V_p`$ values are less than $`1/2`$. On $`[1/5,1]`$ the concave function $`-V_p`$ has minimum $`1/2`$, so both $`p_i\lt1/5`$. The other $`q`$ coordinate must have modulus below $`0.7`$, since $`V_q(0.7)=1.33`$ and the function increases thereafter. The sum of squares is therefore less than $`2/25+3/10+0.49\lt1`$, impossible.

Thus both $`q_i\gt\sqrt{3/10}`$, so they coincide by strict monotonicity of $`V_q`$ there. Each $`p_i^2\lt2/5`$, where $`-V_p`$ increases strictly with positive input. Hence the two $`p_i`$ also coincide. Now $`q=\sqrt{1/2-p^2}`$. As $`p`$ increases on this branch the numerator of the ratio decreases and the denominator increases strictly. There is only one possible pair for $`R`$. This proves $`F^{-1}(w_*)=\{w_*\}`$ and, by symmetry, the same property for the other three points.

## The proper attracting set and its basin

Around each repeller choose a small expansion neighborhood, with all four closures disjoint. Since the repeller has no other preimage, the compact complement of its own neighborhood maps a positive distance away from it. Therefore sufficiently small closed balls centered at these points have **all** their preimages in the corresponding expansion neighborhoods. Expansion then puts each preimage strictly inside its ball. Use a common radius preserving the sign symmetries.

Remove the four open balls from $`S^3`$, leaving a connected compact region $`U`$. By the preimage property $`F(U)\subset\mathrm{int}\,U`$. It follows that

```math
K=\bigcap_{n\ge0}F^n(U)
```

is nonempty, connected, proper and invariant with equality. Indeed the images are nested connected compacta, and the preimages of a point in the intersection meet every stage in nested nonempty compact sets. The images approach $`K`$ uniformly by compactness.

Only the four centers can stay forever outside $`U`$. An orbit still in the open balls must remain in the same one by the preimage property, and its distance to that center grows geometrically until it exits. Thus the basin is exactly the sphere minus those four points. Attraction is uniform on every compact subset of this basin by a finite subcover of entrance neighborhoods into $`\mathrm{int}\,U`$. The recorded start has unequal first two absolute coordinates and lies in the basin.

## Why the old tripling factor cannot persist

The entropy bound agrees with that for small coupling. The underlying circle mechanism changes. On this $`K`$ there is **no nonconstant continuous map** $`H:K\to S^1`$ with $`H(Fx)=H(x)^d`$ for any integer $`|d|\ge2`$.

Indeed $`U`$ is simply connected. It is a deformation retract of the sphere minus the four centers by radial expansion inside the balls. Stereographic projection from one center identifies the punctured sphere with three-space minus three points, where polygonal loops contract by coning from a generic vertex. Every loop there admits a sufficiently close polygonal approximation homotopic to it by straight interpolation.

Extend $`H`$ to a circle-valued map on a neighborhood of $`K`$ by extending both real components by the Tietze extension theorem and normalizing where the extension is nonzero. Some $`F^n(U)`$ lies in that neighborhood by nested compactness. Composing the extension with $`F^n`$ on $`U`$ gives a map with a continuous real argument by simple connectedness. Restrict its argument to $`K`$ and call it $`g`$. Then

```math
H(x)^{d^n}=\exp(i g(x)).
```

Thus $`H(x)\exp(-i g(x)/d^n)`$ takes only finitely many values, hence is constant by connectedness. In particular $`H`$ itself has a continuous real argument $`h`$. Again by connectedness $`h\circ F-dh`$ is a constant multiple of $`2\pi`$. The oscillation of $`h\circ F`$ equals that of $`h`$ by surjectivity, and also equals $`|d|`$ times that oscillation. It must vanish.

Any such factor on the sign quotient would pull back to one on $`K`$. This rules out angle tripling on the whole attracting set in both conventions. Smaller invariant subsets can have different factors.

## Three full branches inside the attractor

The great circle $`B=D=0`$ misses all four repellers. Choose the balls small enough to miss it and its image under exchange of the coordinate pairs. This circle is invariant with equality, since the restricted map is continuous and odd, hence onto. It therefore lies in $`K`$. In the sign quotient use scaled slope $`z=eC/A`$. The image slope is $`e^2c(z)/a(z)`$ with

```math
\begin{aligned}
a(z)&=1+18z+36z^2+18z^3,\\
c(z)&=6+36z+54z^2-18z^3.
\end{aligned}
```

Consider three mutually separated intervals.

| Scaled slope interval | Left endpoint image | Right endpoint image |
| --- | --- | --- |
| [−400, −1.214] | above −0.06333 | below −400 |
| [−0.7227, −0.4] | below −400 | above −0.06333 |
| [−0.2, −0.06333] | above −0.06333 | below −400 |

All endpoint inequalities hold on the entire parameter interval. The denominator is negative at all six endpoints. Its derivative $`18(1+z)(1+3z)`$ vanishes only in the two gaps, so it remains negative on each interval. Continuity gives a cover of all three intervals by the image of each.

For every word of length $`n`$ in these three choices, start in its last interval and take successive predecessors in the prescribed preceding intervals. The resulting $`3^n`$ starting points are separated at some time before step $`n`$ for every pair, with a uniform positive separation given by the gaps on the projective circle. Hence entropy is at least $`\log3`$ there, on the full quotient of $`K`$, and on $`K`$ itself by lifting the factor. This is an entropy bound on the attracting set obtained from a specific invariant subset.

## Four sinks inside the same attracting set

For $`0.18\le e\le0.25`$ the equation $`za(z)=e^2c(z)`$ has a root in $`(0.101,0.17)`$ by opposite endpoint signs. As $`a(z)>0`$, the two signs of the direction $`(1,0,z/e,0)`$ are individually fixed. Exchanging the two pairs gives two further fixed points. All four belong to invariant great circles in $`K`$.

The slope multiplier is $`(e^2c'-za')/a`$. It lies strictly between $`-1`$ and one. Indeed, on this rectangle

```math
\begin{aligned}
a-za'+e^2c'&\ge1-36z^2-36z^3+36e^2\gt0,\\
a+za'-e^2c'&\ge1+36z-e^2(36+108z)\gt0.
\end{aligned}
```

The remaining two multipliers, by differentiation in $`B,D`$, are $`-(3+18z^2)/a`$ and $`-6e^2(3+18z^2)/a`$. Both have modulus below one since $`6e^2\lt1`$ and $`a(z)-3-18z^2`$ is positive at 0.101 and increasing thereafter. All four points are therefore asymptotically stable. Consequently the larger attracting set has positive entropy and **cannot be topologically transitive** on this subinterval. A small relative neighborhood of one sink remains away from the others.

The [archived pilot](../results/fastica-tripling/pilot-01/report.json) records negative leading growth in all five windows at $`e=0.20`$ and positive growth in all five at $`e=0.205`$. Both parameters have the proved coexistence above. The proof does not identify which statistical behavior dominates the basin.

## Reproduction

```sh
python research/atlas/fastica.py
```

The checker evaluates the root bracket, transformed-coordinate bound, expansion inequalities, lap ordering, endpoint inequalities and sink multipliers by exact rational arithmetic. The determinant identity is checked at seven rational points since both sides have degree at most six. The [archived moment check](../results/fastica-tripling/code/exact_check.py) independently verifies the polynomial for the 720-row sample. No simulation or fitted growth rate enters the proof.
