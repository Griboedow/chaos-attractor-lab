# Two expansive directions on Adamax reset sheets

Both [Adamax portraits](../results/adamax-geometry/render/analysis.json)
have connected global attractors of **Hausdorff dimension two**, with
positive finite area. The real autonomous trajectories from the registered
starts belong to those sets after **two updates in Case 847** and **one
in Case 4099**. The same holds for every point in the closed box of
radius $`10^{-5}`$ around each start.

Case 4099 contains an invariant set with **18 disjoint phases**, entropy
$`\log(2)/9>0.077`$ nats per update and two uniformly expanding
directions, each with lower rate above **0.0193**. The third singular
value vanishes. This subsystem coexists with the [two attracting
68-cycles](optimizer-closures.md#the-two-adamax-sinks) and raises the
[lower bound on global entropy](optimizer-closures.md#entropy-on-the-reset-sheets).
It is a saddle set. Entry into the global attractor gives no assertion
of entry into the saddle or of density on an individual sheet.

[Portraits](../README.md) · [Global attraction](attraction-audit.md#two-scalar-optimizers) · [Sheet identities](adamax-structure.md) · [Interval verifier](../research/frontier/optimizer_sheets.py)

## Coordinates at a reset

Use the exact binary64 parameters and start coordinates in the linked
packet, followed by real iteration. Set $`a=1-b`$ and

```math
M=bm+ax,\qquad U=\max(cu,|x|+e),\qquad X=x-M/U,\qquad F(x,m,u)=(X,M,U).
```

Write $`R(x,m,u)=(-x,-m,u)`$. It commutes with $`F`$. At a strict
reset, $`|x|+e>cu`$, the output $`\Phi(x,m)=F(x,m,0)`$ is
independent of $`u`$. On each side of zero this is an embedding.
The projection to $`(M,U)`$ has absolute Jacobian $`b`$.

Use projected coordinates $`(x,m)`$ immediately **before** a strict
reset. An inverse step in these coordinates ends at the preceding
reset. At the target $`(X,M)`$, every resulting $`U`$ must satisfy
$`cU<|X|+e`$ so that the target really resets.

* One update back, choose $`s=\pm1`$ and solve
  $`U^2-(e+sX)U-sM=0`$. Require $`U>e`$ and a simple root. Then
  $`x=s(U-e)`$ and $`m=(M-ax)/b`$. Use `a` for the larger root
  with $`s=1`$ and `B` for the smaller root with $`s=-1`$.
* Two updates back, with an intermediate memory step, use `r`
  for a positive source. Its output denominator is $`U/c`$.
  The intermediate position is $`z=X+M/U`$, with $`|z|+e<U`$.
  Solve for $`U`$ on the increasing, strictly convex right tail of

```math
P(U)=\frac{U^3}{c}-(e+X)U^2-
\left(M+\frac{c(M-aX)}{b}\right)U+\frac{acM}{b}.
```

Here $`x=U/c-e>0`$, $`m=((M-az)/b-ax)/b`$. Substitution gives
$`P(U)=0`$. The reflected symbols `b`, `A` and `s` apply `a`, `B`
and `r` to the negated input and negate their result.

An infinite inverse word confined to bounded coordinates with bounded
intermediate states gives a genuine bounded prehistory of
$`\Phi(X,M)`$. Indeed the preceding interval assigns the missing
denominator at each reset and the strict test allows the next interval
to ignore it. The global attractor contains every such output. For
each $`n`$ it is an $`n`$-step image of a point in one fixed bounded
set, whose images approach the closed global attractor uniformly.

## A binary shift in Case 4099

In the projected reset plane write $`y=Z+Bt`$ with

```math
Z=(-1.85,0.56)^\mathsf{T},\qquad
B=\begin{pmatrix}1&0\\0.053&0.13\end{pmatrix}.
```

Use the convex polygon $`D t\le H`$ given by the 24 inequalities
in `polygon()` of the verifier. It contains $`[-0.01,0.01]^2`$ and
lies inside $`[-0.25,0.25]^2`$. All its positions are negative.

Read either word below from left to right, then negate both coordinates.
Denote the two inverse maps in this chart by $`G_0,G_1`$.

| Word | True updates | Memory steps | Upper bound on Euclidean derivative norm |
| --- | ---: | ---: | ---: |
| `raaaaaaa` | 9 | 1 | 0.84 |
| `Baaaaaaaa` | 9 | 0 | 0.84 |

The verifier proves that both maps are defined on the whole polygon,
including the boundary, and that both images are strictly inside.
They are injective and their images are disjoint. A given projected
source at a reset has a unique forward evolution, which recovers the
target after nine updates and reflection. In particular its ninth
update cannot be both a memory step and a strict reset.

Every infinite binary sequence determines a point by nested images
under the corresponding compositions. The diameters tend to zero
by convexity and the derivative bounds. Disjointness gives unique
coding and hence a homeomorphism of the one-sided sequence space
onto a Cantor set $`L`$ in the polygon. Put
$`S=\{\Phi(Z+Bt):t\in L\}`$. On $`S`$, the map $`RF^9`$
is conjugate to the one-sided full binary shift. The extra application
of $`\Phi`$ removes any dependence on the incoming denominator.

The signs of position distinguish all 18 phases. Starting at the
negative projected source, positions at times 0 through 7 are negative.
Time 8 is positive by the checked $`z<0`$ before reflection in `r`,
or by the negative root sign in `B`. Time 9 starts the reflected block.
Thus the forward sign itinerary on $`S`$ is a translate of nine
negative signs followed by nine positive signs, repeated. Its least
period is 18. The disjoint union of $`F^j S`$ for $`0\le j<18`$
is invariant with equality and lies in the global attractor. On
$`S`$ the eighteenth iterate is conjugate to the square of the shift.
Each other phase is a factor of that same system. Entropy on the
union is therefore $`2\log(2)/18`$ per update.

The inverse norm bound means that the minimum tangent expansion on
the reset chart is at least $`1/0.84`$ every nine steps. The smooth
embedding and its inverse on the compact patch have bounded derivatives.
For an intermediate phase, the partial product leading to it from
$`S`$ is injective on the two tangent directions, since the product
through the next block boundary is. All such partial products have
uniform upper and positive lower tangent bounds by compactness.
Consequently the lower rate for the second singular value of the
ambient derivative products is at least

```math
\frac{-\log(0.84)}9>0.0193.
```

The first reset in a product kills one direction exactly. To exclude
uniform attraction of a neighborhood, choose a point $`p`$ in the
polygon's reset patch outside all 18 phases. Such points exist because
each map $`F^j`$ on that patch is an immersion near every coded
point by the rank argument above. Finitely many compact neighborhoods
of local injectivity suffice there. Their coded images are compact
totally disconnected sets, each with empty interior relative to the
patch, so their finite union cannot cover it.

Taking $`n`$ successive folded inverse branches of type 0 gives
points in the patch tending to the constant-zero coded point.
After $`9n`$ forward steps they equal $`R^n p`$, a fixed positive
distance from the reflection-invariant union of phases. This rules
out uniform attraction.

## Area and finite entry

Every point of the Case 4099 polygon admits bounded prehistories by
repeating either inverse word and alternating reflections. The entire
surface patch $`\Phi(Z+Bt)`$ thus belongs to the global attractor.

For Case 847 set $`d=a/(2(1+b))`$ and use

```math
Z=(d-e,-2d(d-e))^\mathsf{T},\qquad
B=\begin{pmatrix}1&0\\-0.029&0.639\end{pmatrix}.
```

On $`\|t\|_2\le0.0005`$, the reflected one-step inverse `b`
followed by negation fixes the center by the [period-two
identity](adamax-structure.md#a-closed-period-two-branch).
Its derivative norm in this chart is below 0.99 on the circumscribed
square. Therefore it maps the disk strictly inside itself. The same
bounded-prehistory argument puts this entire reset patch in the global
attractor.

In each case the patch projects to positive area in $`(M,U)`$,
giving the lower dimension bound. Compactness and equality invariance
give a uniform bound on the number of consecutive memory steps. If
$`u\le u_*`$ on the attractor, choose $`j`$ with $`c^ju_*<e`$.
Every state has a prehistory of length $`j`$, so lies on one of
finitely many [compact Lipschitz surface images](adamax-structure.md#every-autonomous-limit-set-lies-on-finitely-many-sheets).
This supplies the finite upper area bound and proves dimension two.

The two entrance tests begin at the first reset of the whole initial
box, with radius $`10^{-5}`$ in each physical coordinate. Inverse
words are recorded in `capture()`. They take the projected reset
coordinates into the interior of the patch domains above.

| Case | First reset input time | Inverse symbols | True updates back | Membership from time |
| --- | ---: | ---: | ---: | ---: |
| 847 | 1 | 202 | 203 | 2 |
| 4099 | 0 | 99 | 113 | 1 |

The reset output therefore has a bounded prehistory regardless of
the original denominator. Invariance gives membership at all later
times. These statements concern the autonomous map. Bias-corrected
updates change the inverse equations.

## Verification

Run `python research/frontier/optimizer_sheets.py` with Python 3.12,
NumPy and python-flint 0.9. The cubic is bracketed by opposite strict
signs with positive first and second derivatives throughout. The mean
value theorem tightens that bracket. Implicit differentiation gives
the inverse derivatives, which the checker encloses using Arb.

For the polygon start with the circumscribed square and bisect both
coordinates whenever a required test fails. A box can be discarded
only if a facet excludes it strictly. For box center $`t_0`$ and
offset $`h`$, propagate the physical center $`p`$ and an enclosure
$`J`$ of its derivative with respect to the original chart. At every
step $`p+Jh`$ encloses all images by the mean value bound. Test
strict inclusion after reflection on every facet and positive
definiteness of $`0.84^2I-(B^{-1}J)^\mathsf{T}(B^{-1}J)`$.
The two words close with 1,081 and 4,031 verified boxes respectively.

The longer entrance tests factor the derivative as $`P L`$ in moving
coordinates. For a new frame $`Q`$ and local inverse derivative $`J`$,
replace $`L`$ by $`Q^{-1}J P L`$ and $`P`$ by $`Q`$.
Floating-point QR only proposes frames. Their inversion and all
enclosures use interval arithmetic.
