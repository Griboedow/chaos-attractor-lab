# Attraction, symbolic returns and obstructions in projection maps

**2026-12-12.** Three new three-dimensional traps include neighborhoods of the archived starts. Each maximal trapped set below has positive topological entropy. The conclusions concern the real maps at the exact stored inputs.

| Model | Certified dynamics | Limit of the conclusion |
| --- | --- | --- |
| [Tetrahedral sphere, Case 163](../results/canonical-sphere/runs/canonical-sphere-verification01/report.json) | Strict trap, every least period, entropy at least $`\log((1+\sqrt5)/2)`$. A saddle in the symmetry plane expands transversely. | The full symmetric core has no dense orbit. Neither closed half of it attracts in three dimensions. |
| [Cubic sphere, Case 653](../results/canonical-collision/README.md) | Inside the existing cubic trap, entropy exceeds 0.00261 per iteration and every least period from 5083 occurs. | The mechanism involves selected returns near a saddle. The two positive numerical rates of the portrait are separate questions. |
| [Two circles, Case 1483](../results/raar-circles/render/analysis.json) | Strict trap, entropy above 0.0158 and every least period from 816. | The trap includes the rendered start and a separate long-run orbit after entry. Neither orbit is proved dense. |
| [Single torus, Case 516308](../results/shape_search_20261121/projection/case-516308.json) | Strict trap containing a fixed sink, saddles of both unstable indices and a subsystem with entropy above 0.0274. | No orbit is dense in the full core. Whether a distinct attracting shell exists remains open. |

Throughout, a compact attracting set satisfies $`F(K)=K`$ and attracts a neighborhood uniformly. A finite set of plotted points does not specify such a set. A strict trap supplies a precise candidate without asserting that the archived orbit is dense in it.

## Exact maps and entry

For the two spheres and the torus write

```math
p_i=\frac{\exp(-q\|x-b_i\|^2)}{\sum_j\exp(-q\|x-b_j\|^2)},\qquad
m=\sum_i p_i b_i,\qquad v=2m-x,\qquad
F(x)=\beta x+\beta P(v)+(1-2\beta)m.
```

The sphere uses $`P(v)=v/\|v\|`$ and the reciprocal of the stored temperature for $`q`$. Case 516308 uses the stored **inverse** temperature and tube radius $`a`$. For $`r=\sqrt{v_1^2+v_2^2}`$, put $`c=(v_1,v_2,0)/r`$ and $`P(v)=c+a(v-c)/\|v-c\|`$. We use the binary64 lifts of the [stored parameters and starts](../records/portrait-equations.json), including the exact promoted single-precision data of the torus. The sphere site arrays come directly from the verification packet.

For each new trap $`Q`$, a finite union of closed dyadic boxes in the indicated coordinates, the [grid verifier](../research/closures/projection.cpp) proves

```math
F(Q)+[-2^{-35},2^{-35}]^3\subset Q.
```

| Case | Side | Occupied boxes | Box evaluations | Accepted leaves | Lower bounds on denominators |
| --- | ---: | ---: | ---: | ---: | --- |
| 163 | 1/256 | 2,124,524 | 11,998,876 | 10,764,582 | $`\|v\|>0.36`$ |
| 1483 | 1/256, 1/256, 1/128 | 9,873,001 | 143,020,521 | 126,377,081 | both circle radii before normalization exceed 0.016 |
| 516308 | 1/128 | 220,753 | 9,513,305 | 8,351,736 | $`r>0.06,\ \|v-c\|>0.06`$ |

In Case 163 take the union of the computed grid with its reflection under $`S(x,y,z)=(x,-z,-y)`$. The same bounds hold by equivariance. The [cycle and entry verifier](../research/closures/projection.py) checks that the closed max-norm ball of radius $`10^{-120}`$ at the archived sphere start enters after 40 regular steps. For Case 516308 the grid includes the start and a max-norm ball of radius $`2^{-35}`$ there. For Case 653 the [return verifier](../research/closures/projection_cube.py) checks entry after one step from radius $`10^{-10}`$ into the [previously certified cube](canonical-sphere/manuscript.md#51-a-strict-trapping-box).

In each case the compact sets $`F^n(Q)`$ are nested, so their intersection $`K`$ is nonempty and approached uniformly. Continuity and compactness give $`F(K)=K`$ by taking a convergent subsequence of preimages in successively deeper sets. Strict inclusion supplies an open neighborhood mapping into $`Q`$. Every periodic orbit in $`Q`$ lies in $`K`$.

## A covering argument for both sphere maps

Use product windows $`I\times V`$ with an interval of horizontal coordinates and a closed vertical box. For a transition of duration $`k`$, check that the vertical image of the whole source under $`F^k`$ lies in the target vertical box. The two horizontal faces must map strictly beyond opposite ends of the target horizontal interval. Orientation can reverse. Any horizontal subinterval of the target is then also allowed.

Every closed chain of these transitions gives an actual periodic orbit. For each stage write the transition as $`(H_i,D_i)`$ in its target coordinates and choose $`s_i=1`$ for left-to-right orientation or $`-1`$ for right-to-left. On the product of the stage windows use the simultaneous update

```math
u_i'=\mathrm{proj}_{I_i}
 \left(u_i-s_i[H_i(u_i,v_i)-u_{i+1}]\right),\qquad
v_{i+1}'=D_i(u_i,v_i),
```

with cyclic indices. Brouwer's theorem gives a fixed point. Each horizontal face is excluded at a fixed point by the strict inequalities, so the projection is inactive there and all transition equations hold. In these applications all intermediate iterates remain in $`Q`$ by trapping.

Consider concatenations of return words with total duration $`n`$. Distinct words with different first branches start in disjoint compact strips. For any two different concatenations the first differing branch therefore separates their orbits by a fixed positive distance before time $`n`$. Repeating each concatenation and using the closed-chain argument gives an $`n`$-step separated set in $`K`$. With one unit branch and $`b`$ branches of length $`L`$ the count satisfies $`N_n=N_{n-1}+bN_{n-L}`$ for $`n\ge L`$, with $`N_0=\cdots=N_{L-1}=1`$. Induction gives $`N_n\ge C e^{hn}`$ for some $`C>0`$ whenever $`e^{-h}+b e^{-Lh}\ge1`$. This proves the claimed entropy bounds without assuming injectivity, shadowing or a hyperbolic splitting on the entire set.

## Case 163 · reflection plane and two return times

The exact sites are exchanged or fixed by $`S`$. In its invariant plane use coordinates

```math
(x,y,z)=\left(\frac{u+w}{1000},\frac{w-0.7u}{1000},-y\right).
```

The first two components define $`x,y`$ and the third is $`-y`$. Both rectangles $`R,T`$ below are embedded in the grid by enclosing each closed unit square. The two disjoint substrips $`A,B`$ have the full height of $`R`$.

| Window | Horizontal | Vertical | Certified transition |
| --- | --- | --- | --- |
| $`R`$ | [−10, 23] | [−9, 8] | base |
| $`A`$ | [−8, 5] | [−9, 8] | $`A\to R`$, reversed |
| $`B`$ | [14, 21] | [−9, 8] | $`B\to T`$, reversed |
| $`T`$ | [−120, −71] | [−4, 9] | $`T\to R`$, preserving |

The verifier checks the three face and height tests by bisection, with 5,145 interval evaluations. These are unit and two-step returns, giving $`h_{\rm top}(F|_K)\ge\log((1+\sqrt5)/2)`$. Repeating one two-step return and $`n-2`$ unit returns gives least period $`n\ge2`$, since the orbit visits $`T`$ exactly once in the word. The unit loop supplies period one.

### Why one orbit cannot fill the trap

Let $`s=y+z`$, let $`d`$ be the exact binary64 value of `1.6`, and write $`t=ds/\tau`$. For the first two sites the probability ratio is $`e^{2t}`$, while each remaining site has zero coordinate sum. Thus

```math
m_y+m_z=\gamma s,\qquad
\gamma=(p_1+p_2)\frac{d^2}{\tau}\frac{\tanh t}{t},\qquad
s(Fx)=\left[\beta-\frac{\beta}{\|v\|}
  +\left(1-2\beta+\frac{2\beta}{\|v\|}\right)\gamma\right]s(x).
```

The continuous quotient at zero is one. It lies between $`1/(1+|t|)`$ and one by $`e^{2|t|}\ge1+2|t|`$ and the derivative bound on $`\tanh`$. Checking the four corners in $`(\gamma,1/\|v\|)`$ bounds the bracket **above 0.4 everywhere in the trap**. The archived neighborhood enters with $`s<-0.04`$.

The [new cycle data](../records/projection-cycles.json) give the following validated orbits in this same trap. We use interval Newton preconditioning, strict Krawczyk inclusion and a contraction in radius $`10^{-52}`$, exclude proper divisors, and count unstable multipliers by Routh signs after the Cayley transform, as in the [cycle verifier](../research/shape_search_20261121/projection/certify_cycles.py). The plane boxes are symmetric, so their unique periodic points lie in the plane.

| Least period | Unstable dimension | Position |
| ---: | ---: | --- |
| 1 | 1 | symmetry plane |
| 5 | 2 | symmetry plane, normal multiplier above 1.25 |
| 9 | 1 | negative side, with a distinct reflected partner |

Both open sides meet $`K`$, and the sign rule prevents a dense orbit. Each **closed** half of $`K`$ maps onto itself. Neither attracts a neighborhood in the ambient space. Indeed the derivative of the fifth return at the plane cycle is invertible and commutes with the reflection. The expanding normal is in its unstable subspace. By the local unstable manifold theorem for this hyperbolic local diffeomorphism, points on both sides have arbitrarily long backward histories tending to the cycle under this return. Any compact set attracting a neighborhood uniformly and containing the cycle must contain those points, by applying the return to their sufficiently deep preimages. This excludes both half-cores. It leaves open the existence of smaller attracting subsets avoiding that cycle.

## Case 653 · three return choices in a spatial window

The [earlier homoclinic calculation](canonical-sphere/manuscript.md#54-a-separately-enclosed-homoclinic-connection) suggests a horizontal center $`a`$. Here $`a`$ is the decimal `bracket.center` in the [return packet](../results/canonical-collision/runs/canonical-homoclinic04/report.json). The new calculation transports an entire **solid strip**, including independent errors in both stable coordinates. It does not infer a horseshoe from the existence of a homoclinic orbit alone.

Write $`G(u,v)=E^{-1}(F(p+E(u,v))-p)`$ using the [certified fixed point and rational matrix](../results/canonical-collision/runs/canonical-collision04/report.json). Exchanging the first two Cartesian coordinates sends $`u`$ to $`-u`$ and preserves $`v`$. Put

```math
r=2\cdot10^{-80},\quad d_0=10^{-68},\quad d_1=10^{-6},
\qquad W(d)=[-r,r]\times[-d,d]^2.
```

The local derivative tests on $`W(d_1)`$ give $`\partial_uG_u>1.56`$ and $`\|\partial_vG_v\|_\infty<0.928`$. On $`v=0`$ they give $`\|\partial_uG_v\|_\infty<10^{-72}`$. Since $`G_u(0,v)=0`$ and $`G(0,0)=0`$, the horizontal faces cross and the vertical radius after a local step is bounded by

```math
D(d)=0.928d+10^{-72}r.
```

The base is $`W(d_0)`$. The central strip $`|u|\le1.29\cdot10^{-80}`$ covers the base in one step. The two further strips have $`|u\mp a|\le10^{-120}`$ and the same vertical radius $`d_0`$. For the positive strip the 542-step image has vertical radius below $`d_1`$, and the left and right horizontal faces map respectively above $`10^{-17}`$ and below $`-10^{-17}`$. Reflection gives the second transition. Each covers $`W(d_1)`$. The verifier encloses images about successive numerical centers by transporting the full error box with the interval Jacobian in chart coordinates and adding the independently enclosed center residual. All 542 intermediate steps are checked on the trapping domain.

Now use 2,000 local steps, with windows of radii $`D^j(d_1)`$ and the base as the final target, since $`D^{2000}(d_1)<d_0`$. Thus $`L=2542`$ and $`b=2`$ in the covering argument. At $`h=0.00261`$ the sum of exponentials exceeds one strictly, giving a strict entropy lower bound. For every $`n\ge5083`$ take one long return followed by unit returns. If the least period were a proper divisor $`j`$ of $`n`$, then $`n-j\ge2542`$ would put the initial point in a central strip. This contradicts the choice of a long initial strip.

## Case 1483 · a grid aligned with the second circle

The [circle map](raar-structure.md) has the same relaxation rule with $`m=P_B(x)`$, $`P=P_A`$. Let the second circle have center $`(X,Y,Z)`$, radius $`R`$ and tilt $`\theta`$. Put $`C=\cos\theta`$, $`S=\sin\theta`$. Use the exact orthonormal chart

```math
x=(X,Y,Z)+(u,Cw-Sh,Sw+Ch).
```

Put $`d=\sqrt{u^2+w^2}`$, $`(a,b)=(u,w)/d`$. The reflected horizontal pair, its length and its displacement after normalization are

```math
U=X+(2R-d)a,\qquad W=Y+C(2R-d)b+Sh,\qquad
e=\sqrt{U^2+W^2},\qquad (A,D)=(U/e-X,W/e-Y).
```

In this chart the exact map takes the form

```math
M=\beta d+(1-2\beta)R,\qquad
(u',w',h')=(aM+\beta A,bM+\beta(CD-SZ),\beta(h-SD-CZ)).
```

This separates the singular axis $`d=0`$ from the third grid coordinate. Both $`d`$ and $`e`$ exceed 0.016 throughout the grid. The trigonometric values use the exact binary64 tilt as a real argument. The Python verifier proves approximation errors below $`10^{-15}`$ and the C++ step encloses each value with radius $`10^{-14}`$.

The grid starts at the [rendered initial state](../results/raar-circles/render/analysis.json), with a neighborhood of it. A separate [five-million-step experiment](../results/raar-circles/five-million/report.json) uses the binary64 lift of `(0.317, -0.211, 0.419)`. The verifier checks 80 regular steps from a closed max-norm neighborhood of radius $`10^{-120}`$ there and includes its image in this same trap. It also checks [three index-one saddles](../records/projection-circle-cycles.json) of least periods 5, 8 and 10 using the [Cartesian derivative](../research/certify_raar_cycles.py). The grid contains the entire Cartesian max-norm ball of radius $`10^{-5}`$ about each recorded center. In particular it contains the base of the [two certified returns](product-closures.md) of lengths 5 and 163. Every closed word starts in the trap and hence lies in its core. The return estimate gives entropy above 0.0158 per step and all least periods from 816.

## Case 516308 · a trap with a sink and saddles

After building the grid from the archived start alone, the verifier checks inclusion of the [sink](../results/shape_search_20261121/projection/sinks/cycles-516308.json) and [saddle](../results/shape_search_20261121/projection/cycles/cycles-516308.json) boxes. It rechecks their least periods and unstable dimensions, respectively $`(1,0),(5,1),(1,2),(5,2),(6,2)`$. Their entire periodic orbits therefore belong to the same maximal trapped set. Every checked center lies in the trap with a Cartesian max-norm margin of $`10^{-5}`$. This includes the base of the [index-one return construction](product-closures.md) with lengths 5 and 75, giving entropy above 0.0274 and every multiple of five from 75 as a least period. Every dense forward orbit would have to enter a relative neighborhood of the sink and hence converge to it. Its closure could then contain a distinct periodic orbit only by hitting it, which would preclude convergence to the sink. A positive numerical growth rate on the sampled shell does not decide which subset attracts these starts.

## All iterates of the archived RAAR starts

For each of the [six finite-site cases](../results/raar-constellations/runs/raar-constellation-long01/report.json) and the two [rendered circle pairs](../results/raar-circles/render/analysis.json), the exact orbit exists at every step and never repeats. The same holds for all six [long-run circle parameter sets](../results/raar-circles/five-million/precision-cases.json) from [their common start](../results/raar-circles/five-million/report.json). This is an arithmetic assertion about specified initial points. It gives no positive lower bound on *real* distances to singularities.

We use the additive 2-adic valuation $`\nu`$, normalized by $`\nu(2)=1`$, and $`\nu(0)=+\infty`$. We use its standard extension to an algebraic closure. Products add valuations and a sum with a unique smallest valuation has exactly that valuation. In particular a horizontal pair with unequal valuations has a nonzero Euclidean radius whose valuation is their minimum. Dividing by this radius gives entries of nonnegative valuation. These algebraic rules apply even though the choice of branch and positive square root is made over the reals. The [rational input checks](../research/closures/projection_valuation.py) use no floating orbit iterations.

### Finite sites

The cases are 124, 611, 896, 1504, 1725 and 1873. Write $`x_0`$ for the binary64 lift of `(0.317, -0.211, 0.419)`, $`b_n`$ for the nearest site, and $`P_n`$ for horizontal normalization of $`2b_n-x_n`$ with third coordinate zero. The initial squared distances are all distinct. Put $`a=x_0-2b_0`$. The finite checks give

```math
\nu(\beta)\le-50,\qquad
\min_{i,j}\nu((b_i)_j)\ge-59,\qquad
(\nu(a_1),\nu(a_2),\nu(a_3))=(-54,-55,-54).
```

For every pair of distinct sites $`b,c`$ the checked value $`\nu((b-c)\cdot a)`$ is at most $`-100`$. The first projection is regular by the unequal horizontal valuations. For $`n\ge1`$ we claim

```math
\beta^{-n}x_n=a+e_n,\qquad \min_j\nu((e_n)_j)\ge-9.
```

Indeed $`e_1=P_0+\beta^{-1}b_0`$. For the induction step the scaled bisector expression is

```math
2(b-c)\cdot(a+e_n)-\beta^{-n}(\|b\|^2-\|c\|^2).
```

Its leading term has valuation at most $`-99`$, while every error term has valuation at least $`-68`$. Hence no pair ties. The scaled reflection $`2\beta^{-n}b_n-a-e_n`$ still has horizontal valuations $`-54,-55`$. Thus $`P_n`$ exists with nonnegative entry valuations. Adding $`\beta^{-n}(P_n-2b_n)+\beta^{-n-1}b_n`$ to $`e_n`$ preserves the asserted bound. In particular the height has valuation $`-54+n\nu(\beta)`$ at every step, including step zero. **All these heights are distinct.**

### Two circles

Write $`\theta`$ for the nonzero stored tilt. By the Hermite–Lindemann theorem $`t=e^{i\theta}`$ is transcendental over the algebraic numbers. On the rational function field in $`T=t-1`$ use the weighted Gauss valuation

```math
\nu\left(\sum_k c_k T^k\right)=\min_k(\nu(c_k)+10k),
```

extended by subtraction on quotients and then to the radicals. This is the ordinary Gauss valuation after scaling the indeterminate by a power of two. It gives $`\nu(\cos\theta)=0`$ and $`\nu(\sin\theta)\ge10`$ from the Laurent formulas in $`t`$.

Initially the two horizontal valuations differ. Their minimum $`m<0`$ is strictly less than the valuation of the third coordinate, the second circle's radius and all its center coordinates. For the second circle the two planar components before normalization are

```math
x_1-c_1,\qquad (x_2-c_2)\cos\theta+(x_3-c_3)\sin\theta .
```

Exactly one still has valuation $`m`$. The normalization is regular and its coordinates have nonnegative valuation. Every coordinate of the circle projection $`b`$ has valuation strictly greater than $`m`$. Reflection $`2b-x`$ thus preserves the unique horizontal minimum and the first circle projection is regular as well. In $`F(x)=\beta x+\beta P+(1-2\beta)b`$ the same coordinate attains the new unique minimum $`m+\nu(\beta)`$, strictly smaller than $`m`$. This proves the claim by induction. Boundedness in real space in both models follows from the real norm bound below.

## Finite-site obstructions

**No nonempty connected compact invariant set exists in the regular domain of any of these six finite-site maps.** In particular none has a regular fixed point. Moreover, every compact set attracting a neighborhood *within the regular domain* has only finitely many distinct heights, all rational. No entire tail of any of the six archived orbits can lie in such a set. Approach to a finite collection of heights would be compatible with the arithmetic result.

### Excluding a single site

The nearest site is locally constant wherever the nearest site is unique. Hence any connected invariant set there would use a single site forever. We exclude even a bounded full orbit on one branch. Write the site as $`(b,c)`$ with $`b\in\mathbb R^2`$, and put $`B=\|b\|`$, $`w=2b-x_{xy}`$, $`r=\|w\|`$. Bounded past iterates force the height to equal $`z_*=(1-2\beta)c/(1-\beta)`$. The horizontal rule is

```math
w'=b+\beta(1-1/r)w,\qquad R=(B-\beta)/(1-\beta).
```

The supremum of $`r`$ on the orbit is at most $`\max(B+\beta,R)`$, by $`r'\le B+\beta|r-1|`$. Its component along $`b/B`$ has infimum at least $`R`$, by taking infima in $`w'\cdot b/B\ge B-\beta+\beta w\cdot b/B`$.

* For $`R>B+\beta`$ this forces $`w=Rb/B`$. The candidate point has a strictly closer competitor.
* For every remaining branch $`R<B+\beta<2`$, so $`\|x_{xy}-b\|=\|w-b\|\le\beta`$ by the preceding iterate. At height $`z_*`$ squared-distance differences are affine in horizontal coordinates. Adding the gradient norm times $`\beta`$ to the center difference excludes the whole disk on all but one branch.

The [interval checks](../research/closures/projection_sites.py) verify 18 point exclusions, 17 disk exclusions and the following final branch, site 7 in Case 611, with zero-based indexing. Let $`e`$ be the horizontal unit direction to site 1 and $`y=x_{xy}-b`$. The nearest-site inequality gives $`e\cdot y<-0.65`$. We also have $`e\cdot b<-0.8`$, $`0.93<B<0.931`$ and $`0.94<\beta<0.942`$. Thus $`|e\cdot w|<0.3`$ and the perpendicular component has magnitude at most

```math
\sqrt{0.931^2-0.8^2}+\sqrt{0.942^2-0.65^2}<1.2.
```

It follows that $`r<1.3`$. Since $`\beta|r-1|=\|y'\|>0.65`$, we have $`r<0.32`$. The component of $`w`$ perpendicular to **$`b`$** then grows by a factor greater than one uniformly in absolute value. Boundedness forces it to vanish. Writing $`w=t b/B`$, a negative $`t`$ would give $`t'=B+\beta(1+t)>0.32`$. Positive $`t`$ at every step would converge to $`R<0`$ by the scalar recurrence. Both alternatives are impossible.

### Why rational heights are necessary

Suppose a compact $`K`$ satisfies $`F(K)=K`$, stays inside the regular domain and uniformly attracts a neighborhood where iterates are defined. A sufficiently small open ball about each of its points stays in the regular domain forever. Indeed uniform attraction gives a common late cutoff by the positive distance from $`K`$ to the excluded set. Continuity along the finitely many initial steps allows shrinking the ball for those steps. Each image of that connected ball is connected, so the **entire future site sequence** is constant on the ball. A finite subcover of $`K`$ gives finitely many sequences. The shift acts onto that finite set and hence permutes it. All these sequences are purely periodic, and each sequence has a uniquely determined sequence of past symbols.

The recurrence $`z'=\beta z+(1-2\beta)c`$ now has one bounded full solution per sequence. For period $`p`$ its value is

```math
z=\frac{1-2\beta}{1-\beta^p}\sum_{j=1}^p\beta^{j-1}c_{-j}.
```

This proves finiteness and rationality. The argument excludes any proposed regular attracting set with infinitely many heights, independently of its connectedness. It does not exclude disconnected attracting sets with periodic switching, or sets meeting a switch or projection axis.

## What remains true in the presence of singularities

The following almost-everywhere result applies simultaneously to the two-circle and finite-site RAAR maps, [posterior circles](soft-constellations.md), [posterior spheres](soft-sphere/manuscript.md), [canonical spheres](canonical-sphere/manuscript.md) and [posterior torus maps](../results/shape_search_20261121/projection/README.md). It covers single rings, nearest or exponentially blended linked rings, and the affine and quadratic deformations in Cases 409700 and 2298665.

**Proposition.** Almost every real initial point avoids all projection singularities, nearest-site or nearest-ring ties and critical Jacobians at every finite iterate. There is a least compact set attracting all bounded families of such orbits in the sense of uniform distance. A further regularity check is required to infer invariance with equality on the original phase space.

**Proof.** Write $`m`$ for the selected site, first circle projection or Gaussian mean as appropriate. All these maps have

```math
\|F(x)\|\le\beta\|x\|+C,\qquad
C=\beta\sup\|P\|+|1-2\beta|\sup\|m\|,\qquad 0<\beta<1.
```

Both suprema are finite. The deformed surface is a continuous image of a compact torus and blending is convex. Fix any closed centered ball $`D`$ of radius greater than $`C/(1-\beta)`$. Every bounded family enters it in a common finite time if all earlier projections are regular.

Here are details on null sets, since the radial estimate alone cannot control visits to the singular locus. Consider each of the finitely many smooth branch formulas separately, without enforcing its switching inequalities. The exceptional equations are vanishing squared lengths before normalization, equality of competing squared distances and a zero Jacobian determinant. After denominators are cleared each is a real analytic expression in the base variables and finitely many nested square roots. The posterior mean and its derivatives are globally real analytic. For a ring of center $`a`$ with planar projector $`\Pi`$, use the two successive radicals

```math
H^2=\|\Pi(v-a)\|^2,\qquad
J^2=\|v-a\|^2+1-2H.
```

The centerline point is $`a+\Pi(v-a)/H`$, and the squared distance to the tube surface is $`(J-r_{\rm tube})^2`$. This last expression keeps even the exponentials in the blended case analytic in the radicals without divisions. The deformation simply substitutes the polynomial inverse deformation before normalization. For the two-circle case clear any earlier denominator in a later square root by bringing its square under the root.

For each exceptional equation multiply the cleared expression over both signs of the last radical and proceed backwards. An even analytic expression in a radical is analytic in its square, by its even series at zero. Here the remaining radical dependence is polynomial or entire exponential, so the resulting function is real analytic globally, including inputs where an intermediate squared argument on an auxiliary branch might be negative. Zeros on the original regular chart are included among its zeros. Exclude successive vanishing denominators in their order of evaluation.

None of these products is identically zero. To see this take $`x=t w`$ for large positive real $`t`$, with a generic fixed direction $`w`$. Avoid vanishing planar components, ties of leading site scores and, for the nonzero shear, equality of the two squared rescaled horizontal components. The Gaussian mean tends exponentially to the unique maximizing site and its derivative tends to zero. A fixed branch is constant or a circle normalization, the latter with derivative $`O(1/t)`$. Consequently $`v=-tw+O(1)`$. All signed radial lengths in the projection grow linearly and every signed projected point stays bounded with derivative tending to zero. For the quadratic shear the final length grows quadratically. Its normalized direction has derivative $`O(t^{-2})`$ before composition with the inverse shear derivative of size $`O(t)`$. The centerline term still has derivative $`O(1/t)`$.

For linked rings use centers $`0,(1,0,0)`$ and the $`xy,xz`$ planes. In the difference of the two signed squared distances the common quadratic term cancels. The coefficient of $`t`$ is $`\pm2w_x`$ plus a signed combination of the two planar norms and the full norm. It cannot vanish identically, since the latter terms are even in $`w_x`$. Choose the direction off the finitely many zero sets. This also ensures that the losing exponential weight and its derivative in the blend decay exponentially. Thus for every signed branch the Jacobian tends to $`\beta I`$ and all the required nonvanishing tests hold sufficiently far out.

The zero set of a nonzero real analytic function on Euclidean space has Lebesgue measure zero. Off the resulting null set the map is locally a diffeomorphism. A countable cover by inverse charts shows that a preimage of a null set is null there as well. Countably many iterations prove the first assertion.

Let $`U`$ consist of points with no such exception at any forward time. Define

```math
E=\bigcap_{n\ge0}\overline{F^n(D\cap U)}.
```

These nonempty nested compact sets approach their intersection uniformly. The absorbing estimate gives the asserted attraction. Every closed set attracting $`D\cap U`$ contains $`E`$, which proves minimality. If $`E`$ lies entirely in the smooth domain of $`F`$, continuity gives $`F(E)=E`$ by taking limits of consecutive orbit pairs with times tending to infinity. In this case $`E`$ also attracts a neighborhood in the original space. Indeed $`E`$ lies in the interior of $`D`$ and a sufficiently deep closed image in the intersection lies inside the smooth domain. Shrink the neighborhood to guarantee regularity for the finitely many earlier steps. Density of $`U`$ and continuity then put each subsequent image in its corresponding closed image by induction.

Without this last regularity hypothesis there is still a precise continuous invariant object in trajectory space. Take the closure $`X`$ of the actual one-sided histories from $`D\cap U`$ in the compact product $`D^{\mathbb N_0}`$. The shift $`\sigma`$ is continuous and maps $`X`$ into itself. Its nested core $`\bigcap_n\sigma^n X`$ is compact, invariant with equality and uniformly attracts $`X`$. Its time-zero projection is $`E`$, by compactness. This distinction matters at a switch, where limiting histories may have different successors. Almost-everywhere avoidance gives neither a uniform gap from switches nor an all-time proof for a particular archived Gaussian start.

## Reproduction and error accounting

Run from the repository root with Python, mpmath 1.3, NumPy and a C++20 compiler supporting the supplied flags.

```sh
python research/closures/projection.py
python research/closures/projection_cube.py
python research/closures/projection_sites.py
python research/closures/projection_valuation.py
```

The first command rebuilds all three grids from scratch in memory. It accepts `--case 163`, `--case 1483` or `--case 516308`. The C++ process receives the original scalar bits as integers. It requires IEEE binary64, gradual underflow, round to nearest, correctly rounded square root, disabled contraction and no fast math. Python uses outward mpmath intervals for the entries, cycle boxes and long returns. No new cloud or precomputed occupancy array is needed.

* **Grid closure.** Starting with cells covering the entry box and any specified rectangles, visit every added cell once. Test a closed dyadic source box by enclosing its image and padding each coordinate by $`10^{-10}`$ before flooring on the dyadic grid. If all addressed cells are occupied, accept. Otherwise subdivide into eight children up to two levels, then insert every missing cell. An unresolved denominator or weight bound triggers further subdivision, with failure if the extra budget is exhausted. No unresolved source is discarded. The guard $`|x_i|<20`$ leaves the rounding cost of padding below $`10^{-14}`$, so the retained margin exceeds $`2^{-35}`$. The counts satisfy eight times the leaves equals seven times the evaluations plus the initial number of tree roots, one per occupied box.
* **Elementary intervals.** Each arithmetic endpoint is widened by one adjacent binary64 number. Normalized components use monotonicity of $`u/\sqrt{u^2+d}`$ in $`u`$ and the sign-dependent monotonicity in $`d\ge0`$. The direct map enclosure is intersected with its algebraic regrouping using $`m=(v+x)/2`$. The scalar difference $`1/2-\beta`$ is exactly representable. The special posterior bounds below use explicit padding instead of endpoint rounding at every operation.
* **Relative logits.** For a box with endpoints $`l,h`$ use a single reference site $`k`$, scoring $`H_i=q b_i\cdot(l+h-b_i)`$. The log weight ratio lies within $`q\sum_j|b_{ij}-b_{kj}|(h_j-l_j)`$ of $`H_i-H_k`$. With four sites, $`|b_{ij}|\le2`$, $`q\le10`$ and the coordinate guard, the expanded absolute sum is at most $`2\cdot3\cdot2\cdot42\cdot10+3\cdot4\cdot40\cdot10<10^4`$. Each term has fewer than 40 rounding factors, including the reciprocal. With unit roundoff $`2^{-53}`$ their combined absolute error is below $`5\cdot10^{-11}`$. The pad is $`10^{-8}`$.
* **Exponentials.** Below −40 the range $`[0,5\cdot10^{-18}]`$ suffices. For $`-40\le t\le8`$ use the degree-11 Taylor polynomial at $`t/512`$ in nested form, followed by nine squarings. The Taylor remainder is at most $`e^{5/64}(5/64)^{12}/12!<2\cdot10^{-21}`$. At most 33 rounding factors per term and absolute coefficient sum below 1.09 give initial relative error below $`5\cdot10^{-15}`$. After squaring the relative error is below $`4\cdot10^{-12}`$, covered by $`10^{-10}`$ padding.
* **Posterior extrema.** The reference weight is one. For each coordinate the minimum of the weighted mean on independent weight intervals is attained by choosing upper weights on a prefix of ascending site coordinates and lower weights elsewhere. Indeed the derivative sign is the sign of the coordinate minus the mean. Use descending order for the maximum. All endpoints are below 3000. Incremental sums of lower values and upper-minus-lower corrections have expanded absolute sums at most 72,000 for the numerator and 36,000 for the denominator. With fewer than 20 rounding factors per term, errors are below $`2\cdot10^{-10}`$ and $`10^{-10}`$, respectively. The exact denominator is at least one and the absolute mean at most two, so $`10^{-9}`$ covers the resulting quotient error. The pair-probability denominator has a separate $`10^{-8}`$ pad. Subnormal absolute errors are negligible in these bounds, even allowing $`10^{-300}`$ additional absolute error at each padded stage.
