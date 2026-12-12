# Trapped sets and expanding subsystems in reflection maps

**Case 489 has a regular connected attractor with positive topological entropy.**
A neighborhood of the displayed start enters its trapping box by the third iterate.
A second basin leads to a fixed point. Each of the 33 archived starts is certified
to enter one of these two regions. The [Case 516308 and Case 1483 traps](projection-closures.md)
also contain positive-entropy invariant subsystems.

[Case 301027](frontier-projection-scroll.md) has positive entropy on the
attracting core reached by the archived start. The
[new trapped branches in Cases 29 and 370279](frontier-product-constellation.md)
also give positive entropy. In both of those maps a separate expanding
set is excluded from all regular attractors.

For the twelve expanding examples in the table there are compact invariant sets with positive
entropy and **uniform expansion in every direction**. None of these particular
sets attracts a neighborhood. In all twelve cases arbitrarily close initial conditions
reach a projection singularity in finite time. This also excludes the certified
points from *any* regular attracting set and its open basin in those maps.
A separate irregular component could still exist. Exact equality between a
plotted cloud and an invariant set does not follow from these certificates.

| Case | Geometry | Loop lengths | Entropy exceeds (nats per iterate) | Steps to a singular input from the base |
| --- | --- | ---: | ---: | ---: |
| Case 489 | Product, arches | 1, 47 | 0.0603 | Regular trap |
| Case 516308 | Torus, domed veil | 5, 75 | 0.0274 | Regular trap |
| Case 1483 | Circle pair | 5, 163 | 0.0158 | Regular trap |
| Case 6 | Product | 2, 50 | 0.0478 | 48 |
| Case 7 | Product | 2, 42 | 0.0541 | 48 |
| Case 29 | Circle | 6, 306 | 0.00946 | 330 |
| Case 988 | Product | 1, 6 | 0.2509 | 4 |
| Case 301027 | Torus, nested scrolls | 10, 103 | 0.01767 | Regular trap |
| Case 370279 | Torus | 7, 224 | 0.01144 | 259 |
| Case 394727 | Torus | 2, 104 | 0.0279 | 114 |
| Case 409700 | Affine torus | 2, 462 | 0.00877 | 560 |
| Case 1291273 | Nearest linked torus | 1, 14 | 0.1436 | 13 |
| Case 2189166 | Blended linked tori | 1, 141 | 0.0259 | 119 |
| [Case 2298665](frontier-projection-gate.md) | Quadratic shear | 2, 1092 | 0.00434 | 1530 |
| Case 6583985 | Torus | 2, 112 | 0.0264 | 118 |
| Case 6616162 | Torus | 2, 106 | 0.0275 | 122 |

For every row with lengths $`s,L`$, the [exact least periods of its coded
subsystem](#exact-spectra-of-the-sixteen-subsystems) are $`s,L`$ and
all $`ms+nL`$ for positive integers $`m,n`$. Thus the arches trap
has every period from 47 and the domed veil trap has all multiples
of five from 75. In each row the coded subsystem has exact entropy
given by $`e^{-sh}+e^{-Lh}=1`$. The decimal bounds in the table
are strict. An ambient attracting set may also have other periods
and higher entropy.

The last column counts defined forward steps from **one** certified point in
the base ball to a state where the next step is undefined. These times do not
refer to the displayed starts. The Case 29 and Case 370279 rows
describe the expanding sets. Their other branch graphs and their
distinct entropy bounds appear in the [trapped-branch study](frontier-product-constellation.md).

## Exact maps and verification

Run `python research/closures/product.py` from the repository root with
Python 3.11 or later and `python-flint==0.9.0`. The [verifier](../research/closures/product.py)
reads the [branch proposals](../records/product-branches.json) and the original
parameter files. All tests are strict inequalities in Arb ball arithmetic at
220 bits, increased to 800 for the cohort iterations. Approximate coordinates
in the proposals only initialize the enclosures.
For Case 2298665 also run the [separate singularity verifier](../research/frontier/projection_gate.py)
as described in the [quadratic shear proof](frontier-projection-gate.md).
For the exact spectra also run
`python research/frontier/product_constellation.py` to check short
phases and saddle determinants.

The product maps use the binary64 levels and parameters from the
[alphabet cases](../results/product-alphabet/selected-summary.json) and the
[high-order cases](../results/product-highorder/selected-summary.json).
Case 29 uses the hexadecimal parameters and sites in the
[soft constellation run](../results/soft-constellations/runs/soft-constellation-long01/report.json).
For the [projection cases](../results/shape_search_20261121/projection/README.md),
[three-rate cases](../results/shape_search_20261121/projection/three/README.md)
and [deformations](../results/shape_search_20261121/extension/projection/README.md)
the verifier reads the corresponding `case-*.json` and lifts the recorded
`inv_tau`, sites and other parameters exactly from binary64. The dynamics
then use real arithmetic.

With $`q=1/\tau`$, the posterior mean $`m`$ gives each site $`a`$ a weight
proportional to $`\exp(-q\|x-a\|^2)`$. Differentiation gives
$`Dm=2q\,\mathrm{Cov}(a)`$. The product alphabet has independent coordinates.
The common update and its derivative are

```math
V=2m-x,\qquad
F(x)=\beta(x+P(V))+(1-2\beta)m,\qquad
DF=\beta[I+DP(V)(2Dm-I)]+(1-2\beta)Dm.
```

For products, $`P(v)=v/\|v\|`$. For Cases 29, 1483 and circular tori let
$`\rho=\sqrt{v_1^2+v_2^2}`$, $`c=(v_1,v_2,0)/\rho`$, $`\ell=\|v-c\|`$
with the circle projection equal to $`c`$. For tori define
$`u=(v-c)/\ell`$. With tube radius $`r`$,

```math
P=c+ru,\quad H=Dc=\frac{\mathrm{diag}(1,1,0)-cc^\top}{\rho},\quad
DP=H+\frac{r}{\ell}(I-uu^\top)(I-H).
```

For the torus the squared distance is $`a=(\ell-r)^2`$ with gradient $`2(\ell-r)u`$.
For the second linked ring translate the center to $`(1,0,0)`$ and exchange
the second and third axes. The nearest rule compares squared distances
strictly. The blended rule averages projections with weights proportional
to $`\exp(-a/\kappa)`$, including their derivatives in the Jacobian.
A deformation replaces the projection by $`\Phi P\Phi^{-1}`$ with
$`\Phi(x,y,z)=S(x,y,z+w(x^2-y^2))`$ for the archived diagonal scale $`S`$.
All certified regular steps check that the required denominators stay
positive and that any nearest-ring choice stays unambiguous.

In [Case 1483](../results/raar-circles/render/analysis.json) the same
reflection update uses the projection onto a second circle in place of
the posterior mean. Lift all six parameters from binary64, including
the tilt $`\theta`$, and use exact trigonometric functions. For the
second center $`b`$, radius $`R`$, $`e=(0,\cos\theta,\sin\theta)`$
and $`H=\mathrm{diag}(1,0,0)+ee^\top`$ set

```math
v=H(x-b),\qquad u=v/\|v\|,\qquad m=b+Ru,\qquad
Dm=\frac{R}{\|v\|}(H-uu^\top).
```

## The arches

For Case 489 put

```math
U=[0.56,1.02]\times[-1.21,-0.19]\times[-0.41,-0.01].
```

On this box $`\|V\|^2>1/10`$ and every coordinate of $`F(U)`$ lies more
than $`0.002`$ from the corresponding faces, on the inside. To verify these
bounds, subdivide each coordinate interval into 2,400 equal parts.
On each part, bound the marginal mean by its endpoint values using
$`m_i'=2q\,\mathrm{Var}(a_i)\ge0`$. Enclose $`v_i=2m_i-x_i`$ and
$`t_i=\beta x_i+(1-2\beta)m_i`$. Bound the range of $`v_i^2`$ over the
whole coordinate by the hull over its parts. For a part in coordinate
$`i`$, the remaining sum $`b=\sum_{j\ne i}v_j^2`$ has a positive lower bound.
Use the extrema of

```math
F_i=t_i+\beta\,\frac{v_i}{\sqrt{v_i^2+b}}
```

by monotonicity of the fraction in $`v_i`$ and the sign of its derivative
in $`b`$. These one-dimensional enclosures cover the entire box.

The nested images $`F^j(U)`$ are compact, connected and nonempty. Their
intersection $`A`$ is compact, connected and forward invariant. Every point
of $`A`$ has a preimage in $`A`$ by intersecting the nested compact sets
of its preimages in $`F^j(U)`$. Compactness also implies that every
neighborhood of $`A`$ eventually contains all the images, giving uniform
attraction on $`U`$. Strict inclusion makes $`U`$ a neighborhood of $`A`$.

Both the exact decimal start $`(0.317,-0.211,0.419)`$ and its binary64
version enter the interior by step 3. In the archived
[cohort](../results/product-alphabet/runs/product-alphabet-cohort01/report.json),
the zero-based indices 0, 1, 5, 8, 9, 12, 13, 16, 17, 21, 25, 29 and 32
enter the box by step 6. The other 20 enter a disjoint closed Euclidean ball
of radius $`0.001`$ by step 36, centered at

```math
p=(-0.6808918162,-0.3233120860,-0.0340069138).
```

The derivative norm there is bounded by $`Q<0.83`$ and
$`\|F(p)-p\|+0.001Q<0.001`$. The contraction theorem gives a unique fixed
point in the ball attracting the entire ball. Each entrance is strict, so
the same classifications hold on neighborhoods of the individual starts.

### Two-sided orbits in the trap

Use the 47 affine boxes $`X_i=c_i+G_i[-1,1]^3`$ of the branch file, all
inside $`U`$. Allow the edge from 0 to itself and the cycle
$`0\to1\to\cdots\to46\to0`$. For each edge from $`i`$ to $`j`$ write

```math
h(z)=G_j^{-1}(F(c_i+G_i z)-c_j),\qquad
R_k=|h_k(0)|+\sum_{\ell=1}^3
\sup_{z\in[-1,1]^3}|D_\ell h_k(z)-d\,\mathbf{1}_{k=\ell=1}|.
```

Take $`d`$ to be the midpoint of the enclosure for $`D_1 h_1`$ on the cube.
The verifier bounds the three rows and checks

```math
R_1+1<|d|,\qquad R_2<1,\qquad R_3<1.
```

For any allowed bi-infinite path, put $`z_n=(u_n,v_n,w_n)`$ in the cube
at time $`n`$. Define a simultaneous update on sequences by using the
edge at time $`n`$ to set

```math
\tilde u_n=u_n+(u_{n+1}-h_1(z_n))/d,\qquad
(\tilde v_{n+1},\tilde w_{n+1})=(h_2(z_n),h_3(z_n)).
```

The row bounds and the mean value theorem put every component in the cube.
The same estimates give a Lipschitz constant strictly below one in the
supremum norm, uniformly over the finite edge set. The sequence space is
complete. Its fixed point realizes the path as an orbit with a full past
in $`U`$, hence in $`A`$. At box 19 the second physical coordinate is
below $`-0.68`$. At every other box it exceeds $`-0.64`$. This marker
separates the long loop from any sequence of short loops.

## Domed veil

For Case 516308 use the [projection trap](projection-closures.md) and its
[grid verifier](../research/closures/projection.py) in addition to the
branch verifier. The same row inequalities and sequence contraction as for
the arches hold for a graph on 79 boxes. The two loops are

```math
0\to1\to2\to3\to4\to0,\qquad
0\to5\to6\to\cdots\to78\to0.
```

The base box lies within Euclidean distance $`10^{-8}`$ of the archived
[period-five center of unstable index one](../results/shape_search_20261121/projection/cycles/cycles-516308.json).
The grid certificate includes its max-norm neighborhood of radius $`10^{-5}`$.
Each allowed bi-infinite path visits the base infinitely often in the past.
Forward invariance of the grid puts the entire orbit in the trap, hence in
the intersection of its forward images. The first coordinate of box 25
has a gap exceeding $`0.018`$ from the first coordinate of every other box.
It marks the long loop.

## Circle pair

Case 1483 has the same row bounds for 167 boxes. The two loops run
from box 0 through boxes 1 to 4, or through boxes 5 to 166, then back
to 0. The base box lies within Euclidean distance $`3\cdot10^{-6}`$
of the [period-five center](../records/projection-circle-cycles.json).
The [projection verifier](../research/closures/projection.py) checks
its inclusion in the trap via a max-norm neighborhood of radius
$`10^{-5}`$ around that center. The previous full-past argument applies.
Box 39 has a first-coordinate gap greater than $`0.4`$ from all other
boxes. These returns also yield **every least period from 816**.

## Nested scrolls

Case 301027 has the same row bounds for 112 boxes. Its two paths from
box 0 back to 0 pass through boxes 1 to 9, or 10 to 111, respectively.
The second coordinate of box 63 has a gap exceeding $`0.2`$ from every
other box. This construction gives positive entropy and **every least
period from 1031** on a regular invariant subsystem. The
[torus return verifier](../research/frontier/projection_scroll.py)
checks that box 0 lies inside the max-norm neighborhood of radius
$`2^{-16}`$ about the admitted period-ten seed. Every full coded
history visits this box arbitrarily far back. The
[attractor proof](frontier-projection-scroll.md) therefore places
the subsystem inside the attracting core of the archived run.

### Why the coded subsystems themselves cannot attract

For each of these four box graphs consider the set of all points at
time zero on the constructed bi-infinite orbits. This set is compact.
Indeed from any sequence of such orbits, pass to a diagonal subsequence
with convergent states and eventually constant labels on each finite
time window. The limiting labeled orbit is admissible and satisfies the
same equations by continuity. The set maps onto itself by time shift.

A finite window of marker visits partitions the set into disjoint compact
classes, since the marker has a positive gap from all nonmarker boxes.
There are arbitrarily many nonempty classes as the window grows. For
example, paths with exactly one long loop have an arbitrary marker time.
If this compact set attracted a neighborhood uniformly, cover it by
finitely many connected closed balls inside that neighborhood. Choose a
window with more classes than balls. For all sufficiently large times
the images of the balls lie in the union of disjoint open neighborhoods
of the classes. Each connected image meets at most one class, contradicting
that their union still covers the invariant set. This argument concerns
only the coded points. The ambient attracting sets in all four cases
are strictly larger.

## Expanding returns

For the remaining cases the branch file specifies an invertible matrix
$`B`$ and a base ball $`S=D(c,R)`$ in its coordinates, where
$`D(x,r)=\{x+Bu:\|u\|_2\le r\}`$. The center can be refined by midpoint
Newton iteration on $`F^s(c)-c`$. No claim depends on it being an exact
periodic point.

### Inverse test

For $`f=F^s`$ or $`f=V`$ enclose $`M=B^{-1}Df\,B`$ over the entire
trial ball $`D(x,r)`$ using a containing coordinate cube. Let $`C`$ be a
point approximation of the inverse at the center. For the target
$`D(y,\delta)`$ verify

```math
Q=\sup\|I-CM\|_2<1,\qquad
\|CB^{-1}(f(x)-y)\|_2+\|C\|_2\delta+Qr\lt r.
```

Here and below matrix norms use the upper bound
$`\|L\|_2\le\sqrt{\|L^\top L\|_\infty}`$. For every target point $`w`$
the map $`u\mapsto u-CB^{-1}(f(x+Bu)-w)`$ contracts the closed ball
strictly into itself. The first inequality implies invertibility of $`C`$
and of the derivative. The fixed point therefore gives a regular inverse
branch with Lipschitz constant at most $`\|C\|_2/(1-Q)`$ in the chart.
The estimates also bound the derivative of this inverse branch.

### Constructing the invariant set

The short inverse $`g`$ of $`F^s`$ sends $`S`$ strictly inside itself.
The long inverse $`h`$ follows $`n`$ inverse steps of $`F^s`$ through
balls $`D_0=S,D_1,\ldots,D_n`$, mapping each ball into the interior of
the next with $`D_n\subset\mathrm{int}(S)`$. The product of its derivative
bounds is $`b<1`$ and the short branch has bound $`a<1`$. Each branch
preserves the base in inverse time.

For every infinite word in these branches the images of $`S`$ under
successive prefix compositions are nested with diameter tending to zero.
Their limit points form a compact set $`K_0=g(K_0)\cup h(K_0)`$ by
continuity of the coding. Add the intermediate forward iterates to obtain

```math
K=\bigcup_{j=0}^{s-1} F^j(g(K_0))\ \cup\
  \bigcup_{j=0}^{sn-1} F^j(h(K_0)).
```

Then $`F(K)=K`$. At multiples of $`s`$ starting in $`K_0`$, the marker ball
$`D_1`$ occurs one block before the end of each long loop, except for Case 29, where
the marker is the second inverse ball two blocks before the end. The verifier
separates this ball from every other $`D_i`$ including $`S`$ by a strict
coordinate gap in the chart. For each remaining phase $`1\le j\lt s`$, the verifier also separates
the marker from $`F^j(D_i)`$ for every $`i`$. Thus the marker occurs
exactly once in the long loop and never in the short loop.

Every complete forward loop expands all tangent vectors by at least
$`1/\max(a,b)`$ in chart norm. The finitely many partial loops have
uniformly bounded inverse derivatives by compactness and the inverse
test. Norm equivalence therefore gives, uniformly on $`K`$,

```math
\liminf_{m\to\infty}\frac1m\log \sigma_{\min}(DF^m)
\ge \frac{-\log\max(a,b)}{sn}>0.
```

For example, push forward fair Bernoulli measure by the coding. Sum its
images during each loop up to but excluding its endpoint, then divide by
the mean loop length. Shift invariance makes the sum telescope under
$`F`$, yielding an invariant probability with all three rates positive.
No positive-volume basin for that measure is claimed.

### Why these expanding sets do not attract

In all twelve cases $`a^3+b^3<1`$. The level-$`k`$ prefix images cover
$`K_0`$ with total volume bounded by $`\mathrm{vol}(S)(a^3+b^3)^k`$
in chart coordinates. Thus $`K_0`$ and its finitely many smooth forward
images have zero volume. In particular $`K`$ has empty interior.

If $`K`$ attracted a neighborhood uniformly, choose $`m`$ with
$`\|(DF^m)^{-1}\|<1/2`$ on $`K`$. By local inversion and compactness
there is a common small $`\delta>0`$ such that $`F^m`$ maps each ball
of radius $`\delta`$ centered at $`x\in K`$ over the ball of the same
radius about $`F^m x`$. Indeed the local inverse branches have derivative
norm below one on uniformly small target balls by a finite cover.
Take the initial ball inside the attracting neighborhood. Its iterated
images cover balls of fixed radius with centers in $`K`$. Passing to a
convergent subsequence of centers, uniform attraction would put an open
ball inside $`K`$, a contradiction.

## Singular escapes

In eleven cases the original verifier first solves
$`V(x)=v_*`$ by the inverse test with a singleton target. In particular,
$`DV(x)`$ is invertible. It then pulls the solution back through the
specified regular inverse steps of $`F^s`$ to a point $`y\in S`$.
In Case 2298665 the [additional proof](frontier-projection-gate.md)
puts such a point in the same base ball with 1,530 regular steps
before the singular input.

* For products the target is zero. Normalization has different limits
  along distinct rays.
* For Case 29 the target lies on the vertical axis of the circle.
  Different azimuths give distinct limits.
* For single, affine and quadratically sheared tori it lies on the first ring's axis in
  undeformed coordinates. The radial part of the projected position
  has strictly positive length since the tube radius is less than one.
  Approaching from distinct azimuths gives distinct limits.
* For Case 1291273 the target $`(15/17,-8/17,0)`$ lies on the first
  centerline. The distance between the two centerlines is at least one.
  Indeed for $`(x,y,0)`$ on the first circle the squared distance to
  the second is $`y^2+(|x-1|-1)^2=1`$. The tube radius is less than
  one half, so the first ring is strictly nearer locally. Different
  normal directions give different limits.
* For Case 2189166 the target lies on the second axis at
  $`(1,1.8736245415138386,0)`$. The first projection is regular there.
  The second has a strictly positive limiting blend weight and different
  limits along distinct azimuths.

Local invertibility of $`V`$ makes these distinct limits accessible from
the state space. Thus the singularity is nonremovable. Applying arbitrarily
long inverse prefixes of each code to $`y`$ gives initial conditions
converging to the coded point, each with a finite singular forward orbit.
The same holds for intermediate images by continuity on finite regular
prefixes. Every neighborhood of every point of $`K`$ therefore contains
an initial condition for which forward iteration fails. No such point
can lie in an open basin requiring all forward iterates to be defined.

The [stronger obstruction](frontier-projection-gate.md#the-obstruction-survives-removal-of-exceptional-starts)
applies to all twelve cases even if one tests uniform attraction
only on permanently regular starts. A closed set attracting such
starts uniformly in a neighborhood of a coded point must contain
an open neighborhood of a singular input.

## Entropy from the markers

Write the two lengths as $`s,L`$. Let $`N_m`$ count the words of total
duration $`m`$. Summing first over the number of loops gives

```math
\sum_{m\ge0} N_m z^m = \sum_{k\ge0} (z^s+z^L)^k .
```

Let $`h_*>0`$ solve $`e^{-s h_*}+e^{-L h_*}=1`$. At $`z=e^{-h_*}`$
the right side diverges. Therefore $`\limsup N_m^{1/m}\ge e^{h_*}`$.
Extend each word by short loops, in both directions for the box graphs.
Distinct words of equal duration differ at some marker time before the
end of the word. The compact marker and nonmarker regions have a fixed
positive separation. These orbits thus form separated sets in the
definition of topological entropy. The entropy is at least $`h_*`$.
The verifier checks that the exponential sum is strictly larger than one
at every tabulated lower bound.

For the least-period claim repeat one long loop followed by $`k`$ short
loops. The contraction on sequences gives a unique realization for the
specified periodic path in each box graph. Its translate by the word length is
another realization, so they agree. In the expanding cases, the inverse
composition for the word has a fixed point in the base by contraction,
also giving a periodic orbit. In all cases the marker is visited once
in the word. A proper subperiod would force more visits within the same
word, proving the asserted least period.

For Case 1483 and any integer $`m\ge816`$, choose $`b\in\{1,2,3,4,5\}`$
so that $`m-163b`$ is divisible by 5. This is possible since 163 and 5
are coprime. The difference is positive. Repeat $`b`$ consecutive long
loops followed by $`(m-163b)/5`$ short loops. In this periodic orbit the
marker gaps include exactly one gap longer than 163 per word. Its unique
position excludes every proper subperiod.

For Case 301027 the same argument applies with lengths 10 and 103.
For $`m\ge1031`$ choose $`1\le b\le10`$ such that $`m-103b`$ is
divisible by 10. The difference is positive. Repeat $`b`$ long loops
followed by $`(m-103b)/10`$ short loops and distinguish the unique
marker gap longer than 103.

## Exact spectra of the sixteen subsystems

For a row with lengths $`s,L`$, take the graph of two loops of these
lengths sharing one base vertex. When $`s=1`$ the short loop is a
self-edge. Write $`Y`$ for the coded subsystem in that row. The
dynamics on the space of all two-sided histories in $`Y`$ are
conjugate to the shift on bi-infinite graph paths.

The [additional verifier](../research/frontier/product_constellation.py)
checks that distinct phases of the short loop have max-norm gap
above 0.06. It compares all pairs among the first $`s`$ boxes in a
box graph, or among $`S,F(S),\ldots,F^{s-1}(S)`$ in an expanding
example. The latter enclosures start with the entire coordinate
cube enclosing $`S`$. At length one this comparison is vacuous.
The marker and the phase gaps now recover the full path from a
history as in the [general argument](frontier-product-constellation.md#full-histories-and-markers).

For a box graph the contraction on sequences realizes every path
uniquely. For an expanding example, at each base time read the right
infinite sequence of loops to obtain the unique coded point of
$`K_0`$. Successive choices are consistent by the inverse branch
identities. Insert the intermediate steps to obtain the orbit.
Continuity follows from uniform diameter decay of prefix images.
Every state of $`K`$ occurs in such a history since any future code
can be extended to the left. Compactness then realizes every full
history by shifting realizations from successively earlier times,
as in the box graph case.

The [period and entropy argument](frontier-product-constellation.md#markers-and-periods)
therefore gives

```math
\begin{aligned}
 \mathrm{Per}_{\min}(F|_Y)
   &=\{s,L\}\cup\{ms+nL:m,n\ge1\},\\
 h_{\mathrm{top}}(F|_Y)&=h_*,\\
 \#\mathrm{Fix}(F^j|_Y)&=sN_{j-s}+LN_{j-L}\quad(j\ge1),
\end{aligned}
```

with $`N_0=1`$ and $`N_j=0`$ at negative indices. For example the
Case 1483 subsystem contains every least period from 816. Indeed
$`5`$ and $`163`$ are coprime. Every integer $`k>5\cdot163`$ has a
representative $`163n`$ of the same residue modulo five with
$`1\le n\le5`$, leaving a positive multiple of five.

On the four trapped box graphs the verifier also checks
$`|\det DF|>0.001`$ on every box. Since finitely many strict row
bounds hold, a common $`q\lt1`$ satisfies the
[cone inequalities](frontier-product-constellation.md#uniform-saddle-estimates).
Every full history in these four subsystems carries a uniformly
hyperbolic splitting with one expanding direction. In particular
all their periodic points are saddles. For the other twelve rows
all three directions expand as shown above.
