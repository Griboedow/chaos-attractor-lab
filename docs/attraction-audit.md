# Which old portraits have an attraction proof?

[Find a portrait](#case-index) · [Results and replay commands](closures.md) · [Three planar traps](#three-planar-traps) · [Motion away from rest](#motor-motion-away-from-rest) · [Optimizer bounds](#two-scalar-optimizers) · [Recruitment and other flows](attraction-extensions.md) · [Main index](../README.md)

A finite plot does not specify a unique closed invariant set. The table names
the mathematical object in each result. A compact attracting **set** can
contain sinks, saddles and a chaotic subsystem all at once. A theorem about
that set leaves room for a different answer about a particular irregular cloud.

Here attraction means uniform approach from a neighborhood to a nonempty
compact set invariant with equality. A global attractor attracts every
bounded subset of the stated domain. For a strict trap we take the intersection
of its nested forward images, using the [compactness argument](attraction-extensions.md).
The pinched graphs have a separate, almost-everywhere interpretation.

- **Proved** identifies the particular attracting object. **Trapped** proves an attracting set at those parameters while leaving its identification with the pictured component open.
- **Open** records a missing proof. **Excluded** rules out neighborhood attraction for the named object. **Comparison** marks a transported curve or projected observation.
- **Entropy** gives a positive lower bound on the attracting set. **Separate** locates chaotic dynamics without inferring chaos of the pictured attractor. **Regular** here denotes periodic motion, translation or the stated zero typical exponent.

## Three planar traps

**Cases 1723, 14725 and 11450.** At the exact archived binary coefficients,
each [cyclic polynomial](../results/wow_search_20261122/symmetry/README.md#the-map-and-parameters)
has a **connected attracting set disjoint from zero that meets every ray from zero**.
The basin includes a neighborhood of the displayed start. Thus not even a very
long finite cycle could be this whole set. The [return certificates](#two-return-paths-inside-each-trap) prove positive
entropy on all three sets.

| Case | Cell side | Radius bound | Closed squares | Components of trap | Components of limit |
| --- | ---: | ---: | ---: | ---: | ---: |
| 1723 · web | 1/512 | 3/2 | 270,024 | 1 | 1 |
| 14725 · octagon | 1/2048 | 1 | 1,558,318 | 3 | 1 |
| 11450 · loop chains | 1/256 | 3/5 | 14,453 | 5 | 1 |

**Interval proof.** Run `python tools/verify_planar_icons.py` with NumPy and
SciPy. The [checker](../tools/verify_planar_icons.py) reads the [hexadecimal coefficients](../results/wow_search_20261122/symmetry/numerics.json)
and the first seed. No stored trajectory or external cache is needed. Write

```math
D=\lambda+i\omega+(\alpha+i\delta)|z|^2+\beta\mathrm{Re}(z^n),\qquad
F(z)=Dz+\gamma\bar z^{n-1}+\eta\bar z^{2n-1}.
```

Start with the squares covering the initial point, including one unit of
slack at denominator $`Q=2^{24}`$. At each new square, enclose the entire
image in a rectangle, enlarge the rectangle by $`1/Q`$ in each coordinate and
add all squares needed to cover it. The finite computation terminates at the
counts above. Therefore the union $`D_0`$ contains both the seed and $`F(D_0)`$
in its interior.

For a square of half-width $`s`$ the checker evaluates the value and two
coordinate derivatives at its center. For each output coordinate it adds
a symmetric margin using upper bounds on

```math
s(|F_x|+|F_y|)+s^2\sum_{j+k\ge 2}
 |a_{jk}|(j+k)(j+k-1)R^{j+k-2},
\qquad F=\sum a_{jk}z^j\bar z^k .
```

Here the first absolute values are taken on the appropriate real or imaginary
part. Leibniz's rule bounds the second directional derivative on the entire
square by the sum, since each factor has directional derivative of modulus
one in any unit direction. Taylor's factor 1/2 cancels the 2 in the squared
half-diagonal. Each square passes the radius test $`|z|\le R`$. Endpoint
products use signed 64-bit integers with outward division by $`Q`$. The
checker restricts each operand to $`128Q`$, so products are at most
$`2^{62}`$ in magnitude.

The components of the closed union allow corner contacts. By continuity
each component has exactly one successor, identified using one cell.
In the checker's enumeration the three successor lists are
`[1]`, `[1,1,2]` and `[1,4,1,3,2]`. All components thus enter a single
invariant component in finitely many steps. Taking nested images of that
component thus gives the same limit, proving connectedness.

The missing squares containing zero cannot reach the exterior by edge
adjacency. The oriented boundary edges of that finite missing component lie in
$`D_0`$ and form closed walks with total winding one around zero. Indeed,
sum the oriented cell boundaries, cancel common edges and evaluate the index
at a nearby interior point off the grid lines. The boundary avoids zero, so
the index there is unchanged. At least one walk has nonzero winding.

For the web, the enclosure of $`F(z)\bar z`$ avoids the nonpositive real
ray on every square. For the other two maps it lies in the open left
half-plane. Thus $`F(z)/z`$ has a continuous argument on the union in
each case, and the winding survives every forward iterate. Every nested
image therefore meets each closed ray. Compactness passes this property to
the intersection, which excludes zero. The radial projection is Lipschitz
there, so its Hausdorff dimension is at least one.

### Two return paths inside each trap

A second calculation proves **positive topological entropy on all three
attracting sets**. For each polynomial there are two finite lists of
parallelograms. After following either list, a trajectory can follow either
list again. All parallelograms lie inside the grid trap.

| Case | Lengths $`m,k`$ | Verified transitions | Entropy per iterate, strictly above |
| --- | ---: | ---: | ---: |
| 1723 | 1, 37 | 40 | 0.072 |
| 14725 | 37, 150 | 189 | 0.0086 |
| 11450 | 56, 616 | 674 | 0.003 |

**Construction and verification.** The [packet](../records/planar-returns.json)
gives the center $`z`$ and two column vectors $`u,v`$ of each parallelogram
as six integers divided by $`10^{18}`$. To find candidates, refine short
near-returns by Newton iteration, join two nearby periodic itineraries,
extend the shorter motion on both sides of the excursion, then refine by
multiple shooting. Transport the first direction forwards by the derivative
and the second backwards. Adjust widths to allow both transitions at each
junction. These numerical choices only propose boxes.

Use $`z+xu+yv`$, $`|x|,|y|\le1`$, as source coordinates. In each target
frame write the image as $`(X(x,y),Y(x,y))`$. For every arrow the checker
proves that $`|Y|<1`$ throughout the square and that the two faces
$`x=\pm1`$ map strictly beyond opposite ends of $`[-1,1]`$ in $`X`$.
The value and derivative at the center are exact Gaussian rationals.
We bound the Taylor error by half the same second-derivative sum as above
times $`(\|u\|+\|v\|)^2`$, using the enlarged radius
$`\|z\|+\|u\|+\|v\|`$. Cramer's rule gives the target coordinates, with
each cross-product error bounded by the error norm times the norm of the
other target column. Integer square roots rounded upwards suffice for all
these norm bounds.

**Realization.** For a closed route of length $`n`$, use one square per
time modulo $`n`$. On their product impose the equations

```math
\sigma_i\big(X_i(x_i,y_i)-x_{i+1}\big)=0,\qquad
y_i-Y_{i-1}(x_{i-1},y_{i-1})=0.
```

Choose $`\sigma_i`$ from $`\{1,-1\}`$ to give positive sign on $`x_i=1`$.
Each equation is negative on its lower face and positive on its upper
face. Thus there is a simultaneous zero. Indeed, subtract the vector of
left sides, clamp each coordinate to its interval and apply Brouwer's
fixed point theorem. The strict face signs exclude boundary fixed points.
The resulting periodic orbit stays in the trap, hence belongs to every
nested image. A period dividing $`n`$ suffices.

**Counting.** The two initial parallelograms are disjoint by strict
projection bounds. Two distinct concatenations of equal total length
therefore separate by a uniform positive distance at the first differing
choice. For each tabulated $`h`$, put $`b=1-h+h^2/2-h^3/6`$. The checker
verifies $`b^m+b^k>1`$. Since $`0<b\le e^{-h}`$, there is an $`s>h`$
with $`e^{-sm}+e^{-sk}>1`$. Summing $`e^{-sn}`$ over concatenations of
exactly $`j`$ lists gives a total above one. Among at most $`jk`$ possible
lengths some $`n\ge jm`$ has at least $`e^{sn}/(jk)`$ separated initial
points. Taking the upper exponential growth rate gives entropy at least
$`s`$ on the attracting set. This does not establish transitivity or
describe the statistics of the selected initial orbit.


## Motor motion away from rest

For the [row equations](motor-rows-source-audit.md) with $`N\ge2`$,
$`\rho>0`$, $`r>1+\rho`$ and arbitrary $`b`$, there is a **connected compact
attracting set without equilibria**. Its basin is precisely the complement
of the plane $`X=0,\ s_j=\bar s`$. Its Hausdorff dimension is at least
$`2N-3`$, hence at least 13 for eight rows. This differs from the
[global attractor](motor-global-geometry.md), which also contains the
unstable manifold of the equilibrium. The smaller set may itself contain
multiple local attractors.

Let $`P`$ subtract the row mean and put $`w=(Ps,X)`$, $`Z=\|c-\mathbf1\|^2`$.
The equation in the two zero-sum blocks is

```math
\dot w=Aw+(P((c-\mathbf1)\odot V),0),\qquad
A=\begin{pmatrix}r-1&-\rho\\r&-\rho\end{pmatrix},
\qquad V=rPs-\rho X .
```

The product is componentwise. On the compact convex absorbing body from
the [global proof](motor-global-geometry.md#why-the-unstable-manifold-is-inside-the-global-attractor),
the nonlinear remainder has norm at most $`C_1\sqrt Z\|w\|`$.
Also $`\dot Z\le -Z+C_2\|w\|^2`$ by the cosine equation and
$`2uv\le u^2+v^2`$. Here and below the positive constants are uniform on the body.

The trace of $`A`$ is positive and its determinant is $`\rho>0`$.
Consequently

```math
H=\int_0^\infty e^{-A^Tt}e^{-At}\,dt,\quad
A^TH+HA=I,\qquad E=w^THw
```

defines a positive definite form acting on the two blocks. Off the invariant
plane, $`\dot E/E\ge a-K\sqrt Z`$ for positive $`a,K`$ by the remainder
estimate and equivalence of quadratic norms. Take $`M>K^2/(2a)`$ and put
$`L=E\exp(-MZ)`$. Completing a square gives

```math
\frac{\dot L}{L}\ge a-\frac{K^2}{4M}-MC_2\|w\|^2.
```

As $`Z`$ is bounded, all sufficiently small $`0<L\le\varepsilon`$ have
$`\dot L/L\ge a/4`$. Intersect the absorbing body with $`L\ge\varepsilon`$.
Every trajectory outside the plane enters this strict trap by uniqueness
and the differential inequality. On the plane every trajectory tends to
rest. Thus the nested limit has exactly the asserted basin.

For each fixed unit direction $`u`$ of $`w=tu`$, the new condition is
$`t\ge\sqrt{\varepsilon/(u^THu)}\exp(MZ/2)`$, convex in the remaining
coordinates $`(t,c,\bar s)`$. The original body is convex too. Choose a small
constant $`t_0>0`$, $`c=\mathbf1`$, $`\bar s=b`$ and reduce
$`\varepsilon`$ if necessary. This whole sphere lies in the trap because
rest is interior to the original body. Straight interpolation in each
convex fiber retracts the trap to this sphere. In particular it is connected.
At each positive time the evolved sphere projects by $`w/\|w\|`$ to a map
homotopic to the identity, via the flow. It has degree one and hits every
direction. Intersect nested images with each direction fiber. The limiting
set still projects onto the sphere, and the projection is Lipschitz away
from the removed tube. This proves the dimension bound.

For the [reduced pair](motor-pair-gpu-survey.md) take $`w=(Y,Q)`$, $`Z`$ in
the preceding estimates replaced by the square of the pair's third coordinate,
and

```math
A=\begin{pmatrix}r-1&r\\-\rho&-\rho\end{pmatrix}.
```

The extra term in the first equation is $`-r(Q+Y)Z_{\rm pair}`$.
The same estimates follow from $`\dot Z_{\rm pair}=r(Q+Y)Y-Z_{\rm pair}`$.
A strict convex absorbing body is $`Y^2+(1-Z_{\rm pair})^2\le4,\ |Q|\le3`$,
by differentiating the radius and then applying the stable scalar filter
for $`Q`$. This gives the dimension bound one off $`Y=Q=0`$.

## Two scalar optimizers

For [AdaBelief](adabelief-quadratic.md) and [Adamax](adamax-structure.md)
the autonomous scalar maps have **connected compact global attractors** on the
domain of nonnegative second memory, for all $`0<b,c<1`$ and positive
denominator floors as in the reports. This strengthens the
[initial-state-dependent Adamax bound](scalar-optimizer-boundedness.md).
The argument uses no bias corrections.

Write $`m_{t+1}=bm_t+(1-b)x_t`$, $`x_{t+1}=x_t-m_{t+1}/D_t`$.
The key is a uniform **sublinear** bound on a step. For $`t\ge1`$,

```math
|m_t|=D_{t-1}|x_{t-1}-x_t|,\qquad
|m_{t+1}|\le C D_t^2+C' D_t.
```

For Adamax, $`D_t=\max(cD_{t-1}, |x_t|+e)`$, so $`|x_t|\le D_t`$
and $`|x_{t-1}|\le D_{t-1}\le D_t/c`$. Substitution gives the stated
bound. For AdaBelief, put $`v_t=x_t-m_t`$ and $`k=b\sqrt{1-c}>0`$.
Then $`s_{t+1}=cs_t+k^2v_t^2+e`$,
$`D_t=\sqrt{s_{t+1}}+d`$. Consequently $`D_t\ge k|v_t|`$ and
$`D_t\ge\sqrt c D_{t-1}`$. Since
$`x_{t-1}-x_t=bv_{t-1}-v_t`$, the first identity bounds $`|m_t|`$
by a constant times $`D_t^2`$. Now use $`m_{t+1}=m_t+(1-b)v_t`$.
Both proofs give positive constants depending only on the parameters.
Whenever $`|m_{t+1}|\le B`$,

```math
|x_{t+1}-x_t|\le\min(B/D_t,CD_t+C')\le\sqrt{CB}+C'=J(B).
```

Choose $`L`$ with $`b^L<1/8`$ and $`B_*`$ large enough that
$`LJ(B)<B/4`$ for every $`B\ge B_*`$. For any bounded initial family
choose $`B\ge B_*`$ bounding initial momentum and the first $`L+1`$
positions, possible by continuity on its compact closure. Up to the
first proposed exit $`|x_n|>B`$, convexity bounds $`|m_t|`$ by $`B`$,
including at $`t=n`$. The preceding $`L`$ inputs have the sign of
$`x_n`$ and modulus above $`3B/4`$, by the step bound. Unrolling momentum
gives $`m_n`$ that same sign, so the final update moved inward, a contradiction.
The second memory is bounded by the recurrences as well.

The compact set of all subsequential limits from this family as time tends
to infinity is invariant with equality by continuity and compactness of the
orbit closure. It attracts the family uniformly, by taking a subsequence
of any putative counterexample. On this set the maximum of $`|m|`$ cannot
exceed the maximum $`B`$ of $`|x|`$, by invariance and convexity. If
$`B\ge B_*`$, take a full history ending at a maximizer. The same last
$`L`$ steps give the strict contradiction $`|x_{-1}|>B`$. Thus
$`|x|,|m|\le B_*`$ independently of the initial family. Taking maxima in
the recurrences gives $`u\le B_*+e`$ or $`s\le4b^2B_*^2+e/(1-c)`$.

A larger compact box now absorbs every bounded set, including itself.
Its own limit set is the global attractor. To see connectedness, take an
iterate that sends the box into itself. Its nested box images are connected,
and their intersection equals the global attractor by attraction and
invariance. For Adamax, choosing $`j`$ with $`c^j(B_*+e)<e`$ forces a
reset in the last $`j`$ updates along every full history in the attractor.
The [finite-sheet argument](adamax-structure.md#every-autonomous-limit-set-lies-on-finitely-many-sheets)
then bounds the dimension of this entire attractor by two.

**Noncollapse.** Each pictured parameter set admits a two-cycle as well as a
fixed point. Put $`p=(1-b)/(1+b)`$, $`m=-px`$ and take $`x>0`$.
Then $`m^+=px`$ and the sign flips in both coordinates when $`D=p/2`$.
For Adamax take $`u=p/2`$ and $`x=p/2-e`$. For AdaBelief take
$`s=(p/2-d)^2`$ and $`x=\sqrt{s-e/(1-c)}/(1-p)`$. The second memory is
unchanged in either case. The checker verifies positivity at the archived
settings. Cycle stability is a different question.

## Limits and obstructions

- **Twists.** The [affine step](../results/shape_search_20261121/maps/README.md)
  followed by norm-preserving rotations gives $`\|F(x)\|\le r\|x\|+1-r`$.
  Any closed ball of radius above one strictly traps and absorbs bounded
  sets for $`0<r<1`$.
- **Smooth optical feedback.** In the [logistic model](coupled-operators-research.md),
  the stable linear system for each triple has characteristic polynomial
  $`(s+1)(s^2+bs+k)`$ with $`b,k>0`$ and bounded input in $`[0,1]`$.
  Variation of constants bounds the combined norm by
  $`C e^{-\alpha t}\|x(0)\|+C'`$ for fixed positive constants. A ball
  larger than $`C'`$ absorbs bounded sets. Its limit set attracts globally
  by the same compactness argument as above. The relay law has discontinuities
  and needs a separate solution theory.
- **Two-strain system.** The [physical simplex](two-strain-research.md#exact-model-and-bounded-state-space)
  is compact and forward invariant. Its nested time images have an invariant
  intersection attracting the whole simplex. No uniform distance from its
  boundary follows.
- **Unbounded orbits.** Both ideal Runge–Kutta controllers multiply the step
  proposal by ten at the exact zero solution forever. For [unequal Sinkhorn rates](sinkhorn-unequal-rates.md),
  strict matrix positivity bounds each log-sum difference, since the ratio
  of the sums lies between the extreme entry ratios. Thus a row coordinate
  has $`|x^+|\ge |1-\omega_x||x|-C`$. At both settings $`\omega_x>2`$,
  so sufficiently large coordinates escape. These models cannot have
  compact global attractors on their full domains.
- **Fixed line.** Both [sign](yogi-structure.md) and [smooth](yogi-tanh.md)
  Yogi fix every state $`(0,0,v)`$ with $`v\ge0`$. The intersection of
  a compact attracting set with this connected ray would be closed and
  relatively open, since every nearby fixed point must belong to the set.
  Hence the intersection is empty.
- **Newton boundary.** All critical points of the [degree-six map](../results/wow_search_20261122/boundary/README.md)
  lie in attracting basins. Its completely invariant Julia set therefore has
  six distinct preimages per point. Distinct siblings have a uniform
  positive separation in the spherical metric, by compactness and local
  injectivity. The $`6^n`$ preimages of depth $`n`$ of a fixed Julia point
  are separated during the first $`n`$ updates, using their last distinct
  images. This gives entropy at least $`\log 6`$ on the boundary. Points
  arbitrarily close to it converge to sinks a positive distance away.

## Case index

The [register](../records/attraction-audit.json) covers the 64 catalogued
portraits through revision `24042c5` plus five other studies linked from the
main page. Paired labels appear in display order. A **Case** is an identifier
within one study. Labels can refer to two projections of a single run, so
counts of panels are not counts of distinct attractors. The new families
have their own [atlas](atlas.md) and [shape lab](frontier.md). The [archived-start guide](closures.md) summarizes twelve new basin results and the [later proofs](frontier.md#earlier-cases) cover individual cases.

Run `python tools/attraction_audit.py` to check coverage, source links, table
consistency and the motor and optimizer parameter hypotheses. Run
`python tools/verify_planar_icons.py` to rederive the three grid certificates.
These are mathematical proofs and executable checks. The index check alone
does not rerun each archived certificate.

<!-- audit-table -->

Across 88 groups, **13** identify a particular attracting object (including one almost-everywhere result), **51** prove attraction to a set whose relationship to the sampled orbit remains incomplete, **19** leave local attraction open, **2** exclude it and **3** are comparisons.

[Constructed systems](#constructed-systems) · [Numerical algorithms](#numerical-algorithms) · [Physical and biological models](#physical-and-biological-models) · [Shape search of 2026-11-21](#shape-search-of-2026-11-21) · [Shape search of 2026-11-22](#shape-search-of-2026-11-22) · [Additional studies](#additional-studies)

### Constructed systems

| Study and panel | Attraction · Dynamics | Result and evidence | Scope |
| --- | --- | --- | --- |
| <a name="icosahedral"></a>**Icosahedral Gaussian flow** Case 177 · Case 183 | Trapped · Open | A compact global attractor of zero volume includes a stable central equilibrium. Both outer spirals show sustained numerical expansion. [1](../docs/icosahedral-flow.md) [2](../docs/icosahedral-structure.md) | The spirals may fail to attract on their own. |
| <a name="tetrahedral"></a>**Tetrahedral Gaussian flow** Case 421 · Case 565 | Trapped · Open | Absorbing balls give a global attractor of zero volume. Small starts converge to the center. [1](../docs/tetrahedral-flow.md) [2](../docs/tetrahedral-equilibria.md) | A separate attracting set for the outer motion is unverified. |
| <a name="gaussian-vortex"></a>**Localized Gaussian vortices** Case 77 | Trapped · Open | Confinement gives a compact global attractor of zero volume. A competing cycle appears numerically. [1](../docs/gaussian-vortex.md) | The three throats have no separate basin certificate. |
| <a name="twist"></a>**Dissipative three-axis twist map** Case 1709 · Case 3254 | Trapped · Entropy | Entropy exceeds 0.00535 and 0.04199 respectively. In Case 1709 a local trap coexists with a three-cycle. Nine of 32 basin assignments change under real iteration. [1](../docs/frontier-twist.md) [2](../docs/twist-geometry.md) | The coded orbits need not describe the statistics of the pictured trajectories. |

[Back to case index](#case-index)

### Numerical algorithms

| Study and panel | Attraction · Dynamics | Result and evidence | Scope |
| --- | --- | --- | --- |
| <a name="raar"></a>**RAAR between spatial circles** Case 1051 | Trapped · Entropy | A strict trap includes a fold and periodic orbits of least periods 49, 56, 63, … . Entropy exceeds 0.032496 per step. The archived starts never repeat or hit a projection axis. [1](../docs/projection-closures.md#all-iterates-of-the-archived-raar-starts) [2](../docs/raar-trapping.md) [3](../docs/raar-critical-membership.md) [4](../results/low_hanging_20261122/algorithms/README.md) | Aperiodicity does not establish density in the trap. |
| Case 1483 | Trapped · Entropy | The second-circle trap contains both archived starts after at most 80 steps. Entropy exceeds 0.0158 and every least period from 816 occurs. [1](../docs/projection-closures.md) [2](../docs/product-closures.md#circle-pair) [3](../docs/raar-structure.md) [4](../docs/raar-circles.md) | The periodic orbits may sample a different part of the trap from the plotted orbit. |
| <a name="raar-constellations"></a>**RAAR with finite spatial point sets** Case 1504 · Case 1725 | Open · Separate | Every archived start avoids ties, axes and exact returns forever. No connected invariant compactum exists in the regular domain. Within 2^−256 of either start, a set of dimension above two approaches a hyperbolic saddle outside every regular attracting basin. [1](../docs/frontier-sites.md) [2](../docs/projection-closures.md) [3](../docs/raar-constellations.md) | The exact start has finite derivative growth above 2^300. Eventual switching with a long periodic code is still possible. |
| <a name="soft-constellations"></a>**Gaussian posterior mean and a circle** Case 29 | Trapped · Entropy | All 33 starts approach a set with exactly two components and entropy above 0.0058188. Its shortest period is 50. [1](../docs/frontier-projection-return.md) [2](../docs/frontier-product-constellation.md) [3](../docs/product-closures.md#expanding-returns) [4](../docs/product-closures.md#singular-escapes) [5](../docs/soft-constellations.md) [6](../docs/frontier-projection-gate.md) | The six-step expanding orbit is outside the trap. Density of the pictured trajectory inside it is open. |
| Case 156 | Trapped · Entropy | The connected attracting set contains periodic points of two unstable indices and has entropy at least log(2)/6. [1](../docs/soft-constellation-trapping.md) [2](../docs/soft-symbolic-dynamics/manuscript.md) | How much of that set the ribbon visits is unknown. |
| <a name="soft-sphere"></a>**Gaussian posterior mean and a sphere** Case 155 · Case 251 | Open · Separate | Two distinct attracting two-cycles exist in Case 155. In Case 251 at least three orbits of each least period from 27 exist. Both maps have expanding sets excluded from every regular attracting basin. A single connected component must contain three saddle sets to attract the entire 2^−268 ball in Case 251. [1](../docs/frontier-torus-starts.md) [2](../docs/frontier-projection-spheres.md) [3](../docs/projection-closures.md#what-remains-true-in-the-presence-of-singularities) [4](../docs/soft-sphere/manuscript.md) | The irregular starts have no proved assignment to a local attractor. |
| <a name="canonical-sphere"></a>**Canonical posterior maps: ribbon and spatial folds** Case 163 | Trapped · Entropy | A strict trap contains the archived start after 40 steps. Every least period occurs and the entropy is at least log((1+√5)/2). [1](../docs/projection-closures.md) [2](../docs/canonical-sphere/manuscript.md) | The two sides of the symmetry plane prevent a dense orbit in the full set. |
| Case 653 | Trapped · Entropy | The cubic trap contains orbits of every least period from 5083 on. Its entropy exceeds 0.00261. [1](../docs/projection-closures.md) [2](../results/canonical-collision/README.md) | The two measured positive rates and the support of the folded sheet remain separate questions. |
| <a name="product-alphabet"></a>**Product-alphabet posterior maps** Case 988 | Open · Separate | Uniform expansion in three directions on coded orbits gives entropy above 0.2509. Changing just the first coordinate in the same binary128 cell realizes every itinerary of a second saddle graph. [1](../docs/frontier-residual-products.md) [2](../docs/product-closures.md#expanding-returns) [3](../docs/product-closures.md#singular-escapes) [4](../docs/product-alphabet/manuscript.md) [5](../results/product-attractor-status/README.md) [6](../docs/frontier-projection-gate.md) | Singular escapes exclude the expanding subsystem from every regular attracting set. Whether a larger attractor captures the saddle or the exact start is open. |
| Case 489 | Trapped · Entropy | The arches have a connected trap of entropy above 0.0603. Of 33 archived starts, 13 enter it and 20 enter a disjoint sink trap. [1](../docs/product-closures.md#the-arches) [2](../docs/product-alphabet/manuscript.md) | The support of an individual trajectory inside the first trap remains open. |
| <a name="product-irregular"></a>**Nonuniform product posteriors** Case 6 | Open · Separate | Uniform expansion in three directions on coded orbits gives entropy above 0.0478. Changing just the first coordinate in the same binary128 cell realizes every itinerary of a second saddle graph. [1](../docs/frontier-residual-products.md) [2](../docs/product-closures.md#expanding-returns) [3](../docs/product-closures.md#singular-escapes) [4](../docs/product-alphabet/manuscript.md) [5](../docs/frontier-projection-gate.md) | Singular escapes exclude the expanding subsystem from every regular attracting set. Whether a larger attractor captures the saddle or the exact start is open. |
| Case 7 | Open · Separate | Uniform expansion in three directions on coded orbits gives entropy above 0.0541. The sample leaves the enlarged plot bounds twice. Changing just the first coordinate in the same binary128 cell realizes every itinerary of a second saddle graph. [1](../docs/frontier-residual-products.md) [2](../docs/product-closures.md#expanding-returns) [3](../docs/product-closures.md#singular-escapes) [4](../results/product-highorder/README.md) [5](../docs/frontier-projection-gate.md) | Singular escapes exclude the expanding subsystem from every regular attracting set. Whether a larger attractor captures the saddle or the exact start is open. |
| <a name="raar-constellation-columns"></a>**Finite-point RAAR: fragmented columns and sheets** Case 124 · Case 896 | Open · Separate | Every archived start avoids ties, axes and exact returns forever. No connected invariant compactum exists in the regular domain. Within 2^−256 of either start, a set of dimension above two approaches a hyperbolic saddle outside every regular attracting basin. [1](../docs/frontier-sites.md) [2](../docs/projection-closures.md) [3](../docs/raar-constellations.md) | The exact start has finite derivative growth above 2^300. Eventual switching with a long periodic code is still possible. |
| <a name="raar-constellation-fans"></a>**Finite-point RAAR: fans and sparse branches** Case 611 · Case 1873 | Open · Separate | Every archived start avoids ties, axes and exact returns forever. No connected invariant compactum exists in the regular domain. Within 2^−256 of either start, a set of dimension above two approaches a hyperbolic saddle outside every regular attracting basin. [1](../docs/frontier-sites.md) [2](../docs/projection-closures.md) [3](../docs/raar-constellations.md) | The exact start has finite derivative growth above 2^300. Eventual switching with a long periodic code is still possible. |
| <a name="anderson"></a>**Scalar iteration with acceleration memory** Case 54 · Case 449 | Trapped · Open | The three-history maps have compact global attractors and a locally attracting diagonal root. The scalar iterations converge globally. [1](../docs/attraction-extensions.md#anderson) [2](../docs/anderson-memory.md) | The irregular memory clouds may be transients. |
| <a name="rk45"></a>**RK45 step-size controller** Case 335 · Case 448 | Global excluded, local open · Separate | No global deterministic attractor exists. Cantor sets with entropy above 0.00217214 and 0.00423527 are excluded from every compact attracting basin. One singular value expands in every sufficiently long window on the constructed trajectories inside each starting cell. [1](../docs/frontier-discrete-yogi.md#growth-and-convergence-in-other-starting-cells) [2](../docs/frontier-steps-graphs.md) [3](../docs/frontier-steps-rounding.md) [4](../docs/step-closures.md#why-deterministic-equality-fails) [5](#limits-and-obstructions) [6](../docs/rk45-controller/manuscript.md) | No such basin includes an entire archived rounding cell. Local attraction at its exact center remains open. |
| <a name="rk23"></a>**RK23 step-size controller** Case 381 · Case 883 | Global excluded, local open · Separate | No global deterministic attractor exists. Cantor sets with entropy above 0.01307675 and 0.01196979 are excluded from every compact attracting basin. One singular value expands in every sufficiently long window on the constructed trajectories inside each starting cell. [1](../docs/frontier-discrete-yogi.md#growth-and-convergence-in-other-starting-cells) [2](../docs/frontier-steps-graphs.md) [3](../docs/frontier-steps-rounding.md) [4](../docs/step-closures.md#why-deterministic-equality-fails) [5](#limits-and-obstructions) [6](../docs/rk23-controller/manuscript.md) | No such basin includes an entire archived rounding cell. Local attraction at its exact center remains open. |
| <a name="yogi-tanh"></a>**Smooth Yogi memory** Case 2850 | Trapped · Entropy | Two components exchange under the autonomous map. Entropy exceeds 0.38. The same cold starts converge to the fixed line with bias correction. [1](../docs/optimizer-closures.md#the-folded-ribbons) [2](../docs/optimizer-closures.md#switching-the-bias-correction) [3](#limits-and-obstructions) [4](../docs/yogi-tanh.md) | The autonomous entropy bound concerns the whole trapped set. It does not imply a positive exponent for the recorded start. |
| Case 39 | Trapped · Entropy | A connected attracting set away from the fixed ray contains a neighborhood of the autonomous start. It contains a three-direction repeller. Entropy exceeds 0.077. [1](../docs/frontier-optimizer-peak.md) [2](../docs/frontier-optimizer-crescent.md) [3](../docs/optimizer-closures.md#finite-expansion-after-warmup) [4](#limits-and-obstructions) [5](../docs/yogi-tanh.md) | The exponents of the portrait orbit are unknown in the infinite-time limit. |
| <a name="sinkhorn-balanced"></a>**Matrix scaling with unequal rates** Case 150 · Case 987 | Global excluded, local open · Separate | Each map has a hyperbolic set with four phases and two unstable directions. Every periodic orbit in that set occurs as a limit set from the archived rounding cell. A continuous function separates all bounded orbits from escape. Exactly two singular values expand on every sufficiently long window of the constructed orbits. [1](../docs/frontier-discrete-yogi.md#growth-and-convergence-in-other-starting-cells) [2](../docs/frontier-steps-escape.md) [3](../docs/frontier-steps-positive.md) [4](../docs/frontier-steps-cells.md) [5](../docs/step-closures.md#binary-shifts-in-both-positive-matrices) [6](#limits-and-obstructions) [7](../docs/sinkhorn-unequal-rates.md) | These saddle sets cannot attract. The exact starting states have only finite-time expansion bounds. |
| <a name="yogi-arc"></a>**Yogi parameter-plane candidate** Case 670 | Open · Separate | The exact trajectory avoids ties and repetitions at all times. A one-sided contact obstruction applies when position and momentum have like signs. A backward link to such a contact excludes the saddle and a Cantor family within 2^−159 of the initial state from every compact attracting basin. [1](../docs/frontier-discrete-yogi.md) [2](../docs/optimizer-closures.md#no-exact-state-repeats) [3](../docs/optimizer-closures.md#switching-obstruction) [4](#limits-and-obstructions) [5](../docs/scalar-optimizer-boundedness.md) [6](../docs/yogi-parameter-plane.md) | Opposite signs leave a possible switch contact. A local attractor remains open. |
| <a name="yogi"></a>**Yogi memory** Case 44 · Case 7590 | Open · Separate | Both maps have a continuum of disjoint positive-entropy limit sets outside every compact attracting basin. Their starting sets have dimension above 2.17 and 2.09 respectively. Additional excluded families occur within 2^−159 of the exact starts. [1](../docs/frontier-discrete-yogi.md) [2](../docs/frontier-optimizer-switch.md) [3](../docs/optimizer-closures.md#switching-obstruction) [4](../docs/optimizer-closures.md#no-exact-state-repeats) [5](#limits-and-obstructions) [6](../docs/scalar-optimizer-boundedness.md) [7](../docs/yogi-geometry.md) | The two specific archived starts avoid switch ties and repeats. Membership in these exceptional sets is unknown. |
| <a name="yogi-expansion"></a>**Yogi: additional expanding regimes** Case 4214 · Case 125 | Open · Separate | No connected attractor or reflected pair of connected wings can attract. The exact starts never repeat or hit a switch tie. Two expanding directions occur on both saddle sets. Starts within 2^−159 of either input lie outside every compact attracting basin. [1](../docs/frontier-discrete-yogi.md) [2](../docs/optimizer-closures.md#switching-obstruction) [3](../docs/optimizer-closures.md#no-exact-state-repeats) [4](#limits-and-obstructions) [5](../docs/scalar-optimizer-boundedness.md) [6](../docs/yogi-parameter-plane.md) | Attraction to a compact set requires eventual periodicity of the switch signs. A disconnected set is still possible. |
| <a name="adamax"></a>**Adamax memory** Case 847 · Case 4099 | Trapped · Entropy | Proper connected attractors have entropy above 0.3485 and 0.077. All 32,768 volume starts per map are classified. In Case 4099 the wings capture 32,333. The two 68-cycles capture 219 and 216. [1](../docs/frontier-optimizer-crown.md) [2](../docs/frontier-optimizer-wing-basin.md) [3](../docs/frontier-optimizer-sheets.md) [4](../docs/optimizer-closures.md#entropy-on-the-reset-sheets) [5](../docs/optimizer-closures.md#the-two-adamax-sinks) [6](#two-scalar-optimizers) [7](../docs/adamax-structure.md) [8](../docs/adamax-geometry.md) | The portrait orbits need not sample the full sets or their entropy. |
| <a name="adabelief"></a>**AdaBelief memory** beta1 = 0.52, beta2 = 0.15 | Trapped · Open | The autonomous map has a connected compact global attractor containing a fixed point and a two-cycle. [1](#two-scalar-optimizers) [2](../docs/adabelief-quadratic.md) | This bound does not isolate the branching component or classify the bias-corrected transient. |
| <a name="fastica"></a>**Finite-sample FastICA** Case 204 · Case 351 | Trapped · Entropy | Both Gaussian maps enter strict traps by step 19, with entropy above 0.025 and 0.0263 respectively. All 128 extra starts are classified. [1](../docs/return-blocks.md) [2](../docs/return-blocks.md#outcomes-of-the-other-starts) [3](../docs/fastica-dynamics.md) | Case 351 also has two fixed sinks and an antipodal cycle. Entry alone does not determine the sampled invariant measure. |
| <a name="fastica-tripling"></a>**Structured-data FastICA** epsilon = 0.04 | Trapped · Entropy | The attracting set factors onto the degree −3 circle map. Its entropy is at least log(3), even after antipodal identification. [1](../docs/fastica-tripling.md) [2](../docs/fastica-tripling-structure.md) | Density of the plotted trajectory in the entire set is unproved. |
| epsilon = 0.15 | Trapped · Entropy | At coupling 3/20 a proper connected attracting set has entropy at least log(3), even after sign identification. Only four repellers escape its basin. [1](../docs/atlas-fastica.md) | A tripling factor on this set is impossible. Density of the sampled orbit remains open. |

[Back to case index](#case-index)

### Physical and biological models

| Study and panel | Attraction · Dynamics | Result and evidence | Scope |
| --- | --- | --- | --- |
| <a name="motor-four"></a>**Four motor rows** b = 1.500 · b = 1.545 | Trapped · Open | Every start off the stable plane approaches an equilibrium-free connected attractor of Hausdorff dimension at least 5. [1](#motor-motion-away-from-rest) [2](../docs/motor-four-b-study.md) | A transition from the thin braid to the broad regime is inferred numerically. Chaos is open. |
| <a name="motor-five"></a>**Five motor rows** Contrasts 1, 2, 3 · Contrasts 1, 2, 4 | Trapped · Open | Every start off the stable plane approaches an equilibrium-free connected attractor of Hausdorff dimension at least 7. [1](#motor-motion-away-from-rest) [2](../docs/motor-five-geometry.md) | The two views are projections of one 14-dimensional trajectory. Chaos is open. |
| <a name="motor-three-asymmetric"></a>**Three motor rows with unequal rates** Case 2566 | Trapped · Open | Every start off the stable plane approaches an equilibrium-free connected attractor of Hausdorff dimension at least 3. [1](#motor-motion-away-from-rest) [2](../docs/motor-asymmetry-geometry.md) | The three cosine occupancies do not resolve the entire eight-dimensional set. Chaos is open. |
| <a name="motor-eight"></a>**Eight motor rows: periodic and irregular motion** Periodic orbit | Proved · Regular | At the exact source parameters near Case 16 a five-cluster cycle attracts in all 22 transverse directions. [1](../docs/motor-five-cycle-certificate.md) [2](#motor-motion-away-from-rest) | The certificate uses exact source constants. It gives a return period without proving minimality. |
| Irregular trajectory | Trapped · Open | Lane 69 approaches an equilibrium-free set of Hausdorff dimension at least 13. Six measured exponents are positive. [1](#motor-motion-away-from-rest) [2](../docs/motor-activity-continuation.md) | No proof identifies a chaotic component or six asymptotic expanding directions. |
| <a name="motor-three"></a>**Three symmetric motor rows** Case 783 | Trapped · Open | Every start off the stable plane approaches an equilibrium-free connected attractor of Hausdorff dimension at least 3. [1](#motor-motion-away-from-rest) [2](../docs/motor-rows-gpu-survey.md) | The measured leading rate is positive over the observation interval. Chaos is open. |
| <a name="motor-pair"></a>**Motor-pair model** Case 444 | Trapped · Open | Every start off the stable plane approaches an equilibrium-free connected attractor of Hausdorff dimension at least 1. [1](#motor-motion-away-from-rest) [2](../docs/motor-pair-gpu-survey.md) | Even the neutral rate is incompletely resolved numerically. Chaos is open. |
| <a name="synchronematic"></a>**Synchronematic oscillators** Four particles | Trapped · Open | Both coefficient conventions give a smaller connected zero-volume attractor with phase locking in one pair and persistent winding in another. Both registered starts enter by time one. [1](../docs/frontier-flow-oscillators.md) [2](../docs/flow-closures.md#four-synchronematic-oscillators) [3](../docs/synchronematic-research.md) | The larger trap cannot equal the recorded limit set. Entropy of the smaller set remains open. |
| <a name="lce-slider"></a>**Light-driven elastomer slider** Relay model | Trapped · Entropy | The slider admits a compact attracting set of positive entropy away from the singular switch. Both recorded starts are in its basin. [1](../docs/flow-closures.md#elastomer-slider) [2](../docs/lce-slider-research.md) | The result applies to regular histories. The irregular orbit need not cover the set. |
| <a name="two-strain"></a>**Two-strain epidemic model** Physical fractions | Trapped · Open | The compact invariant population simplex gives a global attracting set relative to that simplex. It includes boundary equilibria. [1](#limits-and-obstructions) [2](../docs/two-strain-research.md) | Neither interior persistence nor a separate chaotic outbreak attractor follows. |
| <a name="optical-relay"></a>**Coupled optical operators** Case 1026 · Case 3054 | Open · Open | In physical time the positive-F starts converging to the singular switch have Hausdorff dimension exactly four. No compact binary invariant set attracts all positive-F starts. A changed clock gives a separate global attractor. [1](../docs/frontier-relay.md) [2](../docs/frontier-flow-clock.md) [3](../docs/flow-closures.md#coupled-optical-relays) [4](../docs/coupled-operators-research.md) | Convergence to the switch has an exact exponential test. Local attraction of either original portrait is open. |
| <a name="optical-smooth"></a>**Smooth optical feedback** Irregular history | Trapped · Open | The smooth model has a compact global attractor. At width 0.04, 26 of 32 starts retain positive rates through 100,000 time units. [1](#limits-and-obstructions) [2](../docs/optical-lifetime-extension.md) | A separate irregular attractor has yet to be isolated. |
| Regular history | Trapped · Open | The same global attractor accommodates regular outcomes. Six cohort members show periodic capture. [1](#limits-and-obstructions) [2](../docs/optical-lifetime-extension.md) [3](../docs/optical-cycle-continuation.md) | The cycle closure and stability checks are numerical. |

[Back to case index](#case-index)

### Shape search of 2026-11-21

| Study and panel | Attraction · Dynamics | Result and evidence | Scope |
| --- | --- | --- | --- |
| <a name="shapes-20261121-harmonic"></a>**Six-loop rosette and six-sided spiral lattice** Case 132 · Case 306 | Trapped · Open | Damping and bounded forcing give a connected compact global attractor. Both sixfold shapes retain finite-time expansion. [1](../docs/attraction-extensions.md#bounded-flows-and-cavities) [2](../results/shape_search_20261121/flows/README.md) | No local trap isolates either irregular component. |
| <a name="shapes-20261121-torus"></a>**Nested scrolls and ribbed fans** Case 301027 | Trapped · Entropy | A connected regular attracting set captures the archived start and its neighborhood. The shortest period is 10. Entropy exceeds 0.01767. [1](../docs/frontier-projection-scroll.md) [2](../docs/product-closures.md#nested-scrolls) [3](../docs/projection-closures.md) [4](../results/shape_search_20261121/projection/README.md) | Whether the orbit fills the scrolls remains open. |
| Case 370279 | Trapped · Entropy | The attracting set has two components, exactly the even least periods from 8 and entropy above 0.0410215. The start and a neighborhood enter its trap. [1](../docs/frontier-projection-scroll.md) [2](../docs/frontier-product-constellation.md) [3](../docs/product-closures.md#expanding-returns) [4](../docs/product-closures.md#singular-escapes) [5](../results/shape_search_20261121/projection/README.md) [6](../docs/frontier-projection-gate.md) | The earlier expanding subsystem lies outside. Density in the attracting set remains open. |
| <a name="shapes-20261121-phase"></a>**Three-phase curls and four-phase crescents** Case 2603268 · Case 3203938 | Trapped · Entropy | The two global attracting sets have entropy above 0.03612 and 0.03141. Least periods include 63 plus any multiple of three, and 68 plus any multiple of four respectively. [1](../docs/frontier-twist.md) [2](#limits-and-obstructions) [3](../results/shape_search_20261121/maps/README.md) | The three and four observed phases need not count components of local attractors. |
| <a name="shapes-20261121-braids"></a>**Different core knots at the same winding and determinant** Case 56014 · Case 114425 | Proved · Proved | Both trapped solenoids have entropy log(4). The first tube cores have distinct Alexander polynomial spans. [1](../research/shape_search_20261121/braids/README.md) | Different first cores alone do not classify the limiting embeddings. |
| <a name="shapes-20261121-rings"></a>**Four-lobed and eight-lobed resonant flows** Case 21253 · Case 20897 | Trapped · Open | A connected attractor off the axis meets every azimuth and attracts every off-axis orbit. [1](../docs/attraction-extensions.md#angular-resonance) [2](../results/shape_search_20261121/flows/README.md) | Four and eight lobes describe sampled geometry. The asymptotic rates remain open. |
| <a name="shapes-20261121-hyper"></a>**A domed shell and a stack of cusps** Case 516308 | Trapped · Entropy | The trapped set has entropy above 0.0274, all multiples of five from period 75, a fixed sink and saddles with one and two unstable directions. [1](../docs/product-closures.md#domed-veil) [2](../docs/projection-closures.md) [3](../results/shape_search_20261121/projection/README.md) | The full set has no dense orbit. The shell could be a smaller attracting component. |
| Case 1291273 | Open · Separate | Uniform expansion in three directions on coded orbits gives entropy above 0.1436. The map also has saddles of both indices. [1](../docs/frontier-torus-starts.md) [2](../docs/frontier-projection-starts.md) [3](../docs/product-closures.md#expanding-returns) [4](../docs/product-closures.md#singular-escapes) [5](../results/shape_search_20261121/projection/README.md) [6](../docs/frontier-projection-gate.md) | Within 2^−815 of the exact start are both a set of dimension at least two reaching a singularity by step 1042 and permanently regular saddle itineraries. The center remains unclassified. |
| <a name="shapes-20261121-rotor"></a>**Eye-shaped crest and folded plume in precession** Case 52506 · Case 51256 | Trapped · Open | Both precession flows admit compact global attractors. Some broader starts in Case 52506 settle numerically. [1](../docs/attraction-extensions.md#bounded-flows-and-cavities) [2](../results/shape_search_20261121/flows/README.md) | Attraction to the displayed irregular components is open. |
| <a name="shapes-20261121-recruits"></a>**Folded recruitment bands and three expanding directions** Case 1008712 | Trapped · Open | A connected local attracting set surrounds the positive unit equilibrium, avoids it and attracts a neighborhood of the plotted start. [1](../docs/attraction-extensions.md#recruitment) [2](../research/shape_search_20261121/delay/README.md) | Density of the orbit and entropy of the folded ring remain open. |
| Case 1025516 | Trapped · Entropy | A connected attracting set has entropy above 0.17 nats per update. The three numerical expansion rates refer to finite observations. [1](../docs/attraction-extensions.md#recruitment) [2](../research/shape_search_20261121/delay/README.md) | The subsystem need not support the observed statistics. |
| <a name="shapes-20261121-pinched"></a>**Quasiperiodic petals and a corrugated rim** Case 156 · Case 1267 | Attracts almost every positive start · Zero typical exponent | An invariant measurable graph attracts positive fibers over almost every base point. The largest typical exponent is zero. [1](../research/shape_search_20261121/pinched/README.md) | The graph is discontinuous almost everywhere. The conclusion is measure-theoretic. |
| <a name="shapes-20261121-knotted-band"></a>**A periodic knot and a nearby chaotic band** Case 28756 | Proved · Regular | The recorded start approaches a smooth exponentially attracting T(2,7) knot. An axial sink coexists. [1](../docs/frontier-flow-bands.md) [2](../docs/attraction-extensions.md#angular-resonance) [3](../results/shape_search_20261121/flows/README.md) | Knot type is up to reflection. The basin boundary is not classified. |
| Case 180844 | Trapped · Entropy | The archived start approaches a connected zero-volume band of entropy above 0.044 with a T(2,7) saddle. At the coexistence parameter a separate band and seven attracting cycles coexist. [1](../docs/frontier-flow-bands.md) [2](../docs/frontier-flow-eight.md) [3](../docs/attraction-extensions.md#angular-resonance) [4](../results/shape_search_20261121/frontiers/flows/README.md) | Both bounds concern the time-one map. A positive exponent of the pictured orbit remains open. |
| <a name="shapes-20261121-links"></a>**Interlocking triplets and quartets of periodic orbits** Case 2479 | Proved · Regular | Three smooth attracting knots are isotopic to the archived polygonal link and have absolute pairwise linking number 30. The recorded start approaches one of them. [1](../docs/frontier-flow-bands.md) [2](../docs/attraction-extensions.md#bounded-flows-and-cavities) [3](../results/shape_search_20261121/flows/README.md) | This is a local result. Further attractors may coexist. |
| Case 26471 | Proved · Regular | Four smooth exponentially attracting trefoils have absolute pairwise linking number 6. The recorded start approaches one of them. [1](../docs/frontier-flow-bands.md) [2](../docs/attraction-extensions.md#angular-resonance) [3](../results/shape_search_20261121/flows/README.md) | The knot types are up to reflection. The proof does not exhaust the basins. |
| <a name="shapes-20261121-returns"></a>**Helical chain and four curled fins** Case 2189166 · Case 394727 | Open · Separate | Uniform expansion in three directions on coded orbits gives entropy above 0.0259 and 0.0279, respectively. Both binary128 input cells realize arbitrary returns on separate saddle graphs. [1](../docs/frontier-torus-starts.md) [2](../docs/frontier-projection-starts.md) [3](../docs/product-closures.md#expanding-returns) [4](../docs/product-closures.md#singular-escapes) [5](../results/shape_search_20261121/projection/snapback/README.md) [6](../docs/frontier-projection-gate.md) | Case 394727 has a singular start within 2^−133 of the archived point, in the same binary128 rounding cell. Local attraction of the exact start is open. |
| <a name="shapes-20261121-knots"></a>**Two knotted limit cycles in cyclic harmonic flows** Case 967 · Case 2160 | Trapped · Open | Damping gives global attraction to a compact set. The two sampled knots have distinct Alexander polynomials. [1](../docs/attraction-extensions.md#bounded-flows-and-cavities) [2](../results/shape_search_20261121/flows/README.md) | The polygon invariants do not certify smooth limit cycles. |
| <a name="shapes-20261121-components"></a>**Attracting sets with four and five components** Case 2303801 · Case 2401313 | Trapped · Entropy | The sets have exactly four and five connected components. Their entropies exceed 0.029 and 0.0119, respectively. [1](../docs/return-blocks.md) [2](../results/shape_search_20261121/maps/README.md) | The return choices give exponentially many periodic points. Density of the sampled trajectory is open. |
| <a name="shapes-20261121-three"></a>**Forked sail and horned cup** Case 6616162 · Case 6583985 | Open · Separate | Uniform expansion in three directions on coded orbits gives entropy above 0.0275 and 0.0264, respectively. All three singular values at the exact starts exceed 2^104 and 2^109 after 7,677 and 7,363 updates respectively. [1](../docs/frontier-residual-tori.md) [2](../docs/product-closures.md#expanding-returns) [3](../docs/product-closures.md#singular-escapes) [4](../results/shape_search_20261121/projection/three/README.md) [5](../docs/frontier-projection-gate.md) | Each binary128 cell contains regular orbits outside every regular attracting basin as well as singular starts. The exact starting point could approach another set. |
| <a name="shapes-20261121-brunnian"></a>**Three coexisting solenoids with inseparable triple links** Case 30300001 · Case 30300007 | Proved · Proved | Each triple consists of three solenoidal attractors. No two alone are inseparable. The triples are ambiently inequivalent. [1](../results/shape_search_20261121/extension/brunnian/README.md) | The claim concerns the prescribed embeddings, with separate basins for the three members. |
| <a name="shapes-20261121-extension-gpu"></a>**Twin density peaks and alternating spatial lobes** Case 409700 | Open · Separate | Uniform expansion in three directions on coded orbits gives entropy above 0.00877. [1](../docs/frontier-residual-tori.md) [2](../docs/product-closures.md#expanding-returns) [3](../docs/product-closures.md#singular-escapes) [4](../results/shape_search_20261121/extension/projection/README.md) [5](../docs/frontier-projection-gate.md) | Each binary128 cell contains regular orbits outside every regular attracting basin as well as singular starts. The exact starting point could approach another set. |
| Case 2298665 | Open · Separate | Every neighborhood of the expanding subsystem meets arcs of starts that reach a singularity. No regular attracting basin contains any point of that subsystem. [1](../docs/frontier-residual-tori.md) [2](../docs/frontier-projection-gate.md) [3](../docs/product-closures.md#expanding-returns) [4](../results/shape_search_20261121/frontiers/projection/README.md) | Each binary128 cell contains regular orbits outside every regular attracting basin as well as singular starts. The exact starting point could approach another set. |
| <a name="shapes-20261121-extension-components"></a>**Fourteen and twelve connected components** Case 2000254 · Case 2302642 | Trapped · Entropy | The sets have exactly fourteen and twelve connected components. Their entropies exceed 0.00284 and 0.00598, respectively. The starts enter at steps 57 and 284. [1](../docs/return-blocks.md) [2](../results/shape_search_20261121/extension/maps/README.md) | The return choices give exponentially many periodic points. Density of the sampled trajectory is open. |
| <a name="shapes-20261121-cubic"></a>**Triple links selected by a driven cubic** Case 47087142 · Case 48000003 | Proved · Proved | The degree-two map has a solenoid on each cubic sheet. The triples have distinct absolute core invariants one and three. [1](../results/shape_search_20261121/frontiers/cubic/README.md) | These are map results. The associated forced flow has different dynamics. |
| <a name="cubic-four-knot"></a>**A four-period attracting torus knot** High-angle starting view · Low-angle starting view | Proved · Regular | Both views show a certified attracting (4, −5) torus knot. Its companion saddle has linking magnitude 20. [1](../results/cubic-elliptic-sites/torus-knot.md) | Only the attracting knot has a basin of the stated kind. |

[Back to case index](#case-index)

### Shape search of 2026-11-22

| Study and panel | Attraction · Dynamics | Result and evidence | Scope |
| --- | --- | --- | --- |
| <a name="forms-20261122-lattice"></a>**A straight orbit on a fifteen-handle attractor** Fifteen handles per phase cell | Proved · Proved | The unit tangent bundle attracts locally and supports a uniformly hyperbolic geodesic flow. [1](../results/wow_search_20261122/lattice/README.md) | The drawn position surface is a projection. The straight closed ray is unstable. |
| <a name="forms-20261122-boundary"></a>**One boundary for fifteen Newton basins** Case 6902 | Excluded · Separate | Six roots and a nine-cycle attract. The shared Julia boundary cannot attract a neighborhood and has entropy at least log(6) per step. [1](#limits-and-obstructions) [2](../results/wow_search_20261122/boundary/README.md) [3](../results/attractor_followup_2/newton/README.md) | The image shows basin labels. The fifteen outcomes refer to the ninth iterate. |
| <a name="forms-20261122-fan"></a>**A scalloped fan from pulsed optical feedback** Case 45941 | Trapped · Open | Field and memory bounds give a compact global attracting set. Seventeen starts reproduce the fan numerically. [1](../docs/attraction-extensions.md#bounded-flows-and-cavities) [2](../results/wow_search_20261122/orbit/README.md) | A separate fan attractor and chaos remain open. |
| <a name="forms-20261122-optical-basins"></a>**Two detuning regimes at identical optical settings** Lower detuning · Higher detuning | Trapped · Open | Both Case 86780 histories approach the global attracting set. Interval enclosures separate finite trajectory segments. [1](../docs/attraction-extensions.md#bounded-flows-and-cavities) [2](../results/wow_search_20261122/orbit/README.md) | Two disjoint asymptotic attractors are unproved. |
| <a name="forms-20261122-nested-crowns"></a>**Two and four nested rings from one orbit** Case 13745 | Trapped · Entropy | Both rings have interior. The plotted seed enters at step two and never repeats. Entropy is at least log(2)/162. [1](../results/attractor_followup_2/annuli/README.md) [2](../results/low_hanging_20261122/annuli/README.md) | The forward orbit need not sample the certified binary shift. |
| Case 5529 | Trapped · Entropy | Each of the four ring components contains an open disk. An expanding subsystem in the interior gives entropy above 0.0020780. [1](../docs/frontier-product-rings.md) [2](../docs/annular-interiors.md) [3](../results/wow_search_20261122/symmetry/README.md) | This subsystem alone cannot attract. Its statistics need not describe the portrait. |
| <a name="forms-20261122-odd-cycles"></a>**Three and five nested rings force chaos in the gaps** Case 205188 · Case 202080 | Trapped · Entropy | Three and five components, respectively, each with interior. Subsystems inside the traps have two expanding directions. Entropy exceeds 0.0130143 and 0.0013687. [1](../docs/frontier-product-rings.md) [2](../docs/annular-interiors.md) [3](../results/wow_search_20261122/symmetry/README.md) | The repellers between the rings are separate. The measure sampled by each portrait is not identified. |
| <a name="forms-20261122-planar-icons"></a>**Three shapes from cyclic polynomial maps** Case 1723 · Case 14725 · Case 11450 | Trapped · Entropy | Each polynomial has a connected local attracting set surrounding zero. Entropy exceeds 0.072, 0.0086 and 0.003 per step respectively. [1](#three-planar-traps) [2](../results/wow_search_20261122/symmetry/README.md) | The plotted seeds are in the basins. Their limiting statistics remain open. |
| <a name="sevenfold-rosette"></a>**One rosette drawn by two motions** Rigid rotation | Comparison · Regular | An irrational translation preserves torus area. Its projected rosette has zero driving exponent. [1](../results/art_20261122/rosette/README.md) | This is a distribution of observations, without a separate planar attracting set. |
| Cat map | Comparison · Proved | The hyperbolic cat map preserves area and produces the same stationary picture as the translation. [1](../results/art_20261122/rosette/README.md) | The chaotic torus dynamics do not imply planar attraction. |

[Back to case index](#case-index)

### Additional studies

| Study and panel | Attraction · Dynamics | Result and evidence | Scope |
| --- | --- | --- | --- |
| <a name="sinkhorn-route"></a>**Two rotating cycles in a balanced matrix** Balanced state · Forward cycle · Reverse cycle | Proved · Regular | The anchored 3 × 3 iteration has a locally attracting balanced state and two distinct attracting three-cycles. [1](../results/sinkhorn-route/README.md) | Pixel colors are finite classifications. No exhaustive basin partition follows. |
| <a name="sinkhorn-choreography"></a>**Counting attracting matrix cycles** Three groups · Four groups | Proved · Regular | At least 22,519,333,900 attracting three-cycles coexist on one 18 × 18 matrix. [1](../results/sinkhorn-choreography/README.md) [2](../results/sinkhorn-choreography/visibility.md) | Sampled basin frequencies need not reflect the count of distinct attractors. |
| <a name="motor-symmetry-passages"></a>**Three routes through eight orientations** b = 1.5075 · b = 1.515 · b = 1.52 | Trapped · Open | All three settings lie above onset for the four-row equations. An equilibrium-free attracting set exists at each. [1](#motor-motion-away-from-rest) [2](../results/motor-symmetry-passages/README.md) | The two-, three- and four-row permutations and cycle stability are numerical. |
| <a name="cubic-material-lines"></a>**A material loop and the basin boundary** Gain 0.03 · Gain 0.34 | Comparison · Open | Each gain has three attracting cycles. The material loop is a transported initial curve. [1](../results/cubic-material-lines/README.md) [2](../results/shape_search_20261121/frontiers/cubic/README.md) | Finite crossing counts do not classify its limiting geometry. |
| Boundary at gain 0.34 | Excluded · Separate | A hyperbolic horseshoe lies on all three basin boundaries and has entropy log(9 + 4√5) per forcing period. [1](../results/cubic-saddle-passages/hyperbolicity.md) | Arbitrarily close points converge to disjoint sinks, excluding neighborhood attraction. |
| <a name="ikeda-memory"></a>**Intensity memory in an Ikeda map** Memory Scroll · Loop and fan · Braided ring | Trapped · Entropy | Each trapped set contains a mixing symbolic subsystem with entropy above log(1.1) per step, even under parameter changes of up to 10⁻⁷. [1](../docs/attraction-extensions.md#ikeda-memory) [2](../docs/ikeda-intensity-memory.md) | Whether the orbit samples the symbolic subsystem or defines a separate attractor remains open. |
| Cycles 6 and 288 | Proved · Regular | At a different memory coefficient, 0.095346, two attracting cycles of least periods 6 and 288 coexist. [1](../docs/ikeda-intensity-memory.md) [2](../research/ikeda-memory/certificate/verify-intervals.js) | This certificate does not cover the illustrated irregular regimes or period 9,216. |

[Back to case index](#case-index)
