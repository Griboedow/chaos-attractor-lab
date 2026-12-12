# Which old portraits have an attraction proof?

[Find a portrait](#case-index) · [Three planar traps](#three-planar-traps) · [Motion away from rest](#motor-motion-away-from-rest) · [Optimizer bounds](#two-scalar-optimizers) · [Recruitment and other flows](attraction-extensions.md) · [Main index](../README.md)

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
have their own [atlas](atlas.md).

Across 88 groups, 10 identify a specific attracting object (including one almost-everywhere result), 42 prove attraction to a set whose relationship to the sampled orbit remains incomplete, 31 leave attraction open, two exclude it, and three are comparisons. Some labels are projections of the same experiment. The [FastICA argument](atlas-fastica.md) and [symbolic dynamics in the three Ikeda maps](attraction-extensions.md#ikeda-memory) are examples where a theorem covers the parameters while the orbit statistics remain unresolved.

Run `python tools/attraction_audit.py` to check coverage, source links, table
consistency and the motor and optimizer parameter hypotheses. Run
`python tools/verify_planar_icons.py` to rederive the three grid certificates.
These are mathematical proofs and executable checks. The index check alone
does not rerun each archived certificate.

<!-- audit-table -->

[Constructed systems](#constructed-systems) · [Numerical algorithms](#numerical-algorithms) · [Physical and biological models](#physical-and-biological-models) · [Shape search of 2026-11-21](#shape-search-of-2026-11-21) · [Shape search of 2026-11-22](#shape-search-of-2026-11-22) · [Additional studies](#additional-studies)

### Constructed systems

| Study and panel | Attraction · Dynamics | Result and evidence | Scope |
| --- | --- | --- | --- |
| <a name="icosahedral"></a>**Icosahedral Gaussian flow** Case 177 · Case 183 | Trapped · Open | A compact global attractor of zero volume includes a stable central equilibrium. Both outer spirals show sustained numerical expansion. [1](../docs/icosahedral-flow.md) [2](../docs/icosahedral-structure.md) | The spirals may fail to attract on their own. |
| <a name="tetrahedral"></a>**Tetrahedral Gaussian flow** Case 421 · Case 565 | Trapped · Open | Absorbing balls give a global attractor of zero volume. Small starts converge to the center. [1](../docs/tetrahedral-flow.md) [2](../docs/tetrahedral-equilibria.md) | A separate attracting set for the outer motion is unverified. |
| <a name="gaussian-vortex"></a>**Localized Gaussian vortices** Case 77 | Trapped · Open | Confinement gives a compact global attractor of zero volume. A competing cycle appears numerically. [1](../docs/gaussian-vortex.md) | The three throats have no separate basin certificate. |
| <a name="twist"></a>**Dissipative three-axis twist map** Case 1709 · Case 3254 | Trapped · Open | Strict radial absorption and constant volume contraction give a compact global attractor of zero volume. [1](../docs/twist-geometry.md) | Case 1709 also shows regular motion. Neither expanding sample is isolated. |

[Back to case index](#case-index)

### Numerical algorithms

| Study and panel | Attraction · Dynamics | Result and evidence | Scope |
| --- | --- | --- | --- |
| <a name="raar"></a>**RAAR between spatial circles** Case 1051 | Trapped · Entropy | A strict trap includes a fold and periodic orbits of every least period 49, 56, 63, … . Entropy exceeds 0.032496 per step. [1](../docs/raar-trapping.md) [2](../docs/raar-critical-membership.md) [3](../results/low_hanging_20261122/algorithms/README.md) | Transitivity and density of the plotted orbit remain open. |
| Case 1483 | Open · Open | The map has no fixed points. Leading expansion is numerical. [1](../docs/raar-structure.md) [2](../docs/raar-circles.md) | The Case 1051 windows do not certify this circle pair. |
| <a name="raar-constellations"></a>**RAAR with finite spatial point sets** Case 1504 · Case 1725 | Open · Open | Curved sheets retain positive leading growth across the 33 sampled starts. [1](../docs/raar-constellations.md) | Boundedness does not control ties or singular circle projections. |
| <a name="soft-constellations"></a>**Gaussian posterior mean and a circle** Case 29 | Open · Open | The two numerical lobes alternate. [1](../docs/soft-constellations.md) | No trapping certificate separates the orbit from the singular axis. |
| Case 156 | Trapped · Entropy | The connected attracting set contains periodic points of two unstable indices and has entropy at least log(2)/6. [1](../docs/soft-constellation-trapping.md) [2](../docs/soft-symbolic-dynamics/manuscript.md) | How much of that set the ribbon visits is unknown. |
| <a name="soft-sphere"></a>**Gaussian posterior mean and a sphere** Case 155 · Case 251 | Open · Open | Both retain expansion in long runs and higher precision. A radial estimate bounds regular trajectories. [1](../docs/soft-sphere/manuscript.md) | The radial estimate does not exclude singular projection inputs. |
| <a name="canonical-sphere"></a>**Canonical posterior maps: ribbon and spatial folds** Case 163 | Open · Open | The tetrahedral ribbon retains expansion in long runs. [1](../docs/canonical-sphere/manuscript.md) | The cubic trapping proof uses a different set of sites. |
| Case 653 | Trapped · Open | A strict cubic trap contains merging histories and a homoclinic return. [1](../results/canonical-collision/README.md) | Neither positive entropy nor identification with the folded sheet follows. |
| <a name="product-alphabet"></a>**Product-alphabet posterior maps** Case 988 | Open · Separate | An invariant core has positive entropy and fails Lyapunov stability. It cannot itself be a stable attractor. [1](../docs/product-alphabet/manuscript.md) [2](../results/product-attractor-status/README.md) | Attraction of the larger four-wing shape remains open. |
| Case 489 | Open · Open | The layered arches coexist numerically with fixed outcomes. [1](../docs/product-alphabet/manuscript.md) | No trap for the arches is established. |
| <a name="product-irregular"></a>**Nonuniform product posteriors** Case 6 | Open · Open | The folded shell persists across starts and higher precision. [1](../docs/product-alphabet/manuscript.md) | The geometry and attraction of the shell remain unresolved. |
| Case 7 | Open · Open | The sample twice leaves the enlarged portrait bounds in an extended run. [1](../results/product-highorder/README.md) | The plotted range cannot serve as a trapping proof. |
| <a name="raar-constellation-columns"></a>**Finite-point RAAR: fragmented columns and sheets** Case 124 · Case 896 | Open · Open | Columns and sheets retain positive leading growth across the 33 sampled starts. [1](../docs/raar-constellations.md) | Boundedness does not control ties or singular circle projections. |
| <a name="raar-constellation-fans"></a>**Finite-point RAAR: fans and sparse branches** Case 611 · Case 1873 | Open · Open | Fans and sparse branches retain positive leading growth across the 33 sampled starts. [1](../docs/raar-constellations.md) | Boundedness does not control ties or singular circle projections. |
| <a name="anderson"></a>**Scalar iteration with acceleration memory** Case 54 · Case 449 | Trapped · Open | The three-history maps have compact global attractors and a locally attracting diagonal root. The scalar iterations converge globally. [1](../docs/attraction-extensions.md#anderson) [2](../docs/anderson-memory.md) | The irregular memory clouds may be transients. |
| <a name="rk45"></a>**RK45 step-size controller** Case 335 · Case 448 | Open · Open | The exact oscillator decays. Bounds for accepted solution values do not control the step proposal, which diverges at zero. [1](#limits-and-obstructions) [2](../docs/rk45-controller/manuscript.md) | No compact global attractor on the unrestricted controller domain. Local trapping is open. |
| <a name="rk23"></a>**RK23 step-size controller** Case 381 · Case 883 | Open · Open | The exact oscillator decays. Bounds for accepted solution values do not control the step proposal, which diverges at zero. [1](#limits-and-obstructions) [2](../docs/rk23-controller/manuscript.md) | No compact global attractor on the unrestricted controller domain. Local trapping is open. |
| <a name="yogi-tanh"></a>**Smooth Yogi memory** Case 2850 | Open · Open | One leading rate is positive in the autonomous run. The library cold start instead approaches the fixed line. [1](#limits-and-obstructions) [2](../docs/yogi-tanh.md) | A compact attractor would have to avoid the fixed line. |
| Case 39 | Open · Open | Two finite-time rates stay positive in this smooth optimizer regime. [1](#limits-and-obstructions) [2](../docs/yogi-tanh.md) | Two expanding directions and local attraction remain unproved. |
| <a name="sinkhorn-balanced"></a>**Matrix scaling with unequal rates** Case 150 · Case 987 | Open · Open | Both row relaxation rates exceed two. Large row coordinates necessarily escape. Two measured exponents remain positive. [1](#limits-and-obstructions) [2](../docs/sinkhorn-unequal-rates.md) | No compact global attractor exists. A local trap for the sampled bands remains open. |
| <a name="yogi-arc"></a>**Yogi parameter-plane candidate** Case 670 | Open · Open | Case 670 retains expansion through five million updates. Each forward orbit is bounded. [1](#limits-and-obstructions) [2](../docs/scalar-optimizer-boundedness.md) [3](../docs/yogi-parameter-plane.md) | The fixed line precludes global compact attraction. A local trap is open. |
| <a name="yogi"></a>**Yogi memory** Case 44 · Case 7590 | Open · Open | Two distinct shapes persist in numerical checks. Each forward orbit is bounded. [1](#limits-and-obstructions) [2](../docs/scalar-optimizer-boundedness.md) [3](../docs/yogi-geometry.md) | The fixed line precludes global compact attraction. A local trap is open. |
| <a name="yogi-expansion"></a>**Yogi: additional expanding regimes** Case 4214 · Case 125 | Open · Open | Two finite-time rates are positive in the selected runs. Each forward orbit is bounded. [1](#limits-and-obstructions) [2](../docs/scalar-optimizer-boundedness.md) [3](../docs/yogi-parameter-plane.md) | The fixed line precludes global compact attraction. A local trap is open. |
| <a name="adamax"></a>**Adamax memory** Case 847 · Case 4099 | Trapped · Open | A connected compact global attractor lies on finitely many sheets of dimension at most two and contains an exact two-cycle. [1](#two-scalar-optimizers) [2](../docs/adamax-structure.md) [3](../docs/adamax-geometry.md) | The expanding subsets and the competing numerical cycles still lack separate attraction proofs. |
| <a name="adabelief"></a>**AdaBelief memory** beta1 = 0.52, beta2 = 0.15 | Trapped · Open | The autonomous map has a connected compact global attractor containing a fixed point and a two-cycle. [1](#two-scalar-optimizers) [2](../docs/adabelief-quadratic.md) | This bound does not isolate the branching component or classify the bias-corrected transient. |
| <a name="fastica"></a>**Finite-sample FastICA** Case 204 · Case 351 | Open · Open | Leading tangent growth persists in high precision. Other starts in Case 351 reach regular motion. [1](../docs/fastica-dynamics.md) | The tripling theorem uses different constructed data. |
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
| <a name="synchronematic"></a>**Synchronematic oscillators** Four particles | Open · Open | The seven reduced angular coordinates lie on a compact torus. The displayed collective observables need not embed it. [1](../docs/synchronematic-research.md) | Compact phase space alone says nothing about attraction to a proper subset. |
| <a name="lce-slider"></a>**Light-driven elastomer slider** Relay model | Open · Open | A stable mechanical filter driven by a bounded light response gives an absorbing bound. [1](../docs/lce-slider-research.md) | Grazing and switching regularity prevent inferring a continuous trapping map from boundedness. |
| <a name="two-strain"></a>**Two-strain epidemic model** Physical fractions | Trapped · Open | The compact invariant population simplex gives a global attracting set relative to that simplex. It includes boundary equilibria. [1](#limits-and-obstructions) [2](../docs/two-strain-research.md) | Neither interior persistence nor a separate chaotic outbreak attractor follows. |
| <a name="optical-relay"></a>**Coupled optical operators** Case 1026 · Case 3054 | Open · Open | Stable filters bound the relay histories. Irregular motion is observed for a finite time. [1](../docs/coupled-operators-research.md) | Passage through all switching configurations is unverified. Capture remains possible. |
| <a name="optical-smooth"></a>**Smooth optical feedback** Irregular history | Trapped · Open | The smooth model has a compact global attractor. At width 0.04, 26 of 32 starts retain positive rates through 100,000 time units. [1](#limits-and-obstructions) [2](../docs/optical-lifetime-extension.md) | A separate irregular attractor has yet to be isolated. |
| Regular history | Trapped · Open | The same global attractor accommodates regular outcomes. Six cohort members show periodic capture. [1](#limits-and-obstructions) [2](../docs/optical-lifetime-extension.md) [3](../docs/optical-cycle-continuation.md) | The cycle closure and stability checks are numerical. |

[Back to case index](#case-index)

### Shape search of 2026-11-21

| Study and panel | Attraction · Dynamics | Result and evidence | Scope |
| --- | --- | --- | --- |
| <a name="shapes-20261121-harmonic"></a>**Six-loop rosette and six-sided spiral lattice** Case 132 · Case 306 | Trapped · Open | Damping and bounded forcing give a connected compact global attractor. Both sixfold shapes retain finite-time expansion. [1](../docs/attraction-extensions.md#bounded-flows-and-cavities) [2](../results/shape_search_20261121/flows/README.md) | No local trap isolates either irregular component. |
| <a name="shapes-20261121-torus"></a>**Nested scrolls and ribbed fans** Case 301027 | Open · Open | Five million steps give leading growth near 0.113. [1](../results/shape_search_20261121/projection/README.md) | Singular projections and asymptotic attraction remain unresolved. |
| Case 370279 | Open · Open | An attracting fixed point is certified at the fan parameters. [1](../results/shape_search_20261121/projection/README.md) | The ribbed fans have no separate trapping certificate. |
| <a name="shapes-20261121-phase"></a>**Three-phase curls and four-phase crescents** Case 2603268 · Case 3203938 | Trapped · Open | Rotations preserve the radius after the affine contraction. A compact global attractor follows. [1](#limits-and-obstructions) [2](../results/shape_search_20261121/maps/README.md) | Three and four observed phases need not count the components of a local attractor. |
| <a name="shapes-20261121-braids"></a>**Different core knots at the same winding and determinant** Case 56014 · Case 114425 | Proved · Proved | Both trapped solenoids have entropy log(4). The first tube cores have distinct Alexander polynomial spans. [1](../research/shape_search_20261121/braids/README.md) | Different first cores alone do not classify the limiting embeddings. |
| <a name="shapes-20261121-rings"></a>**Four-lobed and eight-lobed resonant flows** Case 21253 · Case 20897 | Trapped · Open | A connected attractor off the axis meets every azimuth and attracts every off-axis orbit. [1](../docs/attraction-extensions.md#angular-resonance) [2](../results/shape_search_20261121/flows/README.md) | Four and eight lobes describe sampled geometry. The asymptotic rates remain open. |
| <a name="shapes-20261121-hyper"></a>**A domed shell and a stack of cusps** Case 516308 | Open · Open | The single-torus map also has a certified attracting fixed point. [1](../results/shape_search_20261121/projection/README.md) | Attraction of the shell and both numerical expansion rates remain open. |
| Case 1291273 | Open · Open | Two certified fixed points have respectively one and two unstable directions. [1](../results/shape_search_20261121/projection/README.md) | Neither saddle proves attraction to the cusp stack. |
| <a name="shapes-20261121-rotor"></a>**Eye-shaped crest and folded plume in precession** Case 52506 · Case 51256 | Trapped · Open | Both precession flows admit compact global attractors. Some broader starts in Case 52506 settle numerically. [1](../docs/attraction-extensions.md#bounded-flows-and-cavities) [2](../results/shape_search_20261121/flows/README.md) | Attraction to the displayed irregular components is open. |
| <a name="shapes-20261121-recruits"></a>**Folded recruitment bands and three expanding directions** Case 1008712 | Trapped · Open | A connected local attracting set surrounds the positive unit equilibrium, avoids it and attracts a neighborhood of the plotted start. [1](../docs/attraction-extensions.md#recruitment) [2](../research/shape_search_20261121/delay/README.md) | Density of the orbit and entropy of the folded ring remain open. |
| Case 1025516 | Trapped · Entropy | A connected attracting set has entropy above 0.17 nats per update. The three numerical expansion rates refer to finite observations. [1](../docs/attraction-extensions.md#recruitment) [2](../research/shape_search_20261121/delay/README.md) | The subsystem need not support the observed statistics. |
| <a name="shapes-20261121-pinched"></a>**Quasiperiodic petals and a corrugated rim** Case 156 · Case 1267 | Attracts almost every positive start · Zero typical exponent | An invariant measurable graph attracts positive fibers over almost every base point. The largest typical exponent is zero. [1](../research/shape_search_20261121/pinched/README.md) | The graph is discontinuous almost everywhere. The conclusion is measure-theoretic. |
| <a name="shapes-20261121-knotted-band"></a>**A periodic knot and a nearby chaotic band** Case 28756 | Trapped · Open | An axial sink and a global attracting set coexist with numerical evidence for a knotted cycle. [1](../docs/attraction-extensions.md#angular-resonance) [2](../results/shape_search_20261121/flows/README.md) | Stability and knot type of the smooth cycle are inferred from numerical data. |
| Case 180844 | Trapped · Open | An off-axis attractor contains the off-axis recurrent dynamics. Finite escape tests show long survival away from competing cycles. [1](../docs/attraction-extensions.md#angular-resonance) [2](../results/shape_search_20261121/frontiers/flows/README.md) | An eighth distinct attractor for the irregular band remains open. |
| <a name="shapes-20261121-links"></a>**Interlocking triplets and quartets of periodic orbits** Case 2479 | Trapped · Open | A global attractor exists. Three polygonal cycles have absolute pairwise linking number 30. [1](../docs/attraction-extensions.md#bounded-flows-and-cavities) [2](../results/shape_search_20261121/flows/README.md) | Smooth cycle existence, stability and link type require rigorous enclosures. |
| Case 26471 | Trapped · Open | An off-axis attractor exists. Four polygonal cycles have absolute pairwise linking number six. [1](../docs/attraction-extensions.md#angular-resonance) [2](../results/shape_search_20261121/flows/README.md) | The individual smooth cycles are still numerical. |
| <a name="shapes-20261121-returns"></a>**Helical chain and four curled fins** Case 2189166 · Case 394727 | Open · Separate | Binary shifts for iterates 295 and 104 respectively give entropy bounds log(2)/295 and log(2)/104. [1](../results/shape_search_20261121/projection/snapback/README.md) | Those expanding subsystems need not attract or belong to the observed clouds. |
| <a name="shapes-20261121-knots"></a>**Two knotted limit cycles in cyclic harmonic flows** Case 967 · Case 2160 | Trapped · Open | Damping gives global attraction to a compact set. The two sampled knots have distinct Alexander polynomials. [1](../docs/attraction-extensions.md#bounded-flows-and-cavities) [2](../results/shape_search_20261121/flows/README.md) | The polygon invariants do not certify smooth limit cycles. |
| <a name="shapes-20261121-components"></a>**Attracting sets with four and five components** Case 2303801 · Case 2401313 | Trapped · Open | Separated return boxes give exactly four and five connected components respectively. The four-component proof survives small coefficient changes. [1](../results/shape_search_20261121/maps/README.md) | Entropy and density of the displayed orbits remain unverified. |
| <a name="shapes-20261121-three"></a>**Forked sail and horned cup** Case 6616162 · Case 6583985 | Open · Open | All 17 tested starts have three positive finite rates in each case. [1](../results/shape_search_20261121/projection/three/README.md) | The binary shift certificates for other parameter sets do not transfer. |
| <a name="shapes-20261121-brunnian"></a>**Three coexisting solenoids with inseparable triple links** Case 30300001 · Case 30300007 | Proved · Proved | Each triple consists of three solenoidal attractors. No two alone are inseparable. The triples are ambiently inequivalent. [1](../results/shape_search_20261121/extension/brunnian/README.md) | The claim concerns the prescribed embeddings, with separate basins for the three members. |
| <a name="shapes-20261121-extension-gpu"></a>**Twin density peaks and alternating spatial lobes** Case 409700 | Open · Open | The deformed projection admits an absorbing radial bound. Three numerical rates remain positive. [1](../results/shape_search_20261121/extension/projection/README.md) | Neither a regular trapping domain nor hyperchaos follows. |
| Case 2298665 | Open · Open | Alternation fails in longer runs. Five excursions produce 791 same-side pairs in 50 million iterations. [1](../results/shape_search_20261121/frontiers/projection/README.md) | A separating plane for the short sample does not prove a two-cycle of lobes. |
| <a name="shapes-20261121-extension-components"></a>**Fourteen and twelve connected components** Case 2000254 · Case 2302642 | Trapped · Open | Exactly fourteen and twelve nondegenerate connected components are certified. The starts enter the traps at steps 57 and 284. [1](../results/shape_search_20261121/extension/maps/README.md) | An entropy bound for these two sets remains open. |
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
| Case 5529 | Trapped · Open | Four certified annular components follow the order 1, 3, 2, 4. The start enters the trap on step nine. [1](../results/wow_search_20261122/symmetry/README.md) | The two-ring entropy argument does not automatically apply. |
| <a name="forms-20261122-odd-cycles"></a>**Three and five nested rings force chaos in the gaps** Case 205188 · Case 202080 | Trapped · Separate | The local attractors have three and five components. Their permutations force positive entropy in the intervening gaps. [1](../results/wow_search_20261122/symmetry/README.md) | The gap itineraries do not prove positive entropy on the attracting bands. |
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
