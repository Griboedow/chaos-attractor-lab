# Singular and symbolic starts inside one rounding cell

For the [forked sail](../results/shape_search_20261121/projection/three/case-6616162.json)
and the [horned cup](../results/shape_search_20261121/projection/three/case-6583985.json),
the exact archived initial point has strong finite-time expansion in **all three**
directions. Inside the same binary128 rounding cell there are starts for every
infinite itinerary in the [expanding return graph](product-closures.md#expanding-returns).
None belongs to any regular attracting basin. The same cell also contains
starts that land on the torus projection axis.

Let $`X_0`$ denote the vector obtained by reading the three recorded
`initial` coordinates as binary64 values and lifting them exactly to the reals.
The iterates below use the real map at the
[recorded parameters](product-closures.md#exact-maps-and-verification).

| Case | Horizon $`n`$ | Minimum singular value of $`DF^n`$ exceeds | Distance of constructed starts to $`X_0`$ | Steps to the entire return base | Steps to the axis for one start |
| --- | ---: | ---: | --- | ---: | ---: |
| 6616162 | 7,677 | $`2^{104}`$ | Between $`2^{-188}`$ and $`2^{-187}`$ | 13,677 | 13,799 |
| 6583985 | 7,363 | $`2^{109}`$ | Between $`2^{-215}`$ and $`2^{-214}`$ | 13,363 | 13,481 |

The derivative bound holds throughout the closed Euclidean ball of radius
$`2^{-3500}`$ about $`X_0`$. Each initial annulus contains a smooth copy of
the **entire three-dimensional base ball**, mapped onto that ball by the
tabulated iterate.
The upper distance bounds are smaller than the minimum binary128 half-spacing
$`2^{-116}`$ of the three coordinates.

Two [deformed tori](../results/shape_search_20261121/extension/projection/README.md)
admit the same inverse construction. The following rows concern the initial
annuli only. They make no derivative claim at the exact archived point.

| Case | Distance to $`X_0`$ | Steps to the entire return base | Steps to the axis for one start |
| --- | --- | ---: | ---: |
| 409700, affine scaling | Between $`2^{-349}`$ and $`2^{-348}`$ | 36,369 | 36,929 |
| 2298665, quadratic shear | Between $`2^{-201}`$ and $`2^{-200}`$ | 64,823 | 66,353 |

For all four cases no regular attracting basin contains the whole open ball of the
listed upper radius around $`X_0`$. The proof leaves the infinite-time behavior
of $`X_0`$ itself open. It gives no lower bound for the volume of the
exceptional starts.

## Verification

Run `python research/frontier/residual_tori.py` with `python-flint==0.9.0`.
The [verifier](../research/frontier/residual_tori.py) rechecks the local,
long and singular branches in the [original records](../records/product-branches.json).
It regenerates the long connecting paths and needs no saved numerical orbit.

### Forward transport

Use dyadic centers $`x_i`$ from successive midpoint evaluations at 3,640 bits,
starting at $`X_0`$. Write $`J_i`$ for the interval derivative on the
coordinate cube of radius $`2^{-310}`$ around $`x_i`$. The code also checks
all projection denominators on these cubes. The exact mean-value derivative
between two points of a cube belongs to $`J_i`$ by convexity of the interval
matrix. Let $`e_i`$ bound $`\|F(x_i)-x_{i+1}\|_2`$.

At the beginning of each block of at most 144 updates take the incoming
Euclidean radius $`w`$, put $`M=I`$ and $`d=0`$. For each step update

```math
M\gets J_iM,\qquad d\gets\|J_i\|_2d+e_i,\qquad
r=\|M\|_2w+d.
```

The displacement is the product of mean-value matrices applied to the
incoming displacement, plus accumulated residuals of norm at most $`d`$.
All the intermediate radii are strictly below $`2^{-310}`$. At each block
boundary replace $`w`$ by the final $`r`$. This preserves the directions of
the linear errors within a block. All matrix norm bounds use
$`\|M\|_2^2\le\|M^\top M\|_\infty`$.

The interval inverses $`J_i^{-1}`$ exist. In each block multiply them in
increasing index order with the earliest factor on the left. The product
of the block norm bounds is strictly below the reciprocal of the stated
minimum gain. This bounds the inverse derivative uniformly.

### Reaching the base ball

Write $`S=c+B\overline{B}_R(0)`$ for the original return base. Its local
inverse branch $`g`$ of $`F^2`$ contracts by $`q<1`$ in the norm
$`\|v\|_B=\|B^{-1}v\|_2`$. Refine a dyadic point $`p`$ by Newton iteration.
Both $`p`$ and $`F^2(p)`$ are in the base, so uniqueness gives
$`g(F^2(p))=p`$. The distance from $`p`$ to the fixed point of $`g`$ in this
norm is at most $`q\|F^2(p)-p\|_B/(1-q)`$. Consequently every point in
$`g^{3000}(S)`$ is within Euclidean distance

```math
\|B\|_2\left(\frac{q}{1-q}\|F^2(p)-p\|_B+2Rq^{3000}\right)
<2^{-640}
```

of $`p`$. The repeated local inverse accounts for the extra 6,000 steps.
For Cases 409700 and 2298665 use 10,500 and 17,000 repetitions respectively
in place of 3,000, with the same strict radius test.

### Inverting the long approach

With $`z_n=p`$, propose preceding centers $`z_i`$ by midpoint Newton
iteration from the forward centers. Start with $`w=2^{-640}`$ at the target.
Use interval inverses $`L_i`$ of the derivative matrices on the cubes of
radius $`2^{-310}`$ about $`z_i`$, and bound the new residual
$`e_i=\|F(z_i)-z_{i+1}\|_2`$ from above. Proceed in decreasing index order
with the same block resets, now using

```math
M\gets L_iM,\qquad d\gets\|L_i\|_2(d+e_i),\qquad
r=\|M\|_2w+d<2^{-310}.
```

To justify existence, let $`y`$ be a target already reached in the backward
induction. For $`\|u\|_2\le 2^{-310}`$ let
$`D(u)=\int_0^1 DF(z_i+tu)\,dt`$. Its inverse belongs to $`L_i`$.
The continuous map

```math
u\longmapsto D(u)^{-1}(y-F(z_i))
```

takes the closed ball into its interior by the displayed recurrence, which
encloses every choice of such a matrix. Brouwer's theorem supplies a fixed
point. Two distinct preimages in this ball would give a singular mean-value
matrix on their joining segment. Thus the preimage is unique, and the inverse
function theorem gives smooth dependence on the target. Induction proves
the entire pullback. The distance from $`z_0`$ to the recorded start with the
final error radius added and subtracted gives the reported annulus.

For the deformations the Newton seeds come from a guide of length 15,369
or 30,823. Starting at the archived point, round each coordinate down to
the grid of spacing $`2^{-478}`$ or $`2^{-587}`$ after each step respectively.
These guides select branches only. The inverse proof checks all links of
the real map, with the original 220-bit chart and 1,040-bit Newton proposals.
It compares the final pullback directly with the exact archived start.
In Case 2298665 the [separate gate test](frontier-projection-gate.md)
also carries a whole arc of singular inputs and limiting successors
separated by more than 2.80 back to the initial annulus.

Every itinerary in the original return graph now has a realizing start in
that annulus. The [singular escape construction](product-closures.md#singular-escapes)
gives an axis hit from the same base after 122, 118, 560 or 1,530 further steps. It gives
axis hits arbitrarily near every coded base point as well. The continuous
inverse just proved transports those accumulating singular starts back to
the initial annulus. An open basin on which all iterates are regular cannot
contain any of their limit points.

## Size of the exceptional sets

Each of the four annuli contains a **positive-dimensional set of
forever-regular starts outside every regular attracting basin**.
There are also smooth arcs of starts at which the orbit terminates.
Indeed the inverse test for the last reflected vector $`V=2m-x`$
has invertible derivative at the specified axial target. Varying the
target height slightly gives a smooth arc by the inverse function theorem.
All preceding projections are regular and the base inclusion is strict.
The regular inverse steps therefore carry a sufficiently short arc into
the annulus. Longer inverse prefixes give such arcs accumulating at each
of the coded starts.

For the first assertion use the compact regular base set $`K_0`$ of
[the original construction](product-closures.md#expanding-returns).
Let $`g,h`$ denote its two inverse returns. The compact pieces
$`g(K_0),h(K_0)`$ have positive separation $`\delta`$ because the fixed
marker time of a long return distinguishes it from a short one followed
by any continuation. On each piece the corresponding forward return
has a finite Lipschitz bound $`C>1`$ by smoothness on a neighborhood and
compactness. Two codes first differing after $`k`$ shared returns
therefore start at distance at least $`\delta C^{-k}`$. Under fair
independent choices, balls of diameter below this distance have mass
at most $`2^{-k}`$. The covering argument gives Hausdorff dimension at
least $`\log 2/\log C>0`$. Since the finite forward iterate from the
annulus back to the base is Lipschitz on the compact pulled-back set,
that set has at least the same dimension. The inverse pullback is smooth,
so it also preserves the original set's zero three-dimensional volume.
