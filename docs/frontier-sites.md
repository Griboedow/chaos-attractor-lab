# Hyperbolic saddles within six finite-site RAAR experiments

[Portraits and parameters](raar-constellations.md) · [Earlier obstructions](projection-closures.md#finite-site-obstructions) · [Verifier](../research/frontier/site_horseshoes.py) · [Exact inputs](../results/raar-constellations/runs/raar-constellation-long01/report.json)

**2026-12-12.** At each of the six stored parameter sets the real map contains a uniformly hyperbolic compact invariant Cantor set $`\Lambda`$. Its dynamics are conjugate to a two-sided shift on a graph with two loops. **This set is a saddle.** The set of initial points approaching it has zero volume, even though its Hausdorff dimension exceeds two inside a ball of radius $`2^{-256}`$ about the archived start.

These witnesses rule out a common regular attractor for the entire rounding cell, even if only regular starts are considered. No orbit approaching $`\Lambda`$ approaches any compact regular invariant set attracting a neighborhood uniformly. The precise asymptotic destination of the archived point remains undecided. A finite portrait does not specify $`\Lambda`$.

| Case | Loop lengths $`p,q`$ | Entropy greater than | Every multiple of | From least period |
| --- | ---: | ---: | ---: | ---: |
| 124 | 1,604 and 7,307 | 0.000185653 | 1 | 11,720,429 |
| 611 | 617 and 2,204 | 0.000558988 | 1 | 1,359,869 |
| 896 | 1,060 and 5,236 | 0.000267283 | 4 | 1,387,544 |
| 1504 | 104 and 237 | 0.004302208 | 1 | 24,649 |
| 1725 | 639 and 794 | 0.000971358 | 1 | 507,367 |
| 1873 | 1,132 and 2,585 | 0.000394795 | 1 | 2,926,221 |

Each row describes only the certified subsystem. Entropy is per update using natural logarithms. All its periodic points have one unstable direction.

## The exact initial point

The start $`X_*`$ is the exact binary64 lift of `(0.317, -0.211, 0.419)`. On the whole closed cube of max radius $`2^{-440}`$ centered there, the first $`N`$ updates follow the same sites as the nearby saddle witnesses and satisfy

```math
\|D F^N(X)(1,0,0)\|_2 > 2^{300}.
```

If the site code is periodic starting at or before update $`\lfloor N/2\rfloor`$, the period is at least the last column. This is the **exact shortest finite period** of the suffix of length $`N-\lfloor N/2\rfloor`$, counting the initial site at update zero. A later onset of periodic switching remains possible.

| Case | $`N`$ | Suffix period |
| --- | ---: | ---: |
| 124 | 7,613 | 3,710 |
| 611 | 4,819 | 2,410 |
| 896 | 5,411 | 2,703 |
| 1504 | 1,689 | 830 |
| 1725 | 2,236 | 1,118 |
| 1873 | 5,916 | 2,855 |

## Period bounds independent of the transient

There is a second restriction on any **eventually** periodic nearest-site code. For every regular orbit, regardless of starting point or onset time, its least eventual period must meet the following lower bound.

| Case | 124 | 611 | 896 | 1504 | 1725 | 1873 |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Minimum possible period from the exclusions | 7 | 7 | 10 | 9 | 7 | 8 |

These are necessary conditions. Existence at the listed lengths is not claimed. A periodic code need not imply a periodic state.

**Proof.** Any eventually repeating word of length $`m`$ on a regular bounded orbit gives a bounded two-sided limiting trajectory. Shift by increasing multiples of $`m`$ and take a diagonal subsequence, retaining the normalized horizontal directions as well as the states. In this limit the chosen sites satisfy non-strict nearest inequalities. At zero projection radius allow arbitrary directions of norm one. For period one the [single-site obstruction](projection-closures.md#excluding-a-single-site) gives strict point or disk exclusions, also valid on the limiting trajectory. In the exceptional branch of Case 611 the same plane and disk estimates use strict numerical slack. They bound the limiting radius by at most $`0.32`$ even with a non-strict nearest inequality, using $`\|X'_{xy}-s_{xy}\|=\beta|r-1|`$ also at zero. Thus on the **original regular tail** the radius is eventually below $`0.33`$, by subsequence compactness. The component of $`2s_{xy}-X_{xy}`$ perpendicular to $`s_{xy}`$ then expands uniformly in absolute value, forcing it to vanish. A negative signed radius would give a next radius greater than $`0.33`$. Positive signed radii would converge to $`(\|s_{xy}\|-\beta)/(1-\beta)\lt0`$, impossible.

For lengths two and above, run `python research/frontier/site_periods.py`. The [driver](../research/frontier/site_periods.py) transfers the stored bit patterns to the [interval checker](../research/frontier/site_periods.cpp). It uses IEEE binary64 with subnormals, round-to-nearest, correctly rounded square root, disabled fused contraction and adjacent-float outward bounds. It enumerates the strictly lexicographically minimal rotations, one per primitive cyclic word, through the length immediately below each listed bound.

For fixed word $`s_0,\dots,s_{m-1}`$ the bounded full height solution is unique. Compose the $`m`$ affine updates starting at zero, divide the result by $`1-\beta^m`$, then propagate the result around the word. Each phase starts with a horizontal box $`[-256,256]^2`$. The coordinatewise estimate $`256\beta+\beta+|1-2\beta|\max_s\|s_{xy}\|_\infty\lt256`$ proves this enclosure by iteration from the bounded past.

Split a phase box into closed rectangles. Eliminate a rectangle only when a required nearest-site inequality fails throughout, or when continued interval propagation along the word fails one of these inequalities or misses a current phase box. Projection bounds use both normalized coordinates in $`[-1,1]`$ when the radius interval reaches zero. Replace the next phase box by the rectangular hull of the surviving first images intersected with its previous box. This preserves every possible full trajectory inductively. All enumerated words produce an empty phase.

## Verification of the orbit equations

Run `python research/frontier/site_horseshoes.py` with `python-flint==0.9.0`. The script regenerates the certificate from four integer indices per case, 512-bit Arb arithmetic and the stored hexadecimal sites and relaxation factor. Binary64 iteration proposes tube widths. Every accepted width is lifted exactly and checked again by ball arithmetic.

For the unique nearest site $`s`$, write $`w=(2s-X)_{xy}`$, $`r=\|w\|`$, $`u=w/r`$. The update and its horizontal derivative are

```math
F(X)=\beta X+\beta(u,0)+(1-2\beta)s,\qquad
J=\beta\left(I-\frac{I-uu^T}{r}\right).
```

Vertical differences contract by $`\beta`$ on a common branch. The horizontal second derivative has norm at most $`2\beta/r^2`$. Indeed the derivative of the orthogonal projector $`uu^T`$ in a unit direction has norm at most $`1/r`$, since the derivative of $`u`$ is perpendicular to it. Differentiating the reciprocal adds at most another $`1/r^2`$.

The four indices are $`a,h,v,w_0`$ in `RETURNS`. Generate consecutive dyadic centers from $`X_*`$ through index $`w_0-1`$ by taking midpoints after every update. Take a horizontal frame $`H_i`$ whose columns are a transported vector and its quarter turn. Start with the identity, apply $`J`$ to the first column and take dyadic midpoints after normalizing. The columns have common length $`n_i>0`$. Neither the frames nor the centers have to solve an exact recurrence.

The allowed edges are consecutive steps, a closing edge $`w_0-1\to a`$ and an extra edge $`v-1\to h`$. The common departure is $`W=v-1`$. Its two return paths have lengths $`p=v-h`$ and $`q=w_0-a`$. Use local coordinates $`(x,y,z)`$ at center $`i`$ with physical displacement $`(H_i(x,y)^T,z)`$. Write the three positive box radii as $`A_i,B_i,Z_i`$ and put $`R_i=n_i(A_i+B_i)`$.

For every competing site the difference of squared distances is affine. The verifier checks positivity at the center after subtracting the horizontal gradient norm times $`R_i`$ and the vertical gradient magnitude times $`Z_i`$, with an additional $`2^{-64}`$ in each radius for the prefix proof. Each tube excludes $`r=0`$ and $`r=1`$, so all branches have invertible derivatives there.

For an edge $`i\to j`$, write its update in local coordinates as

```math
(x',y',z')=(f,g,k)+(P x+Q y,S x+T y,\beta z)+(U,V,0).
```

The constant includes the entire defect at the center. The linear part is evaluated there and the remainder vanishes there. Each horizontal partial derivative of either remainder is bounded by

```math
D=\frac{2\beta R_i n_i}{(r_i-R_i)^2 n_j},\qquad E=D(A_i+B_i).
```

Here $`r_i`$ is the central radius. With $`c=9999/10000`$, the verified inequalities are

```math
\begin{aligned}
|f|+A_j+|Q|B_i+E &\lt c|P|A_i,\\
|g|+|S|A_i+|T|B_i+E &\lt cB_j,\\
|k|+\beta Z_i &\lt cZ_j.
\end{aligned}
```

On any doubly infinite walk, update $`x_i`$ backwards by $`(x_j-f-Qy_i-U)/P`$ and $`y_j,z_j`$ forwards by the original equations, using the old coordinates throughout. In the supremum norm divided componentwise by the radii these inequalities give a self-map with Lipschitz constant at most $`c`$. Thus there is exactly one orbit following that walk inside the prescribed boxes. Finite iterations from zero depend on only finitely many symbols at each position and converge uniformly. This gives continuous dependence on the walk.

On a forward walk starting at index zero fix any initial $`y,z`$ in their two intervals. The same proof works. Both radii are $`2^{-395}`$ and $`A_0\lt2^{-265}`$, placing the entire family inside the claimed ball. After reaching $`W`$, extend the future walk arbitrarily to a two-sided walk. The two solutions converge to one another because at distance $`m`$ from the join their first $`m`$ contraction iterations from zero agree. All these points therefore approach $`\Lambda`$.

### Finite derivative verification

For the initial cube the script instead propagates absolute coordinate bounds forward, starting at $`2^{-440}`$ in all three directions. At each step replace $`A_i,B_i`$ in the remainder bound by these new horizontal bounds. The horizontal physical error and the vertical error stay below $`2^{-64}`$ before every update. The nearest-site margins above apply. The test on the denominator is repeated. For derivative components with absolute bounds $`X,Y`$, add $`D(X+Y)`$ to the absolute linear update in each row. A lower bound $`L`$ for the first absolute component updates to $`|P|L-|Q|Y-D(X+Y)`$. The last bound is converted to physical units using $`n_N`$. All suffix periods are checked by direct site comparisons.

## Why the coding is exact

Use abstract loops joined only at $`W`$, keeping separate copies of any shared path. Label each loop by the sites **after** departure up to and including return. The inner word of length $`p`$ is primitive. The first $`p`$ symbols of the outer word differ from the inner word and occur only at outer beginnings. The verifier tests every interior offset in every pair of words, which suffices since the shortest word has length $`p`$.

Two equal states have identical future symbols. If the future contains an outer beginning, both walks therefore synchronize at its departure. Otherwise both eventually repeat the inner loop, and primitivity forces phase agreement. At any common departure the first $`p`$ following sites distinguish the next loop.

To determine the past at a common departure, consider the two vertical affine returns with slopes $`\beta^p,\beta^q`$. For this calculation rotate the last symbol of each word to its front, since the current site acts before advancing. The verifier checks distinct fixed heights by cross multiplication modulo 1,000,000,007, where powers of two are invertible. It also checks $`\beta^p+\beta^q\lt1`$. The interval between the fixed heights maps to two disjoint subintervals. Every bounded full history lies in that interval by contraction from the past. Thus the height determines the preceding loop and its initial height recursively. The coding is injective, hence a homeomorphism by compactness.

The entropy $`H`$ solves $`e^{-pH}+e^{-qH}=1`$. Indeed the generating function of all concatenations is $`1/(1-z^p-z^q)`$, and arbitrary finite paths need bounded extensions at either end. The individual loop lengths and all $`ip+jq`$ with positive integers $`i,j`$ are precisely the least periods. A cyclic word with one run of each type has a unique transition in each direction and cannot be a power. Writing $`d=\gcd(p,q)`$, every multiple of $`d`$ above $`pq/d`$ is a mixed sum. Choose $`1\le i\le q/d`$ matching the required residue modulo $`q`$. The remainder is a positive multiple of $`q`$.

### Hyperbolicity and exclusion from regular basins

The same contraction applies to the linearized orbit equation. On the future half-line prescribe the two stable coordinates at the origin and solve for a bounded tangent sequence. On the past half-line prescribe the first coordinate instead. These spaces have dimensions two and one. Their intersection is zero by uniqueness of the bounded two-sided solution with zero forcing. The spaces are invariant by invertibility and continuous by uniform convergence of the contraction iterations. At distance $`m`$ from a prescribed boundary the first $`m`$ iterations from zero have no contribution from it, so the solutions decay exponentially in their respective directions. The finitely many frames and radii give uniform equivalence to the Euclidean norm.

Any orbit approaching a compact regular neighborhood attractor must have an eventually periodic site code by the [finite-subcover argument](projection-closures.md#why-rational-heights-are-necessary). Indeed the finitely many open balls with fixed future codes together contain a neighborhood of the attractor. Walks with non-eventually-periodic futures are dense in the graph and their site codes cannot be eventually periodic, by the markers. The basin of a regular neighborhood attractor is open along regular trajectories by finite-time continuity. Thus it misses all of $`\Lambda`$. The attractor itself would be disjoint from $`\Lambda`$, so no orbit can approach both compact sets.

## Size of the basin of the saddle

Write $`B`$ for the set of regular starts with distance to $`\Lambda`$ tending to zero. The table gives **strict** Hausdorff dimension bounds. The lower bound for $`B`$ already holds in the $`2^{-256}`$ ball and the upper bound applies globally. In particular $`\Lambda`$ is not even an attractor under a positive-volume basin criterion.

| Case | Inner growth bits | Outer growth bits | Lower bound for $`\dim_H B`$ | Upper bound for $`\dim_H B`$ | Lower bound for $`\dim_H\Lambda`$ |
| --- | ---: | ---: | ---: | ---: | ---: |
| 124 | 59–63 | 268–274 | 2.007015 | 2.007295 | 0.019401 |
| 611 | 47–56 | 189–202 | 2.008833 | 2.009862 | 0.018047 |
| 896 | 61–68 | 315–324 | 2.006146 | 2.006519 | 0.023669 |
| 1504 | 22–23 | 52–54 | 2.027597 | 2.028743 | 0.089489 |
| 1725 | 69–71 | 93–94 | 2.012203 | 2.012441 | 0.044822 |
| 1873 | 50–52 | 119–122 | 2.012211 | 2.012598 | 0.015105 |

For each loop the pair $`l,u`$ bounds two types of growth. The upper Lipschitz bound in unscaled local coordinates with max norm is $`2^u`$ for points following the loop. Multiply the horizontal absolute derivative matrices with $`D`$ added to every entry. Apply the result to the vector of ones. This is valid for chords since every individual box is convex. The vertical factor is smaller than one.

For the lower bound assume $`|\Delta x|/A_i`$ dominates both other normalized differences. The tube inequalities imply that it increases strictly at the next step while the other normalized differences stay smaller. The initial slope bound $`b=B_W/A_W`$ for $`|\Delta y/\Delta x|`$ can thus be sharpened at each step by

```math
G=|P|-D-(|Q|+D)b,\qquad
b'=\min\left(\frac{B_j}{A_j},\frac{|S|+D+(|T|+D)b}{G}\right).
```

The checked product of the positive $`G`$ over a loop exceeds $`2^l`$. This bounds the expansion of the first component from below on that cone.

Let $`s(t_1,t_2)`$ be the positive root of $`2^{-s t_1}+2^{-s t_2}=1`$. Put $`s_-=s(u_1,u_2)`$ and $`s_+=s(l_1,l_2)`$. Then

```math
2+s_-\le\dim_H B\le 2+s_+,\qquad
\dim_H\Lambda\ge s_-+\frac{H}{-\log\beta}.
```

**Upper bound.** At $`W`$ fix a finite loop prefix and let $`L`$ sum its lower growth bits. Partition the two stable coordinates in normalized units at mesh $`2^{-L}`$. Two points of the prefix over one square differ by at most $`2\cdot2^{-L}`$ in normalized first coordinate, either directly by cone failure or by expansion and bounded final width. Thus the prefix requires at most $`C2^{2L}`$ balls of radius $`C2^{-L}`$. Summing over all prefixes of a fixed number of loops gives vanishing Hausdorff cost at every exponent above $`2+s_+`$.

Every orbit approaching $`\Lambda`$ eventually follows the graph boxes. Choose nearest points on $`\Lambda`$ at each late time. Successive choices differ from the images of their predecessors by a quantity tending to zero. The finitely many current graph vertices have disjoint compact images by injectivity, so the successive vertices follow edges. Strict interior inclusion of the coded states places the approaching orbit in those same boxes. It reaches $`W`$ after finitely many more steps. Taking countably many inverse images preserves the upper bound since the map is locally diffeomorphic off the critical cylinders $`r=1`$, themselves of dimension two.

**Lower bounds.** Give future loops independent weights $`2^{-s_-u_i}`$. At $`W`$ the two choices are separated by a positive distance because the corresponding compact families have different future labels. This also applies after the prefix from the initial cube. If a ball of radius $`r`$ meets two different futures, follow their common loops until the first split. With $`U`$ the sum of the common upper growth bits, $`2^U r`$ must exceed a fixed positive constant, allowing a fixed Lipschitz factor for the entrance path. Thus the common prefix of all futures in the ball has mass at most $`Cr^{s_-}`$. A single future has zero mass.

For the entrance family use independent uniform area on the two prescribed stable coordinates. Their projection contributes another factor $`Cr^2`$. For the invariant set at $`W`$ use independent past loop weights $`e^{-Hp},e^{-Hq}`$. The disjoint height intervals give the same common-prefix argument backwards, now with expansion factors $`\beta^{-p},\beta^{-q}`$. This supplies the vertical factor $`Cr^{H/(-\log\beta)}`$. Summing the resulting ball mass estimates over any cover gives the stated dimension bounds. The verifier checks the rounded inequalities by substitution in the strictly decreasing exponential sums.
