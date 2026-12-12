# Smooth knots, attracting bands and linked cycles

[Lab](../README.md) · [Initial study](../results/shape_search_20261121/flows/README.md) · [Archived coefficients and starts](../results/shape_search_20261121/flows/manifest.json) · [Angular verifier](../research/frontier/flow_bands.py) · [Triplet verifier](../research/frontier/flow_triplet.py)

At the **original portrait coefficients**, two attracting sets of positive entropy contain saddle orbits of knot type $`T(2,7)`$. Each band also contains periodic trajectories of infinitely many knot types. A third $`T(2,7)`$ orbit is itself attracting at a different parameter value. Two further equations support linked families of attracting periodic orbits. The results below are for the smooth autonomous ODEs. Knot types are stated up to reflection.

| Case | Attracting dynamics | Certified least period of the specified orbit or orbits |
|---|---|---:|
| 28756 | One attracting $`T(2,7)`$ and a separate [axial sink](attraction-extensions.md#angular-resonance) | (26.57967, 26.57969) |
| 180844 | Attracting band, entropy $`>0.044`$, saddle $`T(2,7)`$ inside | (26.65374, 26.65376) |
| 200949 | Attracting band, entropy $`>0.138`$, saddle $`T(2,7)`$ inside | (15.52864, 15.52866) |
| 26471 | Four attracting trefoils, absolute pairwise linking number 6 | (5.82839, 5.82840) |
| 2479 | Three attracting nontrivial knots, absolute pairwise linking number 30 | (94.6085704, 94.6085708) |

Every listed attracting cycle is locally exponentially attracting. Each band is a compact connected invariant set of zero three-dimensional volume attracting an open neighborhood. Entropy is topological entropy of the time-one map restricted to that set, with natural logarithms. For each of the five cases the corresponding archived initial state is in the asserted basin. For a band this means attraction to the set. It does not assert that a particular trajectory is dense in the set or has a positive asymptotic Lyapunov exponent.

The axial coefficient for Case 180844 here is $`-0.3538341347835525`$. The [eight-attractor result](frontier-flow-eight.md) uses $`-0.3565729815035729`$ on the same parameter path.

## Equations and verification

Use the binary64 coefficients and starts in `cases` for the two bands and `stable_cycles` for the other three rows, each interpreted as exact real data. Recompute the proofs from the repository root with Python 3 and GNU C++20 on x86-64.

```shell
python research/frontier/flow_bands.py
python research/frontier/flow_triplet.py
```

Both programs build in temporary directories. The two computations use the [interval arithmetic](../research/frontier/flow_eight_intervals.hpp) and [time and derivative enclosures](../research/frontier/flow_eight_solver.hpp) of the [section proof](frontier-flow-eight.md#validated-integration). They check a time tube by strict inclusion and bound the derivative through that entire tube. The center Taylor remainder uses order 14. The variational remainder uses order 8 in the angular examples and 9 in the Cartesian example. The moving basis is inverted by interval cofactors, and the final event is located by a two-sided bracket with a nonzero normal velocity. The proof uses the variational matrix at the event and projects it back to the section along the field.

For the first four cases write $`n=p_0`$, $`q=n\arg(x+iy)`$, $`\ell=r\sqrt{2/(1+r^2)}`$ and $`u=\ell^2`$, where $`r=\sqrt{x^2+y^2}`$. The [angular driver](../research/frontier/flow_bands.cpp) uses

```math
\begin{aligned}
\dot\ell&=\frac{\ell}{2}
  \left[(2-u)(p_1+p_2z+p_6\ell^{n-2}\cos q)-u\right],\\
\dot z&=-p_7z+p_8(u-1)+p_9\ell^n\cos(q+p_{10}),\\
\dot q&=n\left(p_3+p_4z+p_5\frac{u}{2-u}-p_6\ell^{n-2}\sin q\right).
\end{aligned}
```

Changing radius from $`r`$ to $`\ell`$ preserves its order. On any compact part used here this change extends to an ambient radial homeomorphism by continuing it strictly increasingly to infinity past the region of interest. Number rays by $`s`$ in physical angles $`2\pi s/n`$. The step length is $`1/64`$ in Cases 28756 and 180844, $`1/128`$ in Case 200949 and $`1/8192`$ in Case 26471.

## Two attracting bands

For the two bands $`n=7`$. Start over a ray at local angle zero, use $`(z,d)`$ as section coordinates, and set $`d=\ell-g(z-c)`$. The following quartic coefficients are in ascending powers. The shift and polynomial are binary64 constants. The region bounds are rational decimals.

| Case | Shift $`c`$ | Coefficients of $`g`$ | Height interval | Halfwidth in $`d`$ |
|---|---:|---|---|---:|
| 180844 | 0.9006 | 0.9303897, −0.40141, 3.84257, −54.1941, 855.894 | [0.875500, 0.924900] | 0.000045 |
| 200949 | −0.209 | 0.9416707, 0.05574, 0.2709, 0.5045, 1.052 | [−0.283000, −0.134000] | 0.000010 |

Let $`B`$ be the resulting closed rectangle. Use the sign $`\sigma=+1`$ for 180844 and $`\sigma=-1`$ for 200949. Define $`R`$ in the same section coordinates at the event $`q=4\pi\sigma`$. The verifier divides the full rectangles into 15,440 and 4,139 closed cells respectively. It proves all of the following on every cell.

- The angular speed has strict sign $`\sigma`$ throughout. At the intermediate half-angle $`2\pi\sigma`$ the height is outside the defining interval. This test corrects the slab's initial height by the ratio of height to angular speed times the angular displacement.
- The event returns strictly inside $`B`$. The flights take less than 3.9 and 2.5 time units, respectively, and more than 3.7 and 2. The resulting passages are first returns to the seven copies of $`B`$.
- The integral of the divergence in $`(\ell,z,q)`$ is below $`-2`$. The absolute initial angular speed is below 14 and the final one exceeds 2. The section area multiplier in $`(\ell,z)`$ is therefore less than $`7e^{-2}<1`$, by the flux formula in the [zero-volume argument](frontier-flow-eight.md#zero-volume).

Since the ray label changes by $`2\sigma`$ modulo seven, the sweep of the seven copies of $`\bigcap_{j\ge0}R^j(B)`$ is connected. The [nested-section argument](frontier-flow-eight.md#construction-of-the-eighth-attracting-set) proves invariance and uniform attraction of an open neighborhood. The section has zero area by the area multiplier and hence the sweep has zero volume. Projecting the original Cartesian starts onto their first certified high or low section gives strict entry before time 4 in each case.

### A binary code inside each band

All rectangles below use the full transverse interval. In each row, $`R^k`$ sends the two outer vertical faces below both rectangles and the two inner vertical faces above both. The tests include all transverse values at those faces and subdivide the interval image between successive flights.

| Case | $`k`$ | First height interval | Second height interval |
|---|---:|---|---|
| 180844 | 4 | [0.881552, 0.890444] | [0.890690, 0.900694] |
| 200949 | 2 | [−0.233830, −0.179072] | [−0.178328, −0.136235] |

By path restriction and compactness as in the [covering argument](frontier-flow-eight.md#entropy-from-the-23-old-rectangles), every bi-infinite binary sequence occurs on the attracting set. The code need only specify visits every $`k`$ flights. There is no requirement to return to the original ray at each coded observation. The seven-copy section has a positive minimum return time, and close continuous trajectories must pair their successive crossings in order. With flight bound $`T`$ this gives $`h_{\mathrm{top}}\ge\log(2)/(kT)`$. The verifier uses the first three positive terms of $`2\mathrm{arctanh}(1/3)`$ for the numerical lower bounds.


## Smooth seven-crossing knots

Use $`n=7`$, the two directed returns above, and the same positive-angle return for Case 28756. Let $`P`$ denote this reduced return in $`(\ell,z)`$. The certified squares have binary64 halfwidth $`10^{-8}`$ and these binary64 centers $`a`$.

| Case | $`\ell`$ | $`z`$ |
|---|---:|---:|
| 28756 | 0.9696579853699975 | 0.8602351835251286 |
| 180844 | 0.9281441154813824 | 0.9064952524412219 |
| 200949 | 0.9404933636572231 | −0.2327594194066876 |

Write $`J`$ for the interval matrix enclosing $`DP`$ on a whole square. The code constructs a point preconditioner $`C`$ from the interval inverse of $`I-J`$, checks that $`C`$ is invertible, then proves

```math
\|C(P(a)-a)\|_\infty<10^{-10},\qquad
\|I-C(I-J)\|_\infty<0.1.
```

Thus $`x\mapsto x+C(P(x)-x)`$ contracts the square strictly into itself. Its unique fixed point there is a fixed point of $`P`$. In Case 28756 the return itself also maps the square strictly inside with derivative norm below 0.67. The archived start enters the corresponding square at a rotated ray before time 2.

For the other two cases the square is inside the band rectangle, and $`\det(I-J)>0`$, $`\det(I+J)<0`$ hold throughout. The characteristic polynomial is negative at $`-1`$ and positive at $`1`$, so one multiplier lies below $`-1`$ and the other strictly between $`-1`$ and $`1`$. Each fixed point therefore gives a saddle orbit in its attracting band. After seven reduced flights the transverse multipliers are their seventh powers.

### Identifying the braid

Along each such orbit $`q`$ is strictly monotone. The meridional position $`w(q)=(\ell,z)`$ repeats after an advance of $`4\pi\sigma`$ and has two distinct values over each physical angle. To check the last assertion and the twisting, compare

```math
w(q)-w(q+2\pi\sigma),\qquad
0\le \sigma q\le 4\pi .
```

The comparison is valid because one physical turn advances $`q`$ by $`14\pi\sigma`$, congruent to $`2\pi\sigma`$ modulo $`4\pi`$. Divide each $`2\pi`$ sector into 256 angular cells. On every overlapping time slab, enclose positions at the angular levels in that cell by the ratio of each component velocity to angular velocity. Take the coordinate hull over all contributing slabs.

For each cell take the difference box of the two strands. The rectangular hull of consecutive difference boxes, including wraparound, avoids zero. This proves separation and permits a straight-line homotopy to the polygon through the box midpoints. Counting signed crossings of the positive first-coordinate ray gives absolute winding one over $`4\pi`$ of lifted angle. Over the complete orbit the difference vector makes seven turns, giving fourteen half-turns over **two** physical revolutions. In one revolution the two strands exchange, giving seven half-turns of the unordered pair. Thus this is a closed two-strand braid of exponent $`\pm7`$, hence $`T(2,7)`$ up to reflection. The separation excludes a shorter period after just one physical revolution.

## Knotted solid tori and infinitely many periodic knot types

For **each** of the two bands the smooth saddle just proved is a core of a forward-invariant solid torus surrounding the entire attracting set. Moreover, that one attracting set contains periodic trajectories of infinitely many different knot types, even after identifying mirror images.

### A trapping torus with the specified core

In the section the disk $`R(B)`$ lies strictly inside the disk $`B`$. The region between their boundaries is an annulus by the [Jordan–Schönflies theorem and classification of surfaces](https://webhomes.maths.ed.ac.uk/~v1ranick/jordan/thomass.pdf). Equivalently, it is a connected planar compact surface with two boundary circles. Use annular coordinates to interpolate by nested disks $`B_v`$ increasing continuously from $`B_0=R(B)`$ to $`B_1=B`$. Parameterize them continuously by unit disks, sending their centers to the same fixed point of $`R`$. One can do this by extending a disk chart of $`B_0`$ across the annulus and rescaling its radial coordinate.

At each of the seven rays include the points reached from $`x\in B_v`$ after the fraction $`v`$ of its angular advance to the next ray of return, for $`0\le v\le1`$. This fraction varies strictly monotonically with time. At each seam the end disk $`B`$ maps exactly onto the next starting disk $`R(B)`$. The first-return property and uniqueness of solutions exclude all other identifications. Thus the quotient of the seven disk cylinders by these seam identifications embeds in three-space.

All gluings preserve orientation by the positive flux ratio and fix the chosen centers. An orientation-preserving disk homeomorphism fixing the center is isotopic to the identity relative to the center. First undo the boundary action by interpolating an increasing circle lift with the identity and extending radially. Then shrink the remaining boundary-fixed homeomorphism into a disk of radius tending to zero. Consequently the embedded quotient is a solid torus $`W`$, with the periodic saddle as core.

Nestedness makes $`W`$ forward invariant. After two returns the source lies in $`R^2(B)\subset\mathrm{int}\,B_0`$, so every sufficiently late image lies strictly inside. The intersection of the forward images is the band constructed above, since points in it have arbitrarily long backward histories through the same sections.

### From periodic words to knots

Every periodic binary word has a periodic realization. To see this, write $`F=R^k`$ and use a product of the closed rectangles prescribed by the word, with indices modulo the word length. Seek $`F(x_j)=x_{j+1}`$. For the transverse coordinate of $`x_{j+1}`$ use the transverse output of $`F(x_j)`$, which is strictly interior. For the height of $`x_j`$ take its current height minus

```math
\varepsilon_j\,\big(z(F(x_j))-z(x_{j+1})\big),
```

clamping to the height interval of its own rectangle. Here $`\varepsilon_j=1`$ if the left face goes below the target, and $`-1`$ if it goes above. These updates together define a continuous self-map of the product. At a fixed point supplied by Brouwer's theorem, strict face inequalities exclude both height endpoints. Clamping is then inactive and all the desired equations hold.

For a word of least period $`m`$, disjointness makes its realization have least $`F`$-period $`m`$. Its least $`R`$-period $`a`$ is at least $`m`$. Including the ray label requires exactly $`\mathrm{lcm}(7,a)`$ successive passages for a full physical period. Thus the absolute longitudinal winding in $`W`$ is $`w=\mathrm{lcm}(7,a)/7`$, unbounded as $`m`$ grows.

To compare the knots in ambient space, take a slightly smaller concentric solid torus in the product coordinates on $`W`$, still containing the compact attracting set in its interior. This gives a collared tubular neighborhood with the same core. Choose the zero-linking longitude by adjusting its disk framing. For $`w>1`$ the periodic orbit is a satellite of that core. The [satellite formula, equation (4)](https://arxiv.org/pdf/1806.11151#page=11) implies that its Alexander polynomial has the factor $`\Delta_{T(2,7)}(t^w)`$ up to units. Since $`\Delta_{T(2,7)}(t)=(t^7+1)/(t+1)`$ up to units, the difference between highest and lowest exponents is at least $`6w`$. This unbounded breadth proves the claim. It gives no attraction assertion for the individual coded orbits.


## Four smooth trefoils in Case 26471

Now $`n=8`$. In $`(\ell,z)`$ use a square of binary64 halfwidth $`10^{-9}`$ centered at $`(1.3304113743185277,-27.63810948287178)`$. A flight to $`q=24\pi`$ near time 2.9142 returns strictly inside this square in local coordinates and contracts with derivative norm below 0.02. The bracket is transverse over the square. A fixed point gives an orbit reaching its rotation by $`3\pi`$ in physical space. Repeating the segment closes it. The archived start enters a rotated square before time one.

The original angular speed reverses briefly, so the two-strand argument does not apply directly. Change the physical azimuth by $`(37\ell-0.014z-49.8)/8`$. This is an ambient angular shear, continuously deformable to the identity by scaling the shift. The lifted angular coordinate becomes

```math
Q=q+37\ell-0.014z-49.8 .
```

The code checks $`\dot Q>0.07`$ from the initial square through a time exceeding the flight, starting below $`Q=0`$ and finishing beyond $`Q=24\pi`$. It uses the centered enclosure of $`b f`$ with $`b=(37,-0.014,1)`$, namely $`b f(c)+b Df(W)(W-c)`$ on a step box $`W`$ with center $`c`$. Equivariance and the fixed point extend monotonicity periodically.

Over an angular interval $`0\le Q\le24\pi`$ record 12 successive sectors of length $`2\pi`$, with 512 cells per sector. For a time step starting at $`Q_0`$, intersect the step with the interval $`(Q_{\text{cell}}-Q_0)/\dot Q(W)`$ and bound both meridional coordinates there. The code includes every overlapping step and checks that every cell is represented.

At one physical azimuth the four rotated copies together have 12 strand positions. At sector number $`j`$ of the observation angle, the three strands of copy $`i`$ come from recorded sectors with index congruent to $`j-i`$ modulo four. This follows by shifting $`Q`$ by $`2\pi i`$ for the rotation and reducing the meridional position modulo $`24\pi`$. For each pair and each angular cell the coordinate hull of the two consecutive difference boxes misses zero. Consequently all strands are disjoint, and interpolating between cell midpoints gives an isotopic closed braid. In particular three physical turns are needed for a point to repeat, and none of the four rotated components coincide.

Project that braid to the angular and height coordinates. At each change of height order the radial order is strict. The code checks the crossing sign and, for a crossing of two strands in one component, which side contains its third strand. Each component has four same-sign crossings alternating the two adjacent generators. The closure of $`(\sigma_1\sigma_2)^2`$ or its reflected or cyclically permuted version is a trefoil. Between any two components the signed crossing sum has magnitude 12, giving absolute linking number six. If different pairs cross at the same projection angle the pairwise sum is unchanged by a small generic perturbation. For a single component the verifier excludes simultaneous crossings.

This argument certifies the smooth orbits directly. In both braid constructions the homotopies preserve pairwise separation in each meridian, so they give isotopies through closed braids.


## Three linked smooth knots in Case 2479

The [Cartesian verifier](../research/frontier/flow_triplet.cpp) uses the [nine sine recurrences](../research/frontier/flow_triplet_series.hpp) for

```math
\dot x_i=-d x_i+
 a\sin(x_j+\phi)+b\sin(x_k+\psi)+
 c\sin(m x_j+n x_k+\chi),
```

where $`(i,j,k)`$ cycles through the three coordinate indices. The common row $`(d,a,b,c,\phi,\psi,\chi,m,n)`$ agrees exactly with all three stored parameter rows. Cyclic permutations preserve the field.

Center the section at the stored start

```math
a_0=(-0.08935622640505653,-2.5201929412988795,-1.0271191060229663).
```

Hold its second coordinate fixed and take binary64 halfwidth $`10^{-9}`$ in the other two. With step $`1/128`$, bracket a return near time 94.608570566. The second velocity exceeds one there. The image lies within 0.16 halfwidths of the center and the derivative has maximum absolute row sum below 0.15. Hence the return contracts to a unique periodic point in the box. A local return after a long flight suffices for attraction. The following isotopy check proves that the flight traverses the orbit exactly once and distinguishes all three copies.

### Connecting the smooth orbit to the archived polygons

Use the [640-vertex link](../results/shape_search_20261121/flows/link-witnesses/case-2479.json) and the [single-knot diagram](../results/shape_search_20261121/flows/knot-witnesses/case-2479.json). The verifier applies the inverse normalizations with the stored scales, centers and integer coordinates. The second and third link components are exact cyclic permutations of the first.

The 12,110 integration pieces give a parameter on the time circle. Each full time step has unit parameter length, and the final bracketed fractional step also has unit length in this parameter. Match the first polygon vertex to the initial point and subsequent vertices to strictly increasing piece boundaries by a nearest-point search. Interpolate the polygon linearly in this parameter between those matches. Only the ordering matters for this choice. The actual tests enclose the entire interpolation.

On a piece let $`t\in[0,1]`$ be the local parameter and $`s\in[0,1]`$ the homotopy parameter. An interval vector $`X`$ encloses the initial position, and $`V`$ encloses velocity times step duration on the time tube. The smooth position is in $`X+tV`$ by integration. For straight interpolation to the polygon the combined enclosure is

```math
(1-s)(X+tV)+s(P+tD).
```

Here $`P,D`$ are the polygon position and increment on that piece. Interval hulls of the corresponding normalized vertices include both archived versions. The enclosure on a parameter rectangle follows from the four corners, by bilinearity for every fixed choice of interval values.

The code checks all pairs of pieces. On the same or neighboring pieces a coordinate is strictly monotone along both the smooth and polygonal paths, with the same sign. The same test can handle longer short subarcs. For the other pairs, disjoint position boxes suffice. When the boxes overlap, subdivide in $`s`$ and in each path parameter, always using the **same** homotopy interval on both pieces. Every such test ends in strict separation. The check against a cyclic permutation suffices for all three pairs of components by symmetry.

Thus each homotopy stage is an embedding of the three circles. To see the ambient conclusion explicitly, the local coordinate bounds give uniform lower Lipschitz bounds on each piece and across each adjacent pair. The remaining disjoint compact subarcs have positive separation, uniformly in $`s`$. On the moving image prescribe the velocity in $`s`$ to be polygon position minus smooth position at the corresponding parameter. It is uniformly Lipschitz on the image. Extend each coordinate to space by taking the infimum of its prescribed value plus the common Lipschitz constant times distance, over the three parameter circles. This continuous time-dependent field is globally Lipschitz in space and has at most linear growth. Its flow realizes the required ambient isotopy.

### Link and knot checks

The [Python driver](../research/frontier/flow_triplet.py) independently projects the integer polygons using the first archived camera in each record. It computes crossing parameters by rational planar determinants and orders the two heights exactly. It rejects vertex crossings, degenerate corners, spatial intersections and multiple crossings. Each component pair has absolute signed crossing sum 60 and therefore absolute linking number 30.

For the single-knot diagram there are 52 crossings in this projection. Split the strands at undercrossings and work modulo seven. At each crossing impose that the two under-arc colors add up to twice the over-arc color. Gaussian elimination gives dimension **two**, hence a nonconstant Fox 7-coloring. Indeed, the color update by an over-color $`b`$ is $`a\mapsto2b-a`$. It fixes $`b`$, is involutive, and commutes with simultaneous reflection of all colors in the sense that reflecting the inputs reflects the output. These three identities give the bijections of colorings under the three Reidemeister moves. An unknot permits only constant colorings. This proves nontriviality for each of the three smooth attracting knots.
