# Eight coexisting attractors in angular flow Case 180844

[Lab](../README.md) · [Earlier branch study](../results/shape_search_20261121/extension/flows/README.md) · [Return mesh and local boxes](../results/shape_search_20261121/frontiers/flows/README.md) · [Verifier](../research/frontier/flow_eight.py)

**The coexistence sample has at least eight pairwise disjoint attractors.** Seven are exponentially attracting periodic orbits of least period between 53.3720385 and 53.3720387. The eighth is a compact connected attracting set of zero three-dimensional volume. Its time-one topological entropy exceeds **0.03950** in natural units. The entire two-dimensional region of the earlier 69,649-point test returns strictly inside itself at its fifth positive physical crossing. The proof covers all 161 proposed graph edges.

These statements concern the axial coefficient $`-0.3565729815035729`$ on the Case 180844 parameter path. The [original band portrait](../results/shape_search_20261121/flows/README.md) uses a different value. Here an attracting set is compact and invariant, with uniform attraction of some neighborhood. The entropy claim concerns the dynamics on the set. It does not imply a positive Lyapunov exponent for a specified initial state or transitivity of the entire attracting set.

## Equation and archived starts

Use the [archived parameters and polynomial](../results/shape_search_20261121/frontiers/flows/interval-returns.json) in `records.arb-center`. Interpret the printed binary64 data as exact dyadic rationals, including the angular phase $`p_{10}`$. Its sine and cosine are taken analytically. In cylindrical coordinates let $`r=\sqrt{x^2+y^2}`$, use the lifted angle $`q=7\arg(x+iy)`$, and put

```math
\ell=r\sqrt{\frac{2}{1+r^2}},\qquad
u=\ell^2,\qquad
r=\frac{\ell}{\sqrt{2-u}}.
```

The equations on $`0<\ell<\sqrt 2`$ are

```math
\begin{aligned}
\dot\ell&=\frac{\ell}{2}
  \left[(2-u)(p_1+p_2z+p_6\ell^5\cos q)-u\right],\\
\dot z&=-p_7z+p_8(u-1)+p_9\ell^7\cos(q+p_{10}),\\
\dot q&=7\left(p_3+p_4z+p_5\frac{u}{2-u}-p_6\ell^5\sin q\right).
\end{aligned}
```

These follow by taking radial and angular components in the [Cartesian field](../research/shape_search_20261121/frontiers/flows/native_section.py). For example the normalized conjugate sixth power, divided by the complex state, contributes $`p_6\ell^5 e^{-iq}`$. The coefficient above is $`p_8`$. The equation is equivariant under rotation by $`2\pi/7`$ in physical space. One full physical rotation increases $`q`$ by $`14\pi`$.

The [three long-run starts](../results/shape_search_20261121/extension/flows/chaotic-replays.json) now have certified basin assignments in the continuous equation. Times in this table bound the entry found by the verifier. Earlier entry is allowed.

| Archived start index | Certified destination | Time bound |
|---:|---|---:|
| 0, the [registered irregular cloud](../results/shape_search_20261121/extension/flows/manifest.json) | Eighth attracting set's section, near $`z=0.988529`$ | 19 |
| 4 | Same section up to rotation, near $`z=0.981267`$ | 13 |
| 1 | Attracting periodic orbit, copy 6 in the numbering below | 930 |

Both irregular starts have $`|d|<1.5\times10^{-7}`$ on entry, with $`d`$ as defined below. The third assignment requires a much longer validated integration. Each proof starts from the original three Cartesian numbers, before any numerical burn-in.

## Three nested section regions

Number the rays in the horizontal plane by $`s=0,\ldots,6`$ starting at the positive $`x`$ axis and increasing the physical angle by $`2\pi/7`$. In a vertical section above a ray, put $`d=r-g(z-0.99)`$, where $`g`$ is the fixed archived quintic in ascending powers. The value 0.99 here is the archived binary64 shift. The following region endpoints and widths are rational decimals.

| Region | Lower $`z`$ | Upper $`z`$ | Maximum $`\lvert d\rvert`$ |
|---|---:|---:|---:|
| Outer $`B`$ | 0.980450 | 1.000500 | $`3\times10^{-5}`$ |
| Intermediate $`M`$ | 0.980690 | 1.000500 | $`10^{-5}`$ |
| Narrow $`D`$ | 0.980710 | 0.999430 | $`10^{-6}`$ |
| Earlier mesh region $`H`$ | 0.980450 | 0.999450 | $`3\times10^{-5}`$ |

Measure $`q`$ from the starting ray on each passage. Stop at its first hit of $`6\pi`$. This sends ray $`s`$ to ray $`s+3\bmod 7`$. Write $`R`$ for the map in $`(z,d)`$ and $`\tau`$ for its flight time. By equivariance this is also the archived reduced map obtained by rotating a start on ray zero by $`8\pi/7`$ before integrating back to ray zero.

The [whole-cell verification](../research/frontier/flow_eight.cpp) gives

```math
R(B)\subset\mathrm{int}\,M,\qquad
R(M)\subset\mathrm{int}\,D,\qquad
6.556<\tau<6.711.
```

In particular $`R(D)\subset\mathrm{int}\,D`$. The additional bound

```math
\tau(a)-3\big(z(Ra)-z(a)\big)<6.656,\qquad a\in B,
```

gives a sharper estimate over many flights because the coordinate differences telescope. The verifier divides the $`z`$ interval into closed cells of width at most $`4\times10^{-6}`$, reducing to $`10^{-6}`$ near the fold. Each cell covers the full transverse interval. It uses 5,028 cells on $`B`$ and 4,968 on $`M`$.

### Why these are first returns

The angular velocity changes sign during the passage. The integer levels $`k`$ of $`q=k\pi`$, in chronological order after the start, are

```math
1^+,\ 2^+,\ 3^+,\ 3^-,\ 2^-,\ 2^+,\ 3^+,\ 4^+,\ 5^+,\ 6^+.
```

Here the superscript records the sign of $`\dot q`$. The checks split the time line at 3 and 4.25. At the first cut $`3\pi<q<4\pi`$, and at the second $`\pi<q<2\pi`$. Before the first cut the lift stays between zero and $`4\pi`$ after departure, with only upward crossings of intermediate levels. Between cuts it stays between $`\pi`$ and $`4\pi`$, crossing the two intermediate levels only downward. After the second cut it stays above $`\pi`$ with only upward crossings. It stays below $`6\pi`$ through time 6.25 and is strictly increasing on the final approach to the bracketed event. The bounds apply to every state in every time slab.

At all possible intermediate hits of $`2\pi`$ and $`4\pi`$ the height is outside the entire interval of $`B`$. Thus these passages are first returns to the union of the seven copies of $`B`$. Smooth dependence and positive final speed make the return map and roof continuous, including at the edges.

For the physical plane $`y=0`$ a crossing from ray $`s`$ must have $`k+2s\equiv0\bmod 7`$. Then $`\dot y`$ has sign $`(-1)^k\dot q`$. Over seven passages each entry of the displayed list meets this congruence exactly once, since all starting rays occur. The four upward even entries and one downward odd entry give **five** positive crossings. Starting from ray zero the last one is the return to ray zero. In particular $`R^7(H)\subset\mathrm{int}\,D\subset\mathrm{int}\,H`$ is the physical fifth return studied on the old mesh.


## Construction of the eighth attracting set

Let $`K=\bigcap_{n\ge0}R^n(B)`$. The sets are nonempty, nested, compact and connected. Their intersection attracts $`B`$ uniformly under iteration, since otherwise points in ever later images staying a fixed distance away would have a limit in $`K`$. Continuity gives $`R(K)=K`$ by compactness of the nested preimage sets. The first-return map on the union of copies is injective by uniqueness of flow trajectories and the absence of earlier section hits.

Take all seven copies of $`K`$ and include each flow segment to its next return. This gives a compact invariant set $`A`$. Each swept piece is connected and meets the next, and addition of three cycles through all seven rays. To see attraction in full space, take the sweep of the section interiors, allowing a small extension in both time directions at every point. Transversality makes these flow boxes open. The sweep of $`K`$ is inside because $`K\subset\mathrm{int}\,D`$. Bounded flight times and uniform continuity on the compact sweep give uniform attraction of such a neighborhood from the corresponding section convergence. This also yields Lyapunov stability by continuity over bounded time intervals.

### Zero volume

For the field in $`(\ell,z,q)`$ the divergence is

```math
\frac12\big[(2-3u)(p_1+p_2z)-3u\big]
  -p_7-(1+4u)p_6\ell^5\cos q .
```

Its time integral is below $`-6`$ on every flight from $`B`$. The code sums the interval divergence on full slabs through time 6.5, then permits any slab fraction from zero to one and includes a possible final extension. At the two sections the angular flux is positive, below 8 initially and above 4 finally. The two-dimensional Jacobian in $`(\ell,z)`$ is therefore bounded above by $`2e^{-6}`$. Indeed, append the flow vector to a pair of section tangent vectors, use Liouville's formula on the resulting determinant, then divide by the final normal velocity. Correcting tangent vectors by multiples of the flow direction to account for return time leaves that determinant unchanged. Consequently $`K`$ has zero area. Its product with a bounded time interval has zero volume, and smooth flow and coordinate changes on the compact pieces preserve this nullity.

## Entropy from the 23 old rectangles

Use the [archived rectangles and directed edges](../results/shape_search_20261121/frontiers/flows/coverings.json) with their original transverse halfwidth $`3\times10^{-5}`$. Set $`F=R^7`$. The rectangles are disjoint, and the returns are strictly interior in the transverse coordinate. For every directed edge the two complete vertical source faces go beyond the two target $`z`$ endpoints, in the archived orientation, with a certified minimum margin greater than $`8\times10^{-5}`$. For this test the verifier propagates all 46 faces through seven flights, subdividing interval hulls after each return. It enlarges the initial face coordinates by $`10^{-14}`$ to include both their decimal and binary64 representations.

A path joining the left and right sides of a source has an image subpath crossing the target. For instance, take the first arrival at the far side after starting beyond the near side and the last visit to the near side before that arrival. The transverse bound keeps this subpath inside. Repeating this restriction realizes every finite admissible path. For a bi-infinite path, take longer centered finite paths and extract a convergent subsequence at each integer time. Compactness and continuity produce a full itinerary. Its states lie in $`K`$ by arbitrarily long backward histories in $`B`$.

Use the archived zero-based indices $`1,\ldots,5`$ and $`10,\ldots,20`$ and write $`C`$ for their adjacency matrix. The verifier checks the integer inequalities

```math
v=(I+C)^{32}\mathbf 1,\qquad
1000Cv>6301v .
```

The 16 vertices form a strongly connected component, so each finite word there extends in both directions. The inequality gives growth at least $`6.301`$ per application of $`F`$. Distinct words of length $`n`$ separate in a common section metric by the minimum rectangle gap. The time to the last of these observations is at most

```math
7n\cdot 6.656 + 3(1.000500-0.980450)
```

by summing the corrected flight-time inequality.

For clarity, the conclusion also holds for separation at common physical times. On $`A`$ the section over ray zero with section set $`K`$ is a global section with a continuous first-return time bounded away from zero. The compact suspension maps continuously and bijectively to $`A`$ by following trajectories, hence homeomorphically. Take a thin time collar around that section, much shorter than the minimum return interval. If two trajectories starting on it stay sufficiently close up to the displayed time bound plus one, each section hit of either has a hit of the other within the collar time. Those hits are unique and paired in order, since an extra intervening hit would itself require a partner. The section positions at paired hits are closer than the rectangle gap by uniform continuity, taking the collar sufficiently thin. This contradicts different words. Finally uniform continuity over time intervals of length one converts continuous-time separation to separation at integers with a possibly smaller fixed distance. Thus

```math
h_{\mathrm{top}}(\Phi_1|_A)
\ \ge\ \frac{\log(6.301)}{7\cdot6.656}
\ >\ 0.03950 .
```

## The seven periodic orbits

In ray zero take the closed square in $`(\ell,z)`$ of halfwidth $`10^{-9}`$ centered at $`(0.99590502216817,0.86498061934567)`$, with these three constants interpreted as binary64. Follow $`q`$ to $`56\pi`$, four full physical turns. Angular velocity is strictly positive on all enclosing time slabs. The image displacement from the center is bounded by 0.51 and 0.29 times the halfwidth in the respective coordinates. The section derivative has maximum absolute row sum below 0.49 throughout the square. The contraction theorem gives a unique fixed point there and local exponential attraction of its orbit.

At each intermediate hit $`q=2\pi j`$, $`1\le j<28`$, the enclosed $`\ell`$ misses the initial square's entire radial interval, and $`z<0.97`$. For this check only steps straddling a possible angular hit need examination, by strict monotonicity. A short correction by the ratio of radial or height speed to angular speed locates the hit. These facts exclude a shorter period and coincidence with a rotated copy. They also exclude intersection with the eighth set, whose orbits all encounter the high section. Rotation through $`2\pi s/7`$ now gives the seven distinct copies indexed by $`s`$.

As a check on identification, take the seven [stored shooting nodes](../results/shape_search_20261121/extension/flows/manifest.json) in their own unrotated Cartesian coordinates. Starting at node $`j`$, indexed from zero, the verifier follows the lift to $`8\pi(7-j)`$. Each hit is strictly inside the square in the corresponding ray $`s=-4j\bmod7`$. Rotating those input nodes as prescribed in the archive brings their destinations back to copy zero.


## Validated integration

The calculation is an interval-assisted proof with explicit inequalities. Its trusted computations are the short [shared solver](../research/frontier/flow_eight_solver.hpp), the [domain and cycle driver](../research/frontier/flow_eight.cpp), a separate [long-transient driver](../research/frontier/flow_eight_regular.cpp) and the [exact checks](../research/frontier/flow_eight.py). No trajectory cache or interpolated return surface is an input.

### Time and derivative remainders

Write $`f`$ for the three displayed velocities. On each step from a box $`X`$ the solver requires a convex tube $`W`$ satisfying

```math
X+[0,h]f(W)\subset\mathrm{int}\,W,\qquad
L=h\sup_W\|Df\|<1 .
```

Here the induced infinity norm uses weights $`1,1,5`$ on the coordinates, so the third component is measured as $`|q|/5`$. For two-sided event brackets use $`[-h,h]`$ in the inclusion. All divisors are checked positive and the tube stays in the polar domain. The first-exit test gives existence throughout the step. The variational equation gives $`\|D\Phi_t-I\|\le L/(1-L)`$ there, by bounding the supremum of $`\|D\Phi_t\|`$ by one plus $`L`$ times itself.

Let $`a_k(x)`$ be the time Taylor coefficients of the trajectory starting at $`x`$. The solver forms them by convolution, using $`(k+1)a_{k+1}=[t^k]f(\sum a_j t^j)`$. The reciprocal series follows from $`(2-u)b=1`$ and the trigonometric series from differentiating sine and cosine along the trajectory. First-order automatic differentiation gives $`Da_k`$. The center step uses coefficients through degree $`N-1`$ and remainder $`t^N a_N(W)`$. For the step Jacobian the enclosure is

```math
J_t\ \subset\
 \sum_{j=0}^{m-1}t^j Da_j(X)
  +t^m Da_m(W)\,\mathcal V ,
```

where $`\mathcal V`$ encloses all in-step variational matrices. This follows by Taylor expansion of the variational matrix in time. Its order-$`m`$ derivative divided by $`m!`$ at time $`s`$ is $`Da_m(\Phi_s(x))D\Phi_s(x)`$. Multiplying by the in-step matrix is essential here.

Use $`h=1/64`$, $`(N,m)=(14,8)`$ on the main run. The separate long-transient calculation uses $`(35,9)`$. For the three Cartesian starts with large initial radius the first quarter time unit uses $`h/32`$, then $`h/4`$ up to time 2. Event localization can shorten any final step.

### Keeping the uncertainty aligned

At each step store a center $`c`$ and an enclosure $`c+Ue+Bw`$, where $`e`$ ranges in the original centered seed box and $`w`$ ranges in a residual box. On the curved section the initial two columns come from differentiating $`\ell(g(z-0.99)+d)`$ and $`z`$ on the complete cell. The interval difference from the chosen point columns goes into the residual by the mean value formula.

Let $`C`$ enclose the new center trajectory and $`J`$ the whole step derivative. Pick point representatives $`c'`$ of $`C`$ and $`U'`$ of $`JU`$. Choose a moving basis $`Q`$ by orthogonalizing approximate columns of $`JB`$. The solver encloses the actual inverse of this point matrix by cofactors, with a strictly positive determinant test. It stores a symmetric interval hull of

```math
Q^{-1}\big(C-c'+(JU-U')e\big)+(Q^{-1}JB)w
```

as the new residual and uses $`Q`$ as the next basis. The mean value formula proves inclusion regardless of roundoff in the basis choice. For the cycle proof the same factor $`Q^{-1}JB`$ transports the derivative in moving coordinates. Initialization by $`B^{-1}`$ makes the resulting product a derivative in the original input coordinates after multiplying on the left by the last basis.

### Projection to the section

A point Newton iteration only chooses a tentative time $`t_0`$. Around the entire propagated set there, validate a two-sided tube of time radius $`w`$. Require a strictly positive lower bound $`b`$ on angular speed and $`bw>\max|q(t_0)-q_*|`$ for the desired level $`q_*`$. This proves a unique crossing inside the bracket. For the displacement from $`t_0`$ to that crossing use the speed ratios $`f_\ell/f_q`$ and $`f_z/f_q`$ over the tube. For example, the event height lies in

```math
z(t_0)+\frac{f_z(W)}{f_q(W)}\big(q_*-q(t_0)\big).
```

The generator calculation combines the two terms before taking coordinate bounds. For the offset $`d`$ the projected row is

```math
\left(a,-b_1,-\frac{a f_\ell-b_1 f_z}{f_q}\right),
\qquad a=\frac{dr}{d\ell},\quad b_1=g'(z-0.99),
```

where the two scalar derivatives range over the event tube. This is the mean value formula from the nominal center to the actual section hit. For the cycle derivative, project the variational matrix at the hit by $`I-f e_q^{\mathsf T}/f_q`$ and keep the first two rows and columns. The two-sided tube includes the short extra variational factor from $`t_0`$ to the hit.

The long transient from start 1 uses the same projection to restart on successive rays. Its first five target levels in units of $`2\pi`$ are 16, 7, 3, 3 and 4, resetting the angle origin to the new ray after each hit. There follow 114 targets of 4. Each bracket proves a crossing, without requiring that every intermediate crossing be used. The sum is 489 sectors, therefore ray 6. The enclosed total time is in $`(919.60116588,919.60116589)`$ and the last section enclosure lies inside the cycle square.

### Arithmetic and reproduction

Run from the repository root with Python 3, GNU C++20 on x86-64, SSE2 and GCC's quadmath library. Both commands compile into a temporary directory. The second isolates the additional basin proof for start 1.

```shell
python research/frontier/flow_eight.py
python research/frontier/flow_eight.py --regular
```

The main calculation stores each interval as a pair $`(-\mathrm{lo},\mathrm{hi})`$ and uses explicit SSE2 arithmetic rounded upward. For multiplication it takes all four corner products, with the opposite signs for lower bounds. The long transient uses binary128 with separately directed endpoint operations via GCC's arithmetic routines. Its square-root endpoints are verified by squaring. The drivers reject invalid arithmetic and print hexadecimal endpoints. Python checks the resulting dyadics as exact fractions.

For the phase constants Python uses rational Taylor sums with remainder, and for $`\pi`$ it uses Machin's formula and alternating arctangent sums. For variable angles the solver subtracts an integer multiple of $`\pi/2`$, checks that the reduced center has magnitude at most one, evaluates sine and cosine there by bounded Taylor polynomials, then adds a Lipschitz bound for variation. The two cosine degrees are 20 and 36, with one additional degree for sine. The corresponding remainder allowances are $`2\times10^{-20}`$ and $`10^{-42}`$. The Cartesian starts use arctangent series with checked ratio magnitude below 0.55. These checks cover the mathematical differential equation with the specified stored coefficients. Roundoff accumulated in an archived fixed-step replay is outside the basin assertion.
