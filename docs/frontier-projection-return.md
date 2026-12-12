# The two rotating components of Case 29

[Lab](../README.md) · [Portrait and parameters](soft-constellations.md) · [Entropy](frontier-product-constellation.md) · [Verifier](../research/frontier/projection_return.py) · [Return graph](../research/frontier/projection_return.cpp)

The [posterior circle map](soft-constellations.md) at Case 29 has an attracting set with **exactly two connected components**. The map exchanges them. Each component winds around an explicit line and contains a smooth two-dimensional disk. All 33 [registered starts](../results/soft-constellations/runs/soft-constellation-cohort01/report.json), including a coordinate neighborhood of radius $`2^{-36}`$ around each, approach this same set.

The **shortest period is 50**. The complete list of least periods up to 120 on the attracting set is

```math
50,\quad 62,\quad 74,\quad 86,\quad 98,\quad 100,\quad 110,\quad 112.
```

At period 86 two orbits have different numbers of expanding directions. A [seven-loop graph](frontier-product-constellation.md) gives entropy greater than 0.0058188 nats per update, 250 distinct least periods below 1,622 and every even least period from 1,622 onwards. The [expanding set with period six](product-closures.md) at the same parameters is outside this attractor. The proofs leave open whether the original orbit is dense in the attracting set.

## Map and reproduction

Interpret the [archived hexadecimal coefficients](../results/soft-constellations/runs/soft-constellation-long01/report.json), sites and binary64 starts as exact real inputs. Write $`q=1/\tau`$ for the exact reciprocal of the temperature. With four sites $`s_i`$, set

```math
\begin{aligned}
w_i(X)&=\frac{\exp(-q\|X-s_i\|^2)}{\sum_j\exp(-q\|X-s_j\|^2)},
& m(X)&=\sum_i w_i(X)s_i,\\
v&=2m(X)-X,& r&=\sqrt{v_1^2+v_2^2},\\
P(v)&=(v_1,v_2,0)/r,
&F(X)&=\beta X+(1-2\beta)m(X)+\beta P(v).
\end{aligned}
```

The regular domain is $`r>0`$. This is a result for the real map. Rounding the state after each step defines a different dynamical system.

Run the following command at the repository root with Python, `python-flint==0.9.0` and a C++20 compiler named `g++`.

```sh
python research/frontier/projection_return.py
```

The [Python driver](../research/frontier/projection_return.py) compares the archived inputs with the portrait packet. It uses [Arb arithmetic for this map](../research/closures/product.py) for the initial conditions and periodic points. It passes exact binary64 bit patterns to the [C++ checker](../research/frontier/projection_return.cpp). The latter constructs and verifies the entire return graph from one small cube. No sampled orbit, precomputed mesh or numerical optimization is needed for replay.

## Variable return times

A one-step cover can lose important correlations near the circle axis. Instead, follow each small set through a complete rotation, retaining its directional information. The set may spread over many grid cells before the next return.

Take a cubic lattice of side $`h=2^{-9}`$ with a vertex at zero, and let $`\epsilon=2^{-35}`$. The initial point $`X_0=(0.317,-0.211,0.419)`$ is the first registered start. The verifier rounds a validated enclosure of $`F^{98}(X_0)`$ to a binary64 center $`c`$, checking error below $`2^{-40}`$. Start with the cubes covering $`c+[-\epsilon,\epsilon]^3`$.

For each queued cube, the checker attempts a return at an even step when the first coordinate of the enclosure center falls below 0.825 from above. This threshold only selects a proposed return time. The inequalities and enclosures are checked for the entire input cube or its eight recursively tested children. Every successful leaf $`C`$ adds grid cubes covering the entire padded return image. The queue empties with 45,431 closed cubes in the union $`Q`$. The 45,774 leaves give

| Return time $`t_C`$ | Leaves |
| ---: | ---: |
| 10 | 6,800 |
| 12 | 26,021 |
| 14 | 12,953 |

For each leaf the checker proves

```math
F^{t_C}(C)+[-\epsilon,\epsilon]^3\subset Q,\qquad
r(F^j X)>0.038\quad (X\in C,\ 0\le j\lt t_C).
```

Hence the forward saturation and its limiting core are

```math
U=\bigcup_{n\ge0}F^n(Q)=
\bigcup_C\ \bigcup_{0\le j\lt t_C} F^j(C),
\qquad K=\bigcap_{n\ge0}F^n(U).
```

The second expression for $`U`$ is finite and compact. The map is regular there and $`F(U)\subset U`$. Nested compactness gives $`K\ne\varnothing`$, $`F(K)=K`$ and uniform attraction of $`U`$. Equality follows by taking limits of predecessors. Every point of $`U`$ enters the interior of $`Q`$ within 14 steps along one of the checked paths. By continuity, a neighborhood follows a regular finite segment into $`Q`$ as well. A finite subcover therefore gives uniform attraction of an open neighborhood of $`U`$.

For the 33 starts the verifier encloses the input cubes through 19 to 71 steps, using the individual times in `ENTRY_STEPS`. In particular the entire initial cube at the portrait start enters $`Q`$ at step 58. These times certify admission and need not be first entries. For an enclosure $`x+B[-1,1]^s`$, take a centered interval box $`D`$ enclosing the displacement. Bound the derivative on $`x+D`$ by an interval matrix $`H`$ with midpoint $`J`$. The next enclosure uses linear columns $`JB`$ and three new coordinate columns for the error in the center evaluation and $`(H-J)D`$. This follows from the mean-value formula. The C++ checker confirms inclusion of the resulting boxes in $`Q`$.

## Connectedness and rotation

Let $`U_0`$ and $`U_1`$ be the even and odd forward saturations of $`Q`$. Every return is even, so the finite description of $`U`$ splits the same way. All even states have $`X_2>-5/32`$ and all odd states have $`X_2\lt-3/16`$. Thus $`U_0,U_1`$ are disjoint compact sets.

The checker joins closed cubes whenever all three lattice indices differ by at most one. This gives exactly two connected pieces $`Q_1,Q_2`$ of sizes 37,043 and 8,388. Two small checks connect their images. Use the centers of the following cubes, indexed by lower corner divided by $`h`$.

| Index in $`Q_1`$ | Iterate | Image inside |
| --- | ---: | --- |
| (422, 100, 278) | 2 | $`Q_1`$ |
| (339, 116, 348) | 10 | $`Q_2`$ |

Consecutive even images of $`Q_1`$ therefore intersect, and every even image of $`Q_2`$ meets an even image of $`Q_1`$. This proves connectedness of $`U_0`$ and then of $`U_1=F(U_0)`$. Intersecting the nested even images of each gives two nonempty compact connected sets $`K_0,K_1`$. Their union is $`K`$. They are its two components and $`F(K_i)=K_{1-i}`$.

For $`X=(x,y,z)`$ use these planar coordinates on the respective components.

```math
\begin{aligned}
L_0(X)&=(-293x-252y+958z-163,\ 1220x-420y+526z-1146),\\
L_1(X)&=(132x-210y+1400z-812,\ -529x-866y+51z-294).
\end{aligned}
```

Writing $`(u,v)=L_i(X)`$ and $`(u',v')=L_i(F^2 X)`$, the checker gives

```math
vu'-uv'>1000 \qquad (X\in U_i).
```

This includes the last odd point of every return segment by checking one extra step. Thus the angle always advances clockwise by a continuous amount strictly between 0 and $`\pi`$. Neither component admits a continuous real lift of its projected angle. Indeed a lift would change by the negative of that clockwise increment plus a multiple of $`2\pi`$ constant on the connected component. Its change would have constant sign bounded away from zero by compactness, impossible for a bounded function. Consequently each projected component meets every ray and avoids the origin. The excluded line for each is $`L_i(X)=0`$.

## A lower and upper bound on the time per turn

On the even component count one crossing when $`v\le0`$ and $`v'>0`$ in the coordinates $`L_0`$. The strict clockwise turn of less than $`\pi`$ makes this exactly a crossing of the negative horizontal ray, counting departures at equality. For every leaf the number of these crossings during its return is exactly one. The verifier propagates the minimum and maximum possible counts for both signs of the second planar coordinate, allowing both choices whenever its interval is ambiguous.

Each return contributes an edge $`i\to j`$ of length $`t`$ from its source cube to each possible target cube. There are 1,596,929 edges with multiplicities. Every periodic point in $`K`$ visits $`Q`$. Fix a choice of containing cube and leaf at ties, then apply successive returns. The orbit has only finitely many states, so some segment repeats exactly and supplies a closed return walk. If the least period is $`P`$, the walk takes $`mP`$ steps for some positive integer $`m`$. The period is even. Each traversal of the orbit makes the same positive integer number $`a`$ of clockwise turns in the even section. Since every edge contributes one crossing, the walk has $`ma`$ edges.

For the two integer costs $`w(t)=t-12`$ and $`w(t)=88-7t`$ the checker constructs integer potentials by decreasing entries until

```math
p_i\le w(t)+p_j
```

on every coarse edge. Summing along the walk gives nonnegative cost. Equality would require only edges with equality in that inequality. Repeatedly delete vertices lacking an incoming or outgoing equality edge among the remaining vertices. No closed equality walk can lose a vertex.

For the second cost this leaves nothing. For the first cost 4,577 cubes survive. Split each into eight subcubes inheriting the parent potential. Enclose all three possible return times on every subcube and retain all possible equality transitions between subcubes of survivors. Every actual closed equality walk still has such a refinement, even at grid boundaries because the images are padded. The pruning procedure now leaves 56 subcubes. Repeating once more leaves none. The potential inequality is needed only for the coarse graph. The finer checks exclude equality for actual returns using the inherited potential values.

Thus every least period on $`K`$ satisfies

```math
12\lt P/a\lt 88/7.
```

For $`P\le120`$ this gives $`1\le a\le9`$. Enumerating the even integers in the resulting open intervals gives precisely the eight possibilities listed above.

## Existence of all eight periods

The verifier encloses nine cycles. The following intervals are disjoint within each row and bracket the three real multipliers of the indicated return iterate.

| Period | First | Second | Third | Expanding directions |
| ---: | --- | --- | --- | ---: |
| 50 | (−3, −2) | (−0.01, 0.01) | (0.3, 0.4) | 1 |
| 62 | (−0.01, 0.01) | (0.1, 0.2) | (18, 19) | 1 |
| 74 | (−7, −6) | (−0.01, 0.01) | (0.05, 0.07) | 1 |
| 86 | (−0.01, 0.01) | (2, 3) | (14, 15) | 2 |
| 86 | (−0.01, −0.001) | (−0.0001, 0.0001) | (65, 66) | 1 |
| 98 | (−0.01, 0.01) | (0.1, 0.2) | (48, 49) | 1 |
| 100 | (−8, −7) | (−0.8, −0.6) | (−0.01, 0.01) | 1 |
| 110 | (−3, −2) | (−0.01, 0.01) | (68, 69) | 2 |
| 112 | (−0.001, 0.001) | (0.01, 0.02) | (79, 80) | 1 |

For each period $`n`$, refine the [listed seed](../research/frontier/projection_return.py) by midpoint Newton steps to a proposed center $`b`$. Write $`G=F^n-I`$, with $`I`$ the identity, and $`W`$ for a numerical inverse of $`DG(b)`$. In Euclidean norm the checker proves

```math
\|WG(b)\|\lt R/4,\qquad
\sup_{X\in b+[-R,R]^3}\|I-WDG(X)\|_2\lt1/4,\qquad R=2^{-450}.
```

The matrix norm is bounded by the square root of the maximum absolute row sum of the interval Gram matrix. Thus $`X\mapsto X-WG(X)`$ contracts the closed Euclidean ball of radius $`R`$ strictly inside itself. The derivative estimate implies invertibility of $`W`$. Images under proper divisor iterates are separated from the ball. The characteristic polynomial changes sign across each bracket, and a separate determinant test excludes zero.

All balls lie within $`10^{-8}`$ of the corresponding seeds. The checker sends the entire coordinate cube of radius $`2^{-16}`$ around each seed into $`Q`$ after zero or six steps. Periodicity puts every orbit in $`K`$. The admission after six steps includes the base at $`(0.8790253749404995,0.15729216748906086,0.4424491162385672)`$ used by the [entropy proof](frontier-product-constellation.md).

At the index-two period-86 saddle, the return is locally invertible and hyperbolic. Its local unstable manifold contains a two-dimensional disk inside $`K`$. Indeed the saddle is in the interior of $`Q`$, so every point of a sufficiently small unstable disk has arbitrarily long backward histories inside $`U`$. Local invertibility also carries a disk to the other component.

For the period-50 orbit, number the phases from the seed. The one-step Jacobian determinant is positive at phase 1 and negative at phase 15. For $`F^2`$ it is negative at phases 0 and 1 and positive at phases 14 and 15. On a connected component, local injectivity throughout ambient neighborhoods would imply consistent orientation by invariance of domain and local constancy of the orientation of a local homeomorphism. Consequently $`F`$ fails ambient local injectivity somewhere on $`K_1`$, and $`F^2`$ does so on both components. These signs also force critical points by continuity. This does not classify injectivity of the intrinsic restrictions to $`K_i`$.

## Enclosure details

Write the current set as a zonotope $`c+\sum_j d_j[-1,1]`$, allowing interval coefficients. At the center let $`m=m(c)`$, $`a_i=s_i-m`$ and $`w_i=w_i(c)`$. For a displacement $`u`$ let $`\delta_i=2q\,a_i\cdot u`$. The weighted sum of these scalars is zero. With $`H=2q\sum_i w_i a_i a_i^\mathsf{T}`$ and $`R_i=\exp(\delta_i)-1-\delta_i`$ we obtain exactly

```math
m(c+u)=m+Hu+e,\qquad
e=\sum_i (a_i-Hu)\frac{w_i R_i}{1+\sum_j w_j R_j}.
```

For $`|\delta_i|\le s\lt3`$, Taylor coefficients give $`0\le R_i\le s^2/(2(1-s/3))`$. The denominator is at least one. The verifier bounds $`Hu`$ by summing absolute values of its columns $`Hd_j`$.

Let $`N=P(2m-c)`$, $`T=(-N_2,N_1,0)`$ and write $`r`$ for the center radius. Divide the horizontal displacement of the reflected vector by $`r`$ and write its components in this frame as $`a,b`$. This displacement is the horizontal part of $`((2H-I)u+2e)/r`$. The code bounds $`|a|\le A\lt1`$, $`|b|\le B`$. The true radius is at least $`r(1-A)`$. In this frame the projected vector has components

```math
1+\eta,\quad b+\xi,\qquad
-E\le\eta\le0,\quad |\xi|\le B(A+E)/(1-A),
\quad E=\tfrac12(B/(1-A))^2.
```

Indeed the normal component is $`(1+(b/(1+a))^2)^{-1/2}`$ and the tangent component is $`b(1+\eta)/(1+a)`$. Carry the linear columns of the map forward and append three independent coordinate columns enclosing the remaining interval error, including center rounding.

For a proposed target cube centered at $`b`$, a separating direction $`s`$ may discard it only if

```math
|s\cdot(b-c)|>
(h/2+\epsilon)\|s\|_1+\sum_j |s\cdot d_j|.
```

This support bound is valid for any chosen direction. Missing a separator only adds a possible edge. The checker first enumerates the enclosing coordinate box, with the same padding.

The C++ code uses IEC 60559 binary64, round to nearest, gradual underflow, no fused contraction and outward rounding by one adjacent number after elementary operations. It evaluates relative exponential weights with arguments in $`[-40,8]`$. Divide the argument by 512, use the degree-eleven Taylor sum, add an interval of radius $`2^{-70}`$, then square nine times. The Taylor remainder is at most $`2(5/64)^{12}/12!\lt2^{-70}`$. Every dyadic cube center and subdivision offset used here is exactly representable. Neither the selection of a return time nor the choice of a candidate separating direction needs to be exact.
