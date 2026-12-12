# The nested scrolls and ribbed fans are attracting sets

[Lab](../README.md) · [Archived runs](../results/shape_search_20261121/projection/README.md) · [Verifier](../research/frontier/projection_scroll.py) · [Return graph](../research/frontier/projection_scroll.cpp)

The two ring-torus maps admit regular attracting sets with different numbers of connected components, different shortest periods and positive entropy. In each case an entire cube of coordinate radius $`2^{-36}`$ around the archived initial point approaches the certified set.

| Case | Components | Least periods on the attracting set | Entropy exceeds, nats per step |
| --- | ---: | --- | ---: |
| [Case 301027, nested scrolls](../results/shape_search_20261121/projection/case-301027.json) | 1 | Exactly 10 and 13 through 15. Also 17, 20 and every integer from 1,031 | [0.01767](product-closures.md#nested-scrolls) |
| [Case 370279, ribbed fans](../results/shape_search_20261121/projection/case-370279.json) | 2 | **Exactly all even integers from 8** | [0.0410215](frontier-product-constellation.md) |

On the scrolls a single scalar observation and its next value recover a strict sense of rotation. The fans exchange sides of an explicit plane at every iteration. Each connected component contains a point where the ambient map fails local injectivity. These results concern attracting sets in the sense of compact invariant sets attracting a neighborhood uniformly. They leave open whether the plotted orbit is dense there.

## Map and reproduction

Interpret the recorded values of `beta`, `inv_tau`, `tube_radius` and the sites as exact binary64 inputs to a real map. Write them as $`\beta,q,\rho,s_i`$. Put $`e_z=(0,0,1)`$. Define

```math
\begin{aligned}
w_i(X)&=\frac{\exp(-q\|X-s_i\|^2)}{\sum_j\exp(-q\|X-s_j\|^2)},
& m(X)&=\sum_i w_i(X)s_i,\\
v&=2m(X)-X,
& r&=\sqrt{v_x^2+v_y^2},\\
N&=(v_x,v_y,0)/r,
& \ell&=\sqrt{(r-1)^2+v_z^2},\\
(q_x,q_z)&=(r-1,v_z)/\ell,
& P(v)&=(1+\rho q_x)N+\rho q_z e_z,\\
F(X)&=\beta X+(1-2\beta)m(X)+\beta P(v).
\end{aligned}
```

The regular domain requires $`r>0`$ and $`\ell>0`$. Both cases start at the archived point

```math
X_0=(0.31700000166893005,-0.210999995470047,0.4189999997615814).
```

Run the following checks from the repository root with `python-flint==0.9.0` and `g++` supporting strict C++20. The first command builds both trapping regions in memory. Use `--case 301027` or `--case 370279` to verify them separately. The other two commands verify the symbolic subsystems.

```sh
python research/frontier/projection_scroll.py
python research/closures/product.py
python research/frontier/product_constellation.py
```

## Two compact return regions

Use a cubic grid of side $`h=2^{-10}`$ with a vertex at zero and return padding $`\epsilon=2^{-38}`$. At times 20 and 32 respectively the [driver](../research/frontier/projection_scroll.py) encloses $`F^t(X_0)`$ within $`2^{-40}`$ of a binary64 center. Begin with grid cubes covering the coordinate cube of radius $`\epsilon`$ around that center. Independently, [centered derivative propagation](frontier-projection-return.md#variable-return-times) from the entire initial cube proves that at the same time it lies in a coordinate cube of radius $`2^{-17}`$. The checker confirms that this latter cube is inside the completed return region.

Each queued cube is certified whole or split into eight equal subcubes, recursively. For each accepted leaf $`C`$ the verifier adds cubes covering its padded return image. On the scrolls it proposes a return after at least two steps when the center radius $`r`$ at the input of the latest step is at most 0.26. This only selects the iterate to verify. On the fans the return time is always two.

| Case | Grid cubes in $`Q`$ | Leaves at time 2 | Time 3 | Time 4 | Time 5 |
| --- | ---: | ---: | ---: | ---: | ---: |
| Case 301027 | 1,257,421 | 116,233 | 2,549,088 | 1,164,257 | 19,516 |
| Case 370279 | 1,301,517 | 1,301,517 | 0 | 0 | 0 |

When the queue empties the union $`Q`$ of closed cubes and the return times $`t_C`$ satisfy

```math
F^{t_C}(C)+[-\epsilon,\epsilon]^3\subset Q.
```

For all $`X\in C`$ and $`0\le j\lt t_C`$, the lower bounds on $`(r,\ell)`$ at $`F^j(X)`$ are $`(0.000275,0.208)`$ on the scrolls and $`(0.0576,0.1996)`$ on the fans.

As in the [circle return proof](frontier-projection-return.md#variable-return-times), set

```math
U=\bigcup_{n\ge0}F^n(Q)=\bigcup_C\ \bigcup_{0\le j\lt t_C} F^j(C),
\qquad K=\bigcap_{n\ge0}F^n(U).
```

The finite expression gives a regular compact forward invariant $`U`$. The images are nonempty nested compact sets and converge uniformly in distance to $`K`$. Taking limits of predecessors gives $`F(K)=K`$. Every point of $`U`$ reaches the interior of $`Q`$ by a regular finite segment. The same holds on a neighborhood by continuity. A finite subcover gives a common bound for these entrance times, proving uniform attraction of an open neighborhood.

## The nested scrolls

Two closed cubes touch when their indices differ by at most one in each coordinate. Joining all touching cubes gives six connected components of $`Q`$, with sizes 1,044,962, 103,817, 37,229, 69,711, 184 and 1,518. The following centers in $`Q_1`$ certify the links between them. The indices are the lower corner divided by $`h`$.

| Index | Iterate | Image inside |
| --- | ---: | --- |
| (−412, 505, −31) | 2 | $`Q_1`$ |
| (−164, 658, −92) | 3 | $`Q_1`$ |
| (−1077, −45, −61) | 1 | $`Q_2`$ |
| (−689, 677, −88) | 2 | $`Q_3`$ |
| (−1167, 463, −109) | 3 | $`Q_4`$ |
| (−1088, 435, −91) | 3 | $`Q_5`$ |
| (−1068, 529, −140) | 2 | $`Q_6`$ |

For each $`n\ge0`$ both $`F^n(Q_1)`$ and $`F^{n+1}(Q_1)`$ meet $`F^{n+3}(Q_1)`$. Their full forward union is connected. Every forward image of every other component meets this union. Thus $`U`$ is connected, and so is $`K`$ by nested compactness.

For $`X=(x,y,z)`$ define

```math
u(X)=\sqrt{(x+0.412)^2+(y+0.097)^2}-0.518,
\qquad L(X)=(u(X),u(FX)).
```

The checker verifies $`u>0`$ throughout $`Q`$ and, writing $`u_j=u(F^j X)`$,

```math
u_1^2-u_0u_2>0.0026 \qquad(X\in U).
```

The last point of every return segment is covered by computing one extra image. Thus $`L`$ avoids zero and its angle advances clockwise by a continuous amount strictly between 0 and $`\pi`$. No continuous real lift of the angle exists on $`K`$. Otherwise its change under $`F`$ would equal the negative clockwise increment plus a multiple of $`2\pi`$ constant on the connected set $`K`$. This change would have constant sign bounded away from zero, contradicting boundedness on $`K`$. In particular $`L(K)`$ meets every ray.

A crossing of the upper vertical ray occurs once when $`u_j\le0`$ and $`u_{j+1}>0`$, counting departures at equality. The strict clockwise turn of less than $`\pi`$ justifies this rule. The checker propagates minimum and maximum crossing counts separately for the two possible signs, allowing both wherever the interval is ambiguous.

Group the mesh into blocks of $`8^3`$ cubes starting at lattice offset $`(-1515,-1126,-1126)`$. For each return leaf add edges from its source block to all occupied blocks intersecting the coordinate enclosure of its padded return image. Include every integer crossing count $`a`$ between the computed extremes. This gives 19,052 vertices and 259,140 edges, each labeled by return time $`t`$ and count $`a`$. For each cost

```math
w_1=8t-25a,\qquad w_2=31a-9t
```

the verifier constructs integer potentials satisfying $`p_i\le64w-1+p_j`$ along every edge $`i\to j`$. Starting from zero it decreases entries until an entire pass leaves all entries unchanged.

Every periodic orbit in $`K`$ visits $`Q`$. Make a fixed choice at ties of containing cubes and leaves. Following returns on this finite orbit eventually produces a closed walk of length in original steps $`mP`$, where $`P`$ is its least period and $`m\ge1`$. If $`B`$ is the positive integer number of clockwise turns in one period, the walk counts $`mB`$ crossings. Summing each potential inequality along the walk gives

```math
25/8\lt P/B\lt31/9.
```

Through 15 the only possibilities are 10 and 13. Both occur by the periodic certificates below.

## The ribbed fans

The union $`Q`$ is connected by the same touching-cube test. Define

```math
D(x,y,z)=-54x-22.5y+100z+44.5.
```

The verifier proves $`D\lt0`$ on $`Q`$ and $`D>0`$ on $`F(Q)`$. These two connected compact sets form $`U`$ and are mapped into one another. Intersecting their nested images under $`F^2`$ gives two nonempty disjoint connected components of $`K`$, exchanged by $`F`$. All periods are even.

Group the mesh as before with lattice offset $`(0,-410,-410)`$. The resulting graph for $`F^2`$ on $`Q`$ has 8,652 vertices and 83,484 edges. The checker excludes closed walks of one, two or three edges by testing all such paths. A periodic orbit of least period 2, 4 or 6 would project to one of these walks by choosing a consistent containing cube at each point. Therefore the shortest possible period is eight.

## Periodic certificates and entropy

The [driver](../research/frontier/projection_scroll.py) encloses hyperbolic saddles with one expanding direction at periods 10, 13, 17 and 20 on the scrolls and at every even period from 8 through 80 on the fans. It uses the [same contraction test](frontier-projection-return.md#existence-of-all-eight-periods) on Euclidean balls of radius $`2^{-450}`$ within $`10^{-8}`$ of the listed seeds, checks all proper divisors and excludes zero determinants. Through period 20 each characteristic polynomial changes sign across the three disjoint brackets in the code. For longer periods write it as $`z^3-a z^2+b z-c`$. The checker proves

```math
|a|>1+|b|+|c|.
```

Rouché's theorem on the unit circle gives exactly two roots inside and one outside. The coordinate cube of radius $`2^{-16}`$ at each seed reaches $`Q`$ after zero or one steps. Periodicity puts the orbit in $`K`$.

At the scroll saddle of period 20 the one-step Jacobian determinant is positive at phase 0 and negative at phase 17. On the fans the period-12 saddle has negative one-step determinants at phases 0 and 1 and positive ones at 4 and 5. Thus each connected component contains both orientations. Continuity forces critical points. Local injectivity on ambient neighborhoods throughout a component would give a locally constant orientation there by invariance of domain. This is impossible. The argument does not address injectivity of the intrinsic restriction.

For the scrolls the admitted period-10 seed is also the center of the base box of the [10- and 103-step branches](product-closures.md#nested-scrolls). The verifier compares its frame row sums with $`2^{-16}`$. On the fans the [eleven-loop proof](frontier-product-constellation.md) uses the base center $`(0.8476447487170332,0.7496691437653211,0.3442003231571107)`$, admitted with the same radius after one step. Each bi-infinite coded orbit visits its base arbitrarily far in the past and therefore belongs to $`K`$. This transfers both entropy bounds and the longer periods. In particular every even period from 82 occurs on the fans, completing their least-period classification.

## Enclosure of the torus projection

The [directed arithmetic](../research/frontier/projection_interval.hpp), posterior derivative, Taylor remainder and separating-direction test are those of the [circle proof](frontier-projection-return.md#enclosure-details). The [torus checker](../research/frontier/projection_scroll.cpp) applies the normalization estimate twice. Here are the additional terms.

At the center $`c`$ of a zonotope write $`m(c+u)=m(c)+Hu+e`$ using the posterior remainder proved there. Let $`d=(2H-I)u`$. The displacement of the reflected vector is $`d+2e`$. In the horizontal frame $`N,T=(-N_y,N_x,0)`$, bound the absolute components of this displacement divided by $`r`$ by $`A,B`$, with $`A\lt1`$. Put

```math
E=\tfrac12(B/(1-A))^2,\qquad J=B(A+E)/(1-A).
```

The linear change of $`N`$ is $`T(T\cdot d)/r`$. The error lies in $`N[-E,0]+T(2T\cdot e/r+[-J,J])`$. The radius has expansion

```math
r'=r+N\cdot d+e_r,\qquad
e_r\in 2N\cdot e+\left[0,\frac{rB^2}{2(1-A)}\right].
```

The last interval follows by subtracting the perturbed radial component from the perturbed norm and rationalizing the difference. Their sum is at least $`2r(1-A)`$.

In the meridian frame $`(q_x,q_z),(-q_z,q_x)`$ normalize the pair $`(r-1,v_z)`$ of length $`\ell`$. Its linear displacement is $`(N\cdot d,d_z)`$ and its error is $`(e_r,2e_z^{\mathrm{err}})`$, where $`e_z^{\mathrm{err}}`$ denotes the third component of the posterior error. Apply the same estimate, with bounds $`A_1,B_1,E_1,J_1`$. The two true radii are at least $`r(1-A)`$ and $`\ell(1-A_1)`$.

For the horizontal product $`(1+\rho q_x)N`$ use both linear changes and their separate error terms. The remaining cross term $`\rho\,\Delta q_x\Delta N`$ uses the componentwise bounds

```math
|\Delta N|\le |N|E+|T|B/(1-A),
\qquad |\Delta q_x|\le |q_x|E_1+|q_z|B_1/(1-A_1).
```

Propagate the linear columns of the full map and append three coordinate columns bounding the combined residual and center rounding. A return is accepted only if the resulting padded enclosure is covered by already admitted cubes or by cubes added to the queue. Subdivision changes the chosen return test while preserving coverage of the entire input.
