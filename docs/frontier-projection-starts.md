# Singular boundaries inside one rounding cell

[Lab](../README.md) · [Archived runs](../results/shape_search_20261121/projection/README.md) · [Map](product-closures.md#exact-maps-and-verification) · [Verifier](../research/frontier/projection_starts.py)

For two archived torus maps, singular and regular initial conditions round to **the very same three coordinates even in binary128**. The following bounds concern real dynamics from exact initial conditions. They hold before any rounding of intermediate states.

| Map | Only these initial coordinates change | Euclidean change | First boundary at step | Distance between limiting next states |
| --- | --- | --- | ---: | ---: |
| [Case 394727, four curled fins](../results/shape_search_20261121/projection/case-394727.json) | $`x,y`$ | Between $`2^{-134}`$ and $`2^{-133}`$ | 1,123, torus axis | Greater than 1.91 |
| [Case 1291273, layered cusps](../results/shape_search_20261121/projection/case-1291273.json) | $`x`$ | Between $`2^{-786}`$ and $`2^{-785}`$ | 999, nearest-ring tie | Greater than 1.21 |

The exact archived start $`X_0`$ is the same in both records,

```math
X_0=(0.31700000166893005,-0.210999995470047,0.4189999997615814),
```

where each entry denotes the binary64 value parsed from JSON. The verifier proves that this exact point remains regular **through the next update in both rows**. It also proves two expanding singular directions of the derivative over each finite time interval.

Consequently no open basin requiring every orbit to stay in the regular domain can contain the entire ball of the indicated upper radius about $`X_0`$. This leaves open regular attraction of $`X_0`$ itself or of a sufficiently smaller neighborhood. The two rows give witnesses, with no assertion of minimal distance or earliest possible boundary.

## Inverting the event

Run `python research/frontier/projection_starts.py` with `python-flint==0.9.0`. The [record](../records/frontier-projection-starts.json) contains three integers in decimal strings. They give the changed coordinates of proposed centers $`q`$, with common denominator $`2^{3100}`$. Other coordinates retain their archived values. The centers were found by solving finite trajectory equations and refining their initial points. Verification uses only these centers and the original map data, with Arb at 4,200 bits.

Use the [posterior mean, update and projections](product-closures.md#exact-maps-and-verification) at the stored binary64 parameters. Write $`n`$ for the tabulated step and put $`v=2m(F^n X)-F^n X`$. For the single ring of Case 394727 use

```math
G(X)=(v_1,v_2,X_3-X_{0,3}).
```

For Case 1291273 let $`a(v),b(v)`$ be the squared distances to the two torus surfaces. Each equals the square of the difference between the distance to the corresponding circular centerline and the tube radius. The nearer surface supplies the projection, so equality is a branch boundary. Use

```math
G(X)=(a(v)-b(v),X_2-X_{0,2},X_3-X_{0,3}).
```

For both systems let $`R=2^{-2200}`$ and $`W`$ be the midpoint of the inverse of the midpoint derivative at $`q`$. The checker proves regularity of all $`n`$ preceding updates throughout $`q+[-R,R]^3`$ and the strict inequalities

```math
\begin{aligned}
\|W\|_2&\lt22,\\
\sup_{X\in q+[-R,R]^3}\|I-WDG(X)\|_2&\lt1/4,\\
\|WG(q)\|_2+2^{-2250}\|W\|_2&\lt R/4.
\end{aligned}
```

For every target $`u`$ of Euclidean norm at most $`2^{-2250}`$ the map $`X\mapsto X-W(G(X)-u)`$ contracts the closed Euclidean ball of radius $`R`$ about $`q`$ strictly inside itself. The derivative inequality implies invertibility of $`W`$ and $`DG`$. The unique inverse therefore varies smoothly. Taking $`u=0`$ proves existence of each stated start. Direct distance estimates for the entire ball about $`q`$ prove the tabulated distances. Since all coordinates of $`X_0`$ have absolute values between $`1/8`$ and $`1/2`$ and are exactly representable in binary128, the smaller half-spacing there is $`2^{-116}`$. Both perturbations are smaller.

The inverse covers more than one exceptional input. In the first row varying $`u_3`$ at $`u_1=u_2=0`$ gives a smooth arc of singular starts. In the second, varying $`u_2,u_3`$ at $`u_1=0`$ gives a smooth disk of tie starts.

## Two different successors

For the single ring approach the axial target with opposite signs of $`u_1`$ and $`u_2=u_3=0`$. The horizontal part of the limiting projected position has length $`1-r/\sqrt{1+v_3^2}`$, where $`r`$ is the tube radius. Thus the limits of the next update have separation

```math
2\beta\left(1-\frac{r}{\sqrt{1+v_3^2}}\right)>1.91.
```

For the linked rings the same target variation switches the sign of the distance difference. Both projections are regular at the endpoint. The verifier encloses the norm of their difference times $`\beta`$ strictly above 1.21. No tie choice can make the map continuous there.

In particular the input ball in each row contains two open subsets whose images after $`n+1`$ updates are separated by more than the stated gap. Almost every start in both subsets remains regular for all time by [the avoidance theorem](projection-closures.md#what-remains-true-in-the-presence-of-singularities). A singularity of the limiting trajectory therefore implies a measurable ambiguity in predicting a regular successor from rounded input.

## Expansion on the archived finite trajectories

For all points in the coordinate cube of radius $`2^{-3200}`$ about $`X_0`$, let $`D=DF^{n+1}`$ and order its singular values $`s_1\ge s_2\ge s_3`$. The verifier gives

| Map | $`s_1`$ exceeds | $`s_2`$ exceeds | $`s_3`$ is below | Absolute determinant exceeds |
| --- | ---: | ---: | ---: | ---: |
| Case 394727 | $`2^{403}`$ | $`2^{135}`$ | $`2^{-277}`$ | $`2^{262}`$ |
| Case 1291273 | $`2^{781}`$ | $`2^{253}`$ | $`2^{-1012}`$ | $`2^{23}`$ |

At each step enclose the derivative $`J`$ on the current box $`Y`$ and propagate from its midpoint $`c`$ by $`F(c)+J(Y-c)`$. Strict branch and denominator checks ensure the mean-value enclosure is valid. Multiply the derivative intervals in order. Accumulate the determinant separately as the product of one-step determinants to avoid cancellation.

Any absolute entry of $`D`$ bounds $`s_1`$ from below. Any absolute two-row, two-column minor $`M`$ bounds $`s_1s_2`$ from below since the latter is the operator norm of the second exterior power. Thus $`s_2\ge M/\|D\|_2`$ and $`s_3\le |\det D|/M`$ when $`M>0`$. The code uses $`\|D\|_2^2\le\|D^\top D\|_\infty`$. These are finite-time statements about the specified inputs. The signs of asymptotic Lyapunov exponents and the attracting status of the displayed clouds require further arguments.
