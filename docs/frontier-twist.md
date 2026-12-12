# The folded sail and the three-cycle

[Earlier geometry](twist-geometry.md) · [Return argument](return-blocks.md#two-choices-inside-the-same-trap) · [Verifier](../research/frontier/twist.py) · [Grid](../research/frontier/sail.cpp)

**The same twist parameters support two disjoint attracting sets.** In Case 1709 one is a three-cycle. The other contains orbits of unbounded least period, has positive topological entropy and captures the illustrated start. Repeating the original basin test as a real recurrence changes **nine of the 32 individual outcomes** compared with the stored floating point classification. The aggregate counts alone hide most of that discrepancy.

## All four entropy bounds

Use the [original two parameter arrays](../results/twist-geometry/candidates.json) and the [three-scroll](../results/shape_search_20261121/maps/checks/2603268.json) and [four-crest](../results/shape_search_20261121/maps/checks/3203938.json) arrays as exact dyadics. In each map, contraction by $`r`$ and translation by $`(1-r)e_1`$ precede three coordinate rotations with angles $`a_i+b_iw+h_iw^3`$ about the unchanged coordinate $`w`$ at that step. The determinant is $`r^3`$. The closed ball of radius two traps all bounded starts after a uniform wait on bounded sets. Its invariant core has zero volume. Every bounded two-sided orbit belongs to this global attractor.

| Case and certificate | Short loop | Long loop | Unique marker index | Entropy greater than |
| --- | ---: | ---: | ---: | ---: |
| [1709](../records/frontier-twist-1709.json) | 56 | 252 | 124 | 0.00535 |
| [3254](../records/frontier-twist-3254.json) | 1 | 76 | 20 | 0.04199 |
| [2603268](../records/frontier-twist-2603268.json) | 3 | 63 | 17 | 0.03612 |
| [3203938](../records/frontier-twist-3203938.json) | 4 | 68 | 37 | 0.03141 |

The [two-path proof](return-blocks.md#two-choices-inside-the-same-trap) applies unchanged. Arb encloses every derivative over the whole corresponding frame. There is also a box in the long loop disjoint from all other boxes, including all the short-loop boxes. Repeat one long loop and $`k`$ short loops. The fixed sequence is periodic and visits the marked box exactly once per word. A shorter period would immediately force a second visit. Thus **every least period** $`L+ks`$ occurs for $`k\ge0`$ and lengths $`s,L`$ from the table. This includes every integer from 76 in Case 3254. The checker uses rational degree-35 Taylor lower bounds for the two exponential terms in the entropy test.

The global results leave the component counts suggested by the three-scroll and four-crest plots unresolved. For the folded sail we can locate the symbolic dynamics inside a much smaller trap.

## The archived starts

The [input generator](../results/twist-geometry/source/validate.py) draws a 96 by 3 array with NumPy's `default_rng(20261105)`, uniform in the cube from −2 to 2. The first 32 rows belong to Case 1709. Lane numbering starts at zero. The [earlier report](../results/twist-geometry/summary.json) classifies 14 as regular and 18 by positive measured growth. We retain that report as a record of the finite computation. In the new test each initial binary64 value and coefficient is lifted exactly to the reals **once**. Subsequent arithmetic encloses the real orbit.

| Earlier numerical result | Certified convergence to period three | Certified entry into the sail trap |
| --- | --- | --- |
| Regular | 3, 5, 9, 12, 17, 19, 22, 23, 24, 31 | 6, 13, 18, 30 |
| Positive measured rate | 1, 7, 11, 27, 28 | 0, 2, 4, 8, 10, 14, 15, 16, 20, 21, 25, 26, 29 |

Each column has an infinite-time guarantee. The second column of outcomes guarantees confinement away from the three-cycle. A positive infinite-time exponent for any particular lane would be a further result. No claim is made that every floating point implementation produces the archived split.

### A trapping ellipsoid for the three-cycle

Take the center $`c`$, nonsingular matrix $`V`$ and radius $`d=10^{-8}`$ in `period_three`. Put $`H(u)=V^{-1}(F^3(c+Vu)-c)`$. On the closed Euclidean ball of radius $`d`$, enclose $`DH`$ by differentiating over the enclosing coordinate box. The maximum absolute row sum of $`DH^T DH`$ is less than $`0.82^2`$, and $`\|H(0)\|_1<d/10`$. Thus $`H`$ maps the ball strictly into itself and contracts there. The first step has no fixed point in this ellipsoid, so the unique fixed point of the third iterate has least period three. Each of its three phases lies in $`y<-1/16`$. Continuity gives a neighborhood of the entire cycle in its basin.

### A disjoint trapping grid for the sail

Starting only from the enclosed step 450 of the displayed start $`(0.1,0.2,0.3)`$, close the cubic grid of side $`1/2048`$ under images. The final union contains **1,168,288** cubes, all in $`y>-1/16`$. After closure the verifier tests every box from both symbolic loops for membership. Their two-sided orbits therefore belong to the attracting core. The 17 other starts in the last column reach this same grid by step 450. Each tested entry and each cyclic capture persists on an open neighborhood.

Here are the image estimates used in the [grid code](../research/frontier/sail.cpp). At any stage write a point as $`u+Jv+e`$ with $`\|v\|_\infty\le h`$ and $`\|e\|_2\le E`$. Start with the exact affine map, so $`E=0`$. For a rotation in coordinates $`i,j`$ about $`k`$, let $`g`$ be the linear twist, $`w_i`$ the absolute row sums of $`J`$, $`L=\sqrt{w_i^2+w_j^2}`$, $`R=\sqrt{u_i^2+u_j^2}`$ and $`A=|g|(h w_k+E)`$. The actual angle differs from the center angle by at most $`A`$. After rotating the center and applying the chain rule to $`J`$, a valid new remainder is

```math
 E'= E+|g|RE+A(hL+E)+\frac{A^2 R}{2}.
```

The terms bound the rotated old error, the angle induced by its axial component, the change in rotation applied to the displacement, and the second-order remainder on the center. The rotation has first and second angular derivatives of operator norm one on the rotating plane.

Each center angle is divided by 16, with reduced magnitude verified at most one half. Taylor polynomials through degree 15 use error $`2^{-60}`$, since $`1/(2^{16}16!)<2^{-60}`$. Four angle doublings recover the sine and cosine. Arithmetic is outward rounded with adjacent binary64 endpoints. Grid centers and half widths are exact dyadics. Image coordinates are padded by $`2^{-36}`$ before flooring. For an unresolved parent, all eight children are tested and every newly required cube is added. Every inserted cube is processed. Closure gives strict inclusion in the interior, including at grid planes, and hence compact attraction by the [nested image argument](attraction-extensions.md).

## Reproduction

Run `python research/frontier/twist.py` with the [case dependencies](closures.md#reproduction). Use `--paths-only` to verify the four entropy and least-period arguments without testing the smaller sail trap. Grid arithmetic requires IEEE binary64, gradual underflow, round to nearest, correctly rounded square root, and disabled fused contraction. The lane digest is over all 32 rows in little-endian binary64 row-major order. Entry checks use 2,200-bit Arb enclosures.
