# One twist, one to 192 components

[Proof guide](frontier.md) · [Interval certificates](../records/frontier-islands.json) · [Checker](../research/frontier/islands.py) · [Screen](../research/frontier/rotor_search.cpp)

**For every integer from 1 to 192** there is a positive choice of just one parameter $`B`$ for which

```math
 F(x,y,z)=\left(rz,\mathrm{Re}\,W,\mathrm{Im}\,W\right),
 \quad W=e^{i(a+Bz)}(1-r+rx+i r y),
 \qquad r=1/4,\quad a=-\arcsin(1/4)
```

has an attracting set with exactly that many connected components and strictly positive topological entropy. The components form a single cyclic orbit. Here an attracting set is compact, invariant with equality and uniformly attracts a neighborhood. Several such sets can occur in the same system.

| Count | Twist parameter | Proof |
| ---: | --- | --- |
| 1 | 6.94 | The connected [global attracting set](frontier-product-pair.md) contains the two-component set. |
| 2 | Any point in [6.935, 6.945] | [Two exchanged components](frontier-product-pair.md) and a golden-mean shift for the second iterate. |
| 3 | 3.9123 | Case 695615 below. Two choices every six updates. |
| 4 | 9.89132 | Case 994566 below. Two choices every eight updates. |
| 5 to 192 | [188 exact windows](../records/frontier-cascade.json) | [A common quadratic comparison](frontier-cascade.md). Two choices every two returns. |

This finite statement fixes two parameters, including the contraction at one quarter. If all three can vary, there is [a general construction](frontier-twins.md) for **any two positive counts at once**, with no finite ceiling.

The [Lean argument](frontier-cyclic.md) derives component counts and a full shift factor from the certified trapping and crossing conditions.

## One rounding cell meets two basins

Case **37302686** in the independent grid search below has $`r=238/384`$, $`a=19\pi/32`$, $`B=415/32`$. Only the initial state changes. Use D to mean the exact decimal fraction and F to mean its nearest binary64 value interpreted as an exact real. All later updates use the same real map. Every row below would be stored as the **same three floats**.

| Initial coordinates, in order 0.1, 0.2, 0.3 | Destination | Certified entry step |
| --- | --- | ---: |
| D D D | Fixed point | 140 |
| F D D | Fixed point | 131 |
| D F D | 15-component set | 520 |
| F F D | 15-component set | 153 |
| D D F | Fixed point | 95 |
| F D F | 15-component set | 247 |
| D F F | Fixed point | 166 |
| F F F | 15-component set | 385 |

Changing just the second coordinate by $`1/(5\cdot 2^{54})`$ is sufficient to move from the first row to the third. The two destinations are disjoint. A fixed point cannot belong to 15 disjoint components that the map permutes cyclically. Both basins contain open sets inside this rounding cell by strict entry and continuity.

The [interactive comparison](https://griboedow.github.io/research/chaos-attractor-lab/docs/frontier.html?family=basins&case=3#viewer) graphs the base-ten logarithm of Euclidean distance to the sink. The [diagram checker](../research/frontier/basins.py) uses 50 blocks of eight contracting steps to enclose the sink. At steps 0 through 550, it certifies an error below 0.001 in the logarithm or proves that the distance is below the displayed floor of 10 to the power −15.

For the fixed point take the closed maximum-norm cube of radius $`10^{-10}`$ about

```math
 c=(-16832111422465187,-6187898292921071,-27157692379103493)/10^{17}.
```

Arb verifies $`\|DF^8\|_\infty<0.3`$ throughout this cube, and the eighth image of the center is within one hundredth of the radius. Thus the eighth iterate is a strict self-contraction. The first image of the center also lies in the cube. Iterating from both the center and its image gives the same limit, so continuity makes that limit a fixed point of the original map. All eight entry checks begin with fresh exact inputs. This initial-state effect is independent of the [parameter rounding phenomenon](frontier-cascade.md).

## Discovery on a 26-bit grid

The numerical screen used $`2^{26}=67{,}108{,}864`$ settings. Write the integer case code as $`C=2^{18}i+2^{12}j+l`$ with $`0\le i<256`$, $`0\le j<64`$ and $`0\le l<4096`$. The exact parameters tested in the proof are

```math
 r=(96+i)/384,\qquad a=j\pi/32,\qquad B=(1+l)/32.
```

The first two rows of the certificate file carry the tag `fixed` and use the theorem's fixed contraction and phase with $`B=(C-500000)/50000`$. They come from a separate one-dimensional search and are excluded from the following grid count.

Starting from (0.1, 0.2, 0.3), the [screen](../research/frontier/rotor_search.cpp) measured finite tangent growth and compared return lags through 64 after discarding 1,152 updates. An odd affine multiplier permutes all grid indices. **91,872** rows passed this floating-point screen in the recorded run. Longer sampling informed the choice of promising lags and principal directions. These numerical decisions can vary across platforms. The table retains **42 grid examples** with exact proofs and different component counts. The unselected grid points have no verdict from this experiment. The search places no upper bound on the number of components.

## Certifying a curved strip

A row records a center $`c`$, a sequence of invertible matrices $`A_j`$, an interval $`[l,h]`$, transverse radii $`u,v`$ and optionally two polynomial coefficients at each power in increasing order. Unspecified polynomials are zero. The chart is

```math
 (w,s,t)\mapsto c+A_0(w,f(w)+s,g(w)+t)^{\mathsf T}.
```

All displayed floating data in the certificate are interpreted as their exact binary64 values. The box $`T`$ is this chart's image of $`[l,h]\times[-u,u]\times[-v,v]`$. It is a topological ball, since the shear has an explicit inverse. The additional matrices improve interval widths without altering the map.

For each subcell, iterate its center and enclose the derivative of the full composition in moving coordinates. The initial matrix is the derivative of the shear. At step $`j`$, center $`p`$, derivative enclosure $`D`$ and input offsets $`U`$, enclose the whole state by $`p+A_j D U`$. This follows by the mean value formula on the convex input cell. Evaluate $`DF`$ on that enclosure, then replace $`D`$ by $`A_{j+1}^{-1}DF A_j D`$. Use $`A_k=A_0`$ and finally differentiate the inverse shear. The checker recursively subdivides until every cell passes all of

```math
 F^k(T)\subset\mathrm{int}\,T,\qquad T\cap F^j(T)=\varnothing\quad(1\le j\lt k).
```

Thus the nested return core is connected. Its first $`k`$ phases form an attracting set with exactly $`k`$ components by [invertibility and cyclic separation](frontier-twins.md#restore-the-three-dimensional-diffeomorphism). They have zero volume since the determinant is $`r^3<1`$.

The `chains` field gives two interval lists with disjoint initial intervals and a common final interval covering both initial ones. Each interval stands for the entire transverse rectangle over it. For each adjacent pair the first coordinate of the return on the two starting end faces lies strictly on opposite sides of the target interval. This is checked on the full faces. The transverse coordinates stay in the interior by the preceding return test. Following a chain takes $`d`$ returns. At a join use the chosen next initial interval as the target, since it is contained in the common final interval. The [cyclic box proof](frontier-twins.md#two-choices-every-two-returns) applies with one variable box per intermediate return. It gives separated periodic realizations of all words and entropy at least $`(\log 2)/(kd)`$ per update. A branch label describes a choice of orbit segment, with no assumption that the sampled orbit itself follows every word.

## Verified settings

The entry column refers to the exact decimal initial fractions followed by real updates. It gives a verified entry time into the stated trapping region, without asserting the first possible entry. The 15-component row explicitly uses the rounded initial state F F F instead. For each certificate `entry` records the Arb precision and the decimal-start test step, with a negative step encoding the separate contraction test.

| Case | Components | Steps for two choices | Entry |
| ---: | ---: | ---: | ---: |
| 695615 | 3 | 6 | 38 |
| 994566 | 4 | 8 | 4055 |
| 2449512 | 8 | 16 | 24 |
| 14983374 | 10 | 20 | 27 |
| 25981075 | 11 | 22 | 2956 |
| 6545522 | 12 | 24 | 58 |
| 15921329 | 13 | 26 | 3551 |
| 8126575 | 14 | 28 | 260 |
| 37302686 | 15 | 30 | 385 (F F F) |
| 16646263 | 16 | 32 | 179 |
| 11067539 | 17 | 34 | 478 |
| 1761378 | 18 | 36 | 28 |
| 19206314 | 19 | 19 | 173 |
| 16658622 | 20 | 40 | 498 |
| 13586553 | 21 | 42 | 248 |
| 28430472 | 22 | 44 | 487 |
| 15810724 | 23 | 46 | 137 |
| 17649782 | 24 | 24 | 237 |
| 20467824 | 25 | 50 | 685 |
| 29474980 | 26 | 52 | 3412 |
| 405631 | 27 | 54 | 311 |
| 46715018 | 28 | 56 | 556 |
| 13201519 | 30 | 30 | 71 |
| 31772877 | 31 | 62 | 367 |
| 12120212 | 32 | 64 | 8665 |
| 15638661 | 33 | 66 | 87 |
| 38588645 | 34 | 68 | 7334 |
| 6984625 | 35 | 70 | 1831 |
| 54386833 | 36 | 72 | 412 |
| 3223633 | 40 | 80 | 354 |
| 27541661 | 41 | 164 | 152 |
| 24981668 | 42 | 84 | 658 |
| 15888484 | 44 | 88 | 3360 |
| 23535805 | 45 | 90 | 1830 |
| 12701913 | 48 | 96 | 261 |
| 43303134 | 49 | 98 | 623 |
| 25047205 | 50 | 100 | 895 |
| 39583928 | 53 | 212 | 344 |
| 26898583 | 54 | 108 | 136 |
| 32542917 | 55 | 110 | 530 |
| 42008715 | 56 | 112 | 2238 |
| 246029 | 60 | 120 | 1041 |
| 33112275 | 63 | 126 | 206 |
| 26378356 | 64 | 256 | 975 |

## Reproduction

Run `python research/frontier/islands.py` to verify all 44 certificates and initial-state tests. Run `python research/frontier/product_pair.py` and `python research/frontier/cascade.py` to complete the fixed-contraction series.

The much larger optional discovery run can be split into disjoint half-open index ranges. Keep the output outside the checkout.

```sh
g++ -std=c++20 -O3 -ffp-contract=off research/frontier/rotor_search.cpp -o /tmp/rotor_search
/tmp/rotor_search 0 67108864 > /tmp/rotor-candidates.tsv
```
