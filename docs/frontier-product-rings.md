# Positive entropy in all three multiring attractors

Each of the [three-, four- and five-ring polynomial attractors](../results/wow_search_20261122/symmetry/README.md)
contains a compact invariant subsystem in its **planar interior**. On this
subsystem every tangent direction expands exponentially. Both Lyapunov
exponents of every invariant ergodic probability there are positive.
The subsystem has zero area and cannot itself attract a neighborhood.
Which invariant measure the original portrait samples remains undetermined.

The entropy bounds below concern the attracting sets. The older itineraries
through the gaps between rings belong to a disjoint invariant set.

| Case | Rings | Inverse loops by length × count | Entropy exceeds | Uniform expansion rate exceeds |
| --- | ---: | --- | ---: | ---: |
| Case 205188 | 3 | 117 × 1, 234 × 4, 351 × 57 | 0.0130143 | 0.0000368 |
| Case 5529 | 4 | 416 × 1, 1248 × 1, 1664 × 16 | 0.0020780 | 0.0004405 |
| Case 202080 | 5 | 255 × 1, 2040 × 1, 2295 × 2, 2550 × 1, 2805 × 4, 3060 × 2 | 0.0013687 | 0.0001681 |

The units are nats per ordinary iteration. All lengths count ordinary
updates, including the intermediate visits to other bands.

## Data and reproduction

Run the [annulus verifier](../research/wow_search_20261122/symmetry/certify.py)
to establish the ambient attractors. The [inverse verifier](../research/frontier/product_rings.py)
then reads the same [exact hexadecimal inputs](../results/wow_search_20261122/symmetry/annuli.json)
and a [short list of branch choices](../records/frontier-product-rings.json).
It requires Python with `python-flint==0.9.0` and uses outward ball arithmetic
at 220 bits. Use `--case 202080` on the second command to check just one row.

```sh
python research/wow_search_20261122/symmetry/certify.py --verify
python research/frontier/product_rings.py
```

The reference points come from the [periodic source calculations](annular-interiors.md).
To find alternatives, follow the polynomial backwards through the successive
annuli, trying inverse solutions from both extreme radii in a band with a
radial fold. Keep paths returning near the reference point. The letters
`L` and `H` record low and high Newton seeds. A block without further
letters uses the reference orbit as its proposal. The proof checks each
proposed inverse independently.

## Rotating the return

Write $`\zeta=\exp(2\pi i/n)`$. With the coefficient names of the original
study and $`a=\alpha+i\delta`$, the real polynomial on the complex plane is

```math
F(z)=(\lambda+i\omega+a|z|^2+\beta\,\mathrm{Re}(z^n))z
     +\gamma\bar z^{n-1}+\eta\bar z^{2n-1}.
```

It satisfies $`F(\zeta z)=\zeta F(z)`$. The earlier strict trapping proof gives
a cyclic family of disjoint closed annuli with union $`N`$. Their nested
forward images have intersection $`A`$, a compact attractor with one component
in each annulus. Both $`N`$ and $`A`$ are invariant under rotation by $`\zeta`$.

| Case | Order $`n`$ | Block $`m`$ | Turn $`j`$ | Phase | Base half-width $`\delta_0`$ |
| --- | ---: | ---: | ---: | ---: | ---: |
| Case 205188 | 18 | 117 | −10 | 76 | 0.000005 |
| Case 5529 | 18 | 416 | 0 | 311 | 0.000000001 |
| Case 202080 | 20 | 255 | −2 | 254 | 0.0000000002 |

One block is $`T=\zeta^{-j}F^m`$. Its rotation is applied once at the wrap
of the phase counter, which starts at the listed phase and advances modulo
$`m`$. Commutation makes this exactly the same map. Every loop of length
$`b m`$ is a regular inverse branch of $`T^b`$ mapping a common closed base
$`D=c+B[-\delta_0,\delta_0]^2`$ strictly into itself. The base lies inside an
annulus. Its rotated copies are disjoint.

## A check for long inverse paths

All inequalities between vectors below are componentwise. Absolute values
of matrices are entrywise. Matrix norms are maximum row sums. Approximate
Newton centers and bases can have any accuracy that permits the strict tests.

Suppose the previous inverse image lies in $`x+R[-d,d]`$. For the next
single step $`f`$ (either $`F`$ or its rotated version), propose the
preimage box $`z+V[-r,r]`$. The verifier rotates $`V`$ along the first
inverse tangent vector to limit overestimation. Choose a point matrix $`C`$
close to $`V^{-1}Df(z)^{-1}R`$ and put $`P=CR^{-1}`$. Bound

```math
o=|P(f(z)-x)|,\qquad
|I-PDf(z+V u)V|\le E\quad (|u|\le r).
```

The bound $`E`$ uses the center Jacobian plus the directional second
derivatives over the full box. In column $`k`$ the extra terms are bounded
by the sum of $`r_i|P D^2f[V_i,V_k]|`$ over $`i=1,2`$. To check the
implementation, with $`u=\bar z`$ the three unrotated complex derivatives are

```math
\begin{aligned}
F_{zz}&=2a u+\tfrac12\beta n(n+1)z^{n-1},\\
F_{zu}&=2a z+\tfrac12\beta n u^{n-1},\\
F_{uu}&=\tfrac12\beta n(n-1)zu^{n-2}
       +\gamma(n-1)(n-2)u^{n-3}
       +\eta(2n-1)(2n-2)u^{2n-3}.
\end{aligned}
```

For complex directions $`v,w`$ combine these with $`vw`$, $`2\mathrm{Re}(v\bar w)`$
and $`\overline{vw}`$ respectively. The same turn multiplies the output
and both derivatives when the phase wraps.

The verifier requires

```math
o+|C|d+Er\lt r.
```

For every $`y\in x+R[-d,d]`$ the map $`u\mapsto u-P(f(z+Vu)-y)`$
therefore sends the trial box strictly inside itself. Since $`Er\lt r`$,
it contracts in the maximum norm with coordinate weights $`r_i`$.
In particular $`P`$ and $`Df`$ are nonsingular, and the unique fixed point
provides a smooth inverse branch throughout the target box.

### Transport across thousands of steps

Let $`S`$ enclose the derivative of the previous inverse composition with
respect to the original base coordinates, expressed in the previous frame.
Let $`e`$ bound the coordinate error for the particular input at the base
center. Initially $`S=I`$, $`e=0`$, $`R=B`$ and $`d=\delta_0(1,1)^\top`$.
Use $`U=(I-E)^{-1}`$ and $`W=CS`$. Since $`Er\lt r`$, the nonnegative
Neumann series for $`U`$ converges. For any error matrix $`|J|\le E`$,

```math
|(I-J)^{-1}W-W|\le UE|W|.
```

Differentiating the inverse equation gives a new derivative enclosed by
$`S'=W+[-UE|W|,UE|W|]`$. Applying the fixed-point bound at the center gives

```math
e'=U(o+|C|e),\qquad d'=e'+|S'|\,\delta_0(1,1)^\top .
```

Thus $`z+V[-d',d']`$ encloses the entire new image by the mean value theorem.
Each trial box must also stay in the correct open annulus. At the final step
return to the original coordinates with $`M=B^{-1}V`$. For each inverse
composition $`g`$ of length $`L`$ the verifier tests

```math
\ell_g=\|MS'\|_\infty\lt1,\qquad
\|B^{-1}(z-c)\|_\infty+\||M|e'\|_\infty+\ell_g\delta_0\lt\delta_0 .
```

These are contraction and strict inclusion on the same base. The code
also checks $`\ell_g\exp(Ls)\lt1`$ at the listed uniform expansion rate
$`s`$.

## Locating the dynamics inside the attractor

There is a short branch of one block. It gives $`D\subset T(D)`$.
Therefore $`D\subset T^k(N)=F^{km}(N)`$ for all $`k`$ and $`D\subset A`$.
For any infinite loop word, its nested inverse images of $`D`$ shrink to
one point. The coding is continuous by uniform contraction. Denote the
compact image by $`K_0`$. It lies in the interior of $`D`$ and satisfies
$`K_0=\bigcup_g g(K_0)`$.

Include all rotations and all intermediate stages to get

```math
K=\bigcup_{d=0}^{n-1}\bigcup_g\bigcup_{k=0}^{L_g-1}
  \zeta^d F^k(g(K_0)).
```

After a complete loop of $`b`$ blocks the ordinary orbit returns to a
copy of $`K_0`$ rotated by $`\zeta^{jb}`$. Hence $`F(K)=K`$.
Every intermediate step is locally invertible, so open subsets of $`A`$
around coded points map to open subsets of $`A`$. This puts the whole of
$`K`$ in the interior of $`A`$. The cyclic permutation of the bands makes
$`K`$ meet each component. Total inverse contraction on complete loops
and a uniform bound on the finitely many partial-loop derivatives give

```math
\liminf_{t\to\infty}\ \inf_{x\in K}
  t^{-1}\log\sigma_{\min}(DF^t(x))>s .
```

Indeed the strict comparison with $`s`$ has a common positive margin
over finitely many loops. Use rotated copies of the base norm at returns,
then use uniform equivalence with the Euclidean norm.

## Counting and distinguishing the words

For each pair of distinct loops, there is a common number of steps back
from their endpoints at which their radii differ by more than $`10^{-6}`$.
The verifier checks this with intervals for every possible terminal input
in the base. Rotations do not affect the gap.

Two distinct words of equal total duration can have their common suffix
removed. The two remaining last loops differ. Their radial gap separates
the original forward orbit segments at some time strictly before their
end, independently of any continuation. With $`N_t`$ denoting the number
of words of duration $`t`$,

```math
\sum_{t\ge0} N_t z^t
 =\sum_{k\ge0}\left(\sum_g z^{L_g}\right)^k .
```

At the unique positive $`h`$ satisfying $`\sum_g e^{-h L_g}=1`$, the series
diverges for $`z=e^{-h}`$. Thus $`\limsup N_t^{1/t}\ge e^h`$, giving
$`h_{\mathrm{top}}(F|_A)\ge h_{\mathrm{top}}(F|_K)\ge h`$.
Each tabulated entropy value gives a sum strictly greater than one.

In fact the entropy on $`K`$ equals $`h`$. Stop each word just after it
first covers $`t+C`$ iterates. With branch probabilities $`e^{-h L_g}`$
the resulting cylinders have total probability one, each of mass at least
$`e^{-h(t+C+L_{\max})}`$. For a fixed spatial tolerance choose $`C`$
large. During the first $`t`$ iterates, each remaining common suffix contains
arbitrarily many complete loops as $`C`$ increases. Uniform contraction
then makes each cylinder small at every observed time, using uniform
continuity for the finitely many partial loops. Rotations and possible
initial partial loops change the count by at most a fixed factor and a fixed
increase of $`C`$. This gives the matching upper bound on $`K`$.

## First returns and exact periods

The verifier also finds inverse loops with no intermediate visit to any
rotated base. For these loops each intermediate image is separated from
every base by a radial gap, a Cartesian interval test or a coordinate gap
after applying $`B^{-1}`$. There are at least 50 such choices in Case 205188,
18 in Case 5529 and 2 in Case 202080. For this restricted alphabet the
successive first returns recover the lengths. The radial test distinguishes
different symbols of equal length.

Choose a one-block loop and one longer first return of $`b`$ blocks, with
$`b=2,3,11`$ respectively in table order. For every integer $`k\ge b`$
repeat one longer loop and $`k-b`$ short ones. The fixed point of the
contracting inverse composition closes up to the rotation $`\zeta^{jk}`$.
The unique long return in the word forces any exact period to be a multiple
of $`km`$, because an exact return is a visit to a base followed by the
same sequence of first-return lengths. No base contains zero. The least
ordinary period is therefore

```math
km\,\frac{n}{\gcd(n,jk)} .
```

This determines the **entire least-period spectrum on the subsystem
using only the verified first-return branches**.

| Case | Least periods on that subsystem |
| --- | --- |
| Case 205188 | All positive multiples of 1053 |
| Case 5529 | All positive multiples of 416 except 832 |
| Case 202080 | All positive multiples of 2550 |

Indeed any periodic orbit in this subsystem visits a rotated base.
Over one period starting there it completes an integer number $`k`$
of blocks. Disjointness of the rotated bases forces $`jk=0`$ modulo
$`n`$. Thus $`k`$ is a multiple of $`n/\gcd(n,j)`$, respectively
9, 1 and 10. For every such $`k\ge b`$ the construction above gives
exactly $`km`$. The all-short code gives the least positive multiple
in every row, since the base returns after one block up to rotation.
In Case 5529 the only possible two-block itinerary repeats the unique
short branch. Its inverse is a contraction and the turn is zero,
so its twice-repeated word gives the very same one-block cycle.
The exclusion of 832 applies to this subsystem alone.

## Why the expanding subsystem does not attract

In one inverse step the coordinate Jacobian is $`(I-J)^{-1}C`$ for some
$`|J|\le E`$. Bound its absolute determinant by enclosing the determinant
of the denominator and multiply these bounds along each loop, including
the final factor $`|\det M|`$. Summed over the branches, the bounds are
below 0.000002, 0.00434 and 0.03118 respectively. The area formula and
$`K_0=\bigcup_g g(K_0)`$ give zero area for $`K_0`$, hence also for the
finite union $`K`$ of smooth images.

If $`K`$ attracted a neighborhood uniformly, some iterate would have
uniformly contracting local inverses at all points of $`K`$. By compactness
they would map balls of a common sufficiently small radius about the image
points inside balls of that radius about their preimages. Iterating forward
from one such ball would cover balls of unchanged radius centered on $`K`$.
Uniform attraction and a convergent subsequence of centers would force
$`K`$ to contain an open ball, contrary to zero area. This leaves the larger
annular attractor and its attraction proof intact.
