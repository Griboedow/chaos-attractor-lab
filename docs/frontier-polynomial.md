# Any finite list of component counts in a planar polynomial family

[Two counts in the single twist](frontier-twins.md) · [Cyclic trapping argument](frontier-cyclic.md) · [Integer search and verifier](../research/frontier/polynomial.py)

**Theorem.** Fix the number $`m\ge1`$ of requested attracting sets. A single real analytic one-parameter family of polynomial automorphisms of the plane, of degree exactly $`2m`$, works for **every** list of positive integers $`k_0,\ldots,k_{m-1}`$. At a set of positive integer parameters of positive lower density, the same map has $`m`$ pairwise disjoint local attracting sets with these component counts. The components of each set are cyclically permuted. Every component has zero area and is nondegenerate.

The entropy on set $`i`$ is at least $`(\log 2)/(2k_i)`$. More generally, fix any $`0<\eta<1`$. One can require entropy above $`(1-\eta)(\log 2)/k_i`$ on **all** the sets and still obtain positive lower density. The coefficients at every integer parameter are rational. Each successful strict construction persists under small perturbations.

For example a **single degree-ten map** works simultaneously for the counts 1, 2, 3, 7 and 23. The [verifier](../research/frontier/polynomial.py) finds and checks an integer giving those counts. The degree depends on the number of requested sets, independently of how long their component cycles are. There is no assertion that these sets exhaust the attractors or that each entire set is transitive.

The [Lean theorem](frontier-polynomial-lean.md) handles all finite lists at once in an open parameter region. The integer selection and the strengthened entropy estimate are proved separately below.

## One fixed family

Number the centers $`i=0,\ldots,m-1`$. For $`t>1`$ set

```math
\begin{aligned}
N_i&=2^{2^i},\quad \theta_i=2\arctan N_i,\quad d_i=1+\cos(t\theta_i),\\
D_i&=\prod_{j\ne i}(i-j)^2,\quad \delta_i=1/(tD_i),\quad
L_i(y)=\prod_{j\ne i}\frac{y-j}{i-j},\\
H_t(y)&=\sum_i(i-d_i\delta_i)(1-2L_i'(i)(y-i))L_i(y)^2,\\
P_t(y)&=t\prod_j(y-j)^2+H_t(y),\\
F_t(x,y)&=(y,P_t(y)-t^{-3}x).
\end{aligned}
```

Empty products equal one. This is a generalized Hénon map with explicit inverse $`(u,v)\mapsto(t^3(P_t(u)-v),u)`$. The determinant is $`t^{-3}`$. The polynomial $`H_t`$ has degree at most $`2m-1`$, takes the value $`i-d_i\delta_i`$ at center $`i`$ and has zero derivative there.

All these maps are considered locally in the indicated trapping regions. The polynomial may have orbits escaping to infinity.

## The scalar return problem

Write $`Q_d(X)=X^2-d`$. For each positive $`k`$ we first construct a scalar return with two full branches at a limiting parameter, approached by **strict traps** of return length $`k`$. The intermediate phases of a strict trap avoid its starting interval.

For $`k=1`$ take the interval $`[-2,2]`$ at $`d=2`$. For $`d<2`$ close to 2, $`Q_d([-d,d])=[-d,d^2-d]`$ and $`d^2-d<d`$. A sufficiently small enlargement gives a strict trap.

For $`k\ge2`$ let $`g_d(v)=\sqrt{d+v}`$, $`G_d=g_d^{k-2}`$. Vary $`h`$ from zero to $`0.85`$ if $`k=2`$, and to $`0.5`$ otherwise. Choose $`d=d(h)`$ by

```math
 d^2-d=G_d(h).
```

For $`k=2`$ use the root $`(1+\sqrt{1+4h})/2`$. For $`k\ge3`$ there is exactly one root in $`[1.7,2]`$. At the left endpoint the right side is at least $`\sqrt{1.7}>1.19`$. At the right endpoint it is strictly below 2. At every application to a nonnegative argument the derivative with respect to $`d`$ updates from $`u`$ to $`(1+u)/(2\sqrt{d+v})`$, so it remains below one. The left side has derivative at least 2.4. The solution varies continuously.

This choice forces $`Q_d^k(0)=h`$. To follow the other endpoint consider

```math
 E(h)=(h^2-d)^2-d-G_d(-h)=G_d(h)-G_d(-h)-2dh^2+h^4.
```

It is positive for small positive $`h`$, since the divided difference of $`G_d`$ tends to a strictly positive derivative. It is negative at the right endpoint. For $`k\ge3`$ the first two terms of $`(1/4-d)^2-d-G_d(-1/2)`$ give at most $`1.0625`$ before subtracting at least $`\sqrt{1.2}`$. For $`k=2`$ use

```math
 E(h)=(h^2-d+h)(h^2-d-h+1).
```

The second factor is negative throughout the positive range and the first is positive at $`0.85`$.

Let $`h_*`$ be the first positive zero. For $`0<h<h_*`$, the first image of $`[-h,h]`$ is strictly below $`-h`$. For $`k=2`$ this follows from the factorization. For $`k\ge3`$ it follows from $`h\le1/2`$. The second image lies in $`(G_d(-h),G_d(h)]`$. Applying the prescribed positive branch forward, the intermediate images at times 2 through $`k-1`$ stay above $`h`$ since all positive inverse iterates of $`-h`$ exceed it. The final image lies in $`(-h,h]`$. A small enlargement to $`[-H,H]`$ therefore yields strict trapping and preserves separation from every earlier positive image. At $`h=h_*`$ the same calculation with endpoints included gives two strictly monotone branches of $`R=Q_d^k`$ onto the whole interval, one from each half.

## Keeping the entropy after making the trap strict

At the limiting parameter use $`R^\ell`$, with $`\ell\ge2`$. Each of its $`2^\ell`$ monotone branches maps its closed domain onto the entire interval. Discard the two branches touching its outer endpoints. Place the remaining domains in the interior of a slightly smaller interval $`J`$. Trim the domains by a sufficiently small amount at each end. This gives $`2^\ell-2`$ disjoint closed intervals in $`J`$ whose endpoint images straddle $`J`$ **strictly**. All inequalities persist as we pass to one of the nearby strict traps. They also persist on an open interval of $`d`$ values in $`(0,2)`$ with the enlarged box held fixed. All scalar orbit segments used here stay inside $`(-4,4)`$.

## Simultaneous passage to the plane

Put $`M=m+2`$. Around each center use $`y=i+\delta_i X`$ and allow the entire transverse range $`|x|\le M`$. In these coordinates one update gives

```math
 x'=i+\delta_i X,\qquad
 X'=X^2 L_i(y)^2-d_i+
 \frac{H_t(y)-H_t(i)}{\delta_i}-\frac{x}{t^3\delta_i}.
```

Uniformly for $`|X|\le4`$ and $`t>16m`$, the difference between $`X'`$ and $`Q_{d_i}(X)`$ has magnitude at most

```math
 \frac{512m+64M^{2m+6}}{t}.
```

Indeed $`|L_i(y)^2-1|\le e^{8m/t}-1\le16m/t`$. Along the short segment from $`i`$ to $`y`$, each factor in a Lagrange numerator has magnitude at most $`M`$, and each denominator has magnitude at least one. Product differentiation bounds $`|L_j|,|L_j'|,|L_j''|`$ by $`M^{m-1}`$ each. The linear factor in $`H_t`$ is bounded by $`3M^2`$ with derivative at most $`2m`$, using $`|L_j'(j)|\le m`$. Hence $`|H_t''|\le20M^{2m+2}`$. The first derivative vanishes at the center. Taylor's estimate and $`D_i\le M^{2m-2}`$ now give the displayed coarse bound.

For each count choose a closed interval of scalar parameters of positive length inside the corresponding open window. Finitely many iterates on compact boxes are involved. For all sufficiently large $`t`$ with the prescribed $`d_i`$ in these intervals, the uniform error bound preserves all strict inequalities. In particular the rectangles $`|x|\le M, |X|\le H`$ return strictly inside themselves and avoid all their earlier phases. Different centers remain disjoint because each phase has $`|y-i|<4/t`$.

The [cyclic trapping and crossing proof](frontier-cyclic.md) gives exactly $`k_i`$ connected components on set $`i`$. Each component supports a compact subsystem of the $`k_i\ell`$-th iterate factoring onto a full shift on $`2^\ell-2`$ letters. Invertibility carries the conclusion across all phases. The entropy per update is at least

```math
 \frac{\log(2^\ell-2)}{\ell k_i}.
```

Taking $`\ell=2`$ gives the first bound, and large $`\ell`$ gives the strengthened claim. The area claim follows by invariance and the constant determinant. The [periodic box argument](frontier-twins.md#two-choices-every-two-returns) also realizes each periodic word by a periodic point.

## Why integer parameters suffice

Write $`\mathrm i=\sqrt{-1}`$. Each angle satisfies

```math
 e^{\mathrm i\theta_j}=\frac{1+\mathrm iN_j}{1-\mathrm iN_j}.
```

Thus all $`d_j`$ at integer times are rational. No nontrivial integer product of these unit complex numbers equals one. In the Gaussian integers each numerator is coprime to its conjugate, since a common divisor divides 2 and its norm is odd. The norms $`1+N_j^2`$ for different indices are pairwise coprime by the Fermat number product identity. After clearing denominators in a proposed multiplicative relation, two coprime products of nonunits would have to be equal.

For each nonzero integer frequency vector the mean of the corresponding Fourier character along the sequence of angle vectors at integer times tends to zero by the finite geometric series formula. Trigonometric polynomial approximation therefore gives uniform distribution on the angle torus. The preimage of our closed parameter rectangle under the coordinatewise cosine rule has positive measure and boundary of measure zero. A positive proportion of integers visit it. Discarding finitely many small integers does not change this density.

## Small integer examples

[Compare the return curves](https://griboedow.github.io/research/chaos-attractor-lab/docs/frontier.html?family=integers&case=574712355#viewer) · [41 integer certificates](../research/frontier/polynomial_small.py) · [Diagram data](../records/frontier-integers.json)

Small counts can use much shorter parameters than those from lattice reduction. Keep the formula above, including the angles. The component counts below refer to **different attracting sets of one map**, in the order of the centers starting at zero.

| Degree | Integer $`t`$ | Component counts |
| ---: | ---: | --- |
| 4 | 1,464 | 1, 2 |
| 6 | 33,043 | 3, 2, 1 |
| 6 | 100,237 | 2, 3, 1 |
| 8 | 42,741,557 | 3, 4, 2, 1 |
| 8 | 574,712,355 | 1, 2, 3, 4 |
| 8 | 740,654,042 | 4, 3, 2, 1 |

Run `python research/frontier/polynomial_small.py` to verify all 41 maps, including 36 of degree eight. Each pair in `INPUTS` gives a count $`k`$ and a positive integer $`h`$. Set $`H=h/10^8`$. The box is $`|x|\le m+1`$, $`|X|\le H`$, with $`X=(y-i)/\delta_i`$ as above. The checker expands the actual polynomial and substitutes the affine chart using 256-bit Arb arithmetic. In the normalized polynomial it groups all terms of degree at least two as $`X^2`$ times a polynomial evaluated by Horner's rule. Squaring uses the interval of absolute values.

All steps satisfy $`|X|<4`$, so different centers never overlap. The first $`k-1`$ images miss the initial longitudinal interval. The $`k`$th image lies strictly inside the full box. On each of the strips $`H/30\le |X|\le 7H/10`$ the two longitudinal endpoint faces map to opposite sides of both strips after $`2k`$ updates. The tests include the entire transverse interval and both signs. The cyclic argument therefore gives the stated counts and entropy at least $`(\log2)/(2k)`$ per update.

The site draws 129 samples of the return with $`x=i`$ and $`X/H`$ equally spaced from −1 to 1. Each stored normalized output is within one millionth of the real value. The strips and box bounds are verified independently of the samples. The numerical screen used the scalar parameters to select these integers. No claim is made that any integer is the first possible one.

## Reproduction

Run from the root using `python-flint==0.9.0` and `mpmath==1.3.0`.

```sh
python research/frontier/polynomial.py
python research/frontier/polynomial.py 3 17 42 100 192
```

The search uses high-precision approximations and a reduced integer lattice to propose one simultaneous phase match. It prints a single integer $`t`$, a binary depth and integer halfwidth numerators. The independent `verify` routine uses only these integers and the requested counts. It encloses the scalar recurrence with an error interval at **each** update, including all transverse choices. It checks every intermediate phase and the strict return of the entire rectangle. At the two positive strip endpoints $`H/30`$ and $`7H/10`$ it checks opposite strict crossings after two returns. The same enclosures apply to the negative endpoints because the scalar part squares its input.

The search is a heuristic for locating one successful integer, with no speed guarantee for long lists. The statement for all finite lists follows from the analytic argument. No expansion of the enormous rational coefficients of the polynomial is needed.
