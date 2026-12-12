# Hyperbolic sets beyond the acceptance switch

[Portrait register](attraction-audit.md#case-index) · [RK23](rk23-controller/manuscript.md) · [RK45](rk45-controller/manuscript.md) · [Global bounds and switch proof](step-closures.md#why-deterministic-equality-fails) · [Verifier](../research/frontier/steps_graph.py)

## What is proved

For **each of the four archived controller maps** there is a compact invariant Cantor set $`\Lambda`$ with a full description by a finite directed graph. It has positive topological entropy and a uniform hyperbolic splitting into two contracting directions and one expanding direction. Its periodic points are dense and every one is a saddle.

**No compact strictly invariant neighborhood attractor has even one of these points in its basin.** The obstruction is specific to the hard acceptance rule. The sets are contained in the compact forward-invariant core of the [trapping theorem](step-closures.md#the-strict-block). Strict invariance of an attractor means equality $`F(C)=C`$. The result leaves open smaller basins elsewhere, attraction under a weaker definition, and the long-term behavior of individual portrait starts.

| Solver and case | Base period | Number of loops | Entropy per accepted update, lower bound | Proved least periods include |
| --- | ---: | ---: | ---: | --- |
| RK23 Case 381 | 18 | 9 | 0.01307675 | Every integer from 814 |
| RK23 Case 883 | 21 | 9 | 0.01196979 | Every integer from 644 |
| RK45 Case 335 | 74 | 6 | 0.00217214 | Every even integer from 11,236 |
| RK45 Case 448 | 33 | 7 | 0.00423527 | Every integer from 3,725 |

The entropy bounds use natural logarithms and each is strict. The period thresholds are exact within the indicated symbolic sets. Excluding a period here does not exclude it elsewhere in the full map.

## The graph and the dynamics

The [equations and parameters](step-closures.md#the-trial-and-its-error) are those of the autonomous real accepted-step recurrence $`F`$, with the clock and endpoint clipping omitted. We verify both decimal and binary64 lifts of the safety factors. Every decision is strict on the invariant sets. The obstruction uses the exact choice to reject at equality outside those sets.

Use one common vertex. For each listed length $`n`$, attach a directed loop of $`n`$ edges, disjoint from the other loops except at that vertex. The dynamics on $`\Lambda`$ is conjugate to advancing one edge on the space of all two-sided infinite walks. Every loop may be followed by every other loop, including itself.

| Case and certificate | Loop lengths in accepted updates |
| --- | --- |
| [381](../records/frontier-steps-381.json) | 18, 252, 246, 256, 262, 278, 307, 338, 365 |
| [883](../records/frontier-steps-883.json) | 21, 273, 281, 289, 293, 300, 317, 319, 345 |
| [335](../records/frontier-steps-335.json) | 74, 1702, 1534, 1588, 1608, 1684 |
| [448](../records/frontier-steps-448.json) | 33, 858, 855, 864, 873, 1010, 1028 |

The first length $`m`$ is the base period. The second length $`N`$ is a multiple of $`m`$. Choosing either its long loop or $`N/m`$ base loops at each successive block of $`N`$ updates gives a full two-sided binary shift for $`F^N`$ on a compact subset.

### Entropy and least periods

Write $`\mathcal L`$ for the list of lengths. The unique positive solution of

```math
\sum_{n\in\mathcal L}\exp(-hn)=1
```

is the entropy. Indeed, the generating function of all concatenations returning to the common vertex, including the empty walk, is $`1/(1-\sum_{n\in\mathcal L}z^n)`$. Its convergence radius is $`\exp(-h)`$ by the geometric series and positivity. The exponential growth rate is unchanged by allowing arbitrary endpoints. Each finite path extends at either end by a bounded number of edges to a concatenation. This gives the entropy of the edge shift by counting finite words. The verifier checks the sum on either side of the root, using the table bound and that bound plus $`10^{-8}`$.

The least periods are exactly the individual loop lengths and all sums using at least two distinct loop types. For a mixed sum, put all copies of each type in a single run. This cyclic word is primitive because a nontrivial repetition would repeat at least one transition between different types. Any shorter edge period would preserve visits to the common vertex and hence repeat the word of loops. A walk confined to one type has just that loop's least period.

The script computes reachable sums by addition of a single loop to a smaller reachable sum, starting at zero. A sum is mixed precisely when two distinct loop lengths can be subtracted leaving a reachable sum. Let $`d`$ be the greatest common divisor of all lengths. Once $`m/d`$ consecutive multiples of $`d`$ are mixed, adding $`m`$ covers every later multiple. The last missing multiples checked this way are 813, 643, 11,234 and 3,724 in table order.

## An orbit for every walk

The numerical search began with short returns, then looked for trajectories leaving and returning near a selected periodic orbit. Solving finite boundary problems supplied the records above. Their floating-point accuracy and the provenance of any particular close return play no role in the inequalities. The verifier treats each binary64 input as an exact dyadic, refines the paths and tests the resulting dyadic centers again.

Each loop has a template $`p_0,\ldots,p_n`$, **including** its final point. The base template repeats its first point at the end. For the other templates we attach extra base circuits at each end of the recorded states before refinement. The two rows of $`S`$ and the single row of $`U`$ form an invertible stored frame. For any two-sided concatenation indexed by $`j\in\mathbb Z`$, with lengths $`n_j`$, keep endpoint copies separate and use residuals

```math
\begin{aligned}
g_{j,0}(x)&=\big(S(x_{j,0}-x_{j-1,n_{j-1}}),\,U(x_{j,n_j}-x_{j+1,0})\big),\\
g_{j,i}(x)&=x_{j,i}-F(x_{j,i-1}),\qquad 1\le i\le n_j .
\end{aligned}
```

Thus $`g(x)=0`$ is precisely the orbit equation with the joins matched. On bounded paths use the supremum of component magnitudes. On residuals multiply each interior entry by $`W`$ before taking the supremum, denoted $`\|\cdot\|_*`$. The radii used below are $`\epsilon=2^{-e}`$ and $`r=2^{-a}`$, local notation unrelated to the oscillator norm.

| Case | Added base circuits before and after | $`W`$ | $`e`$ | $`a`$ |
| --- | --- | ---: | ---: | ---: |
| 381 | 2 and 5 | 256 | 34 | 29 |
| 883 | 3 and 3 | 1,024 | 41 | 35 |
| 335 | 9 and 6 | 4,096 | 47 | 39 |
| 448 | 8 and 10 | 8,192 | 58 | 47 |

### A finite inverse for each loop

For residuals within a single loop we construct a comparison problem with an explicit inverse. Only matrices of size at most three are required, even for the longest loops.

Take $`J_i`$ to be the componentwise midpoint of the derivative enclosure at the center $`p_i`$, for $`0\le i\lt n`$. Construct frames $`H_i`$ by stacking two rows $`S_i`$ over one row $`U_i`$. Start with $`S_0=S`$ and $`U_n=U`$. The script obtains the next $`S_{i+1}`$ from $`S_iJ_i^{-1}`$, and the previous $`U_i`$ from $`U_{i+1}J_i`$, by normalizing selected columns and taking dyadic midpoints. The only required properties of these choices are invertibility and the tested estimates. In particular no exact invariant directions are assumed.

Write $`A_i,D_i`$ for the two diagonal blocks of $`H_{i+1}J_i H_i^{-1}`$ in this splitting and define

```math
M_i=H_{i+1}^{-1}
\begin{pmatrix}A_i&0\\0&D_i\end{pmatrix}H_i.
```

The inverse $`B`$ on one loop solves

```math
S v_0=b_s,\qquad U v_n=b_u,\qquad v_{i+1}-M_iv_i=f_{i+1}.
```

In coordinates $`(y_i,z_i)=H_i v_i`$, start with $`y_0=b_s`$, $`z_n=b_u`$ and use

```math
\begin{aligned}
y_{i+1}&=A_i y_i+S_{i+1} f_{i+1},\\
z_i&=D_i^{-1}(z_{i+1}-U_{i+1} f_{i+1}).
\end{aligned}
```

All needed matrix inversions are enclosed by Arb. These two recurrences prove that $`B`$ exists and is invertible. Use their direct sum over all selected loops for the sequence operator, also denoted by $`B`$. Since there are finitely many loop types its inverse is bounded.

For inputs of weighted norm at most one, the boundary coordinates are bounded by one and the forcing components by $`1/W`$. The script bounds the response in each component. To limit overestimation, consecutive segments with linear transfers $`T_1,T_2`$ and absolute forcing bounds $`b_1,b_2`$ are combined as

```math
(T_2 T_1,\ |T_2|b_1+b_2),
```

where the absolute value is entrywise. Repeated doubling computes prefix bounds. Three choices of segment boundaries give valid bounds and the componentwise minimum remains valid. Multiplying the resulting coordinate bounds by $`|H_i^{-1}|`$ gives a vector $`q_i`$ bounding $`|v_i|`$.

### Nonlinear estimates

For every loop and every ordered pair of neighboring loops the verifier establishes

```math
\begin{aligned}
\|g(p)\|_* &<\epsilon/2,\qquad \epsilon\|B\|_{*\to\infty}\lt r,\\
\|I-D_{\mathrm{own}}g(x)B\|_{*\to *} &<1/8,\\
\|D_{\mathrm{other}}g(x)B\|_{*\to *} &<1/5 .
\end{aligned}
```

The second line uses variables from the output loop only. Its boundary rows are exact. Each interior error is bounded by the maximum component of $`W|DF(x_i)-M_i|q_i`$. The third line uses a neighboring loop. Its rows involve $`S v_n`$ or $`U v_0`$ for that neighbor. The corresponding bounds use $`|SH_n^{-1}|`$ or $`|UH_0^{-1}|`$ applied to the coordinate bounds. These local tests cover every two-sided word.

All derivative estimates hold throughout the closed tube of radius $`r`$ about each center. For the base template the tested tube is enlarged to radius $`\max(r,2\cdot10^{-13})`$. The step, error, comparison of the two absolute values in each scale, acceptance or retry decision and caps are checked with strict margins. Thus the relevant branches are smooth. The parameters can also be varied in some open neighborhood without destroying the symbolic subsystem, by continuity of finitely many strict bounds with the frames and centers held fixed.

It follows that $`v\mapsto v-g(p+Bv)`$ sends the closed residual ball $`\|v\|_*\le\epsilon`$ into itself and has contraction factor below $`1/8+1/5`$. Its fixed point gives an orbit inside the stated tubes. There is only one orbit in the tubes, including the enlarged base tubes. Indeed the average derivative on the segment between any two solutions obeys the same estimates. Composed with $`B`$ it differs from identity by less than one in operator norm and is invertible by the Neumann series.

## Distinct walks and hyperbolicity

The corrected state at time zero is a continuous function of the two-sided walk. The current edge specifies the offset within its loop. Each finite iteration of the contraction from zero uses only finitely many neighboring loops, and convergence is uniform.

The script checks a marked position on each nonbase loop. Its radius-$`r`$ box is separated in at least one component from the box of every other position, including those on other loops. Here the last duplicate point is counted as the start of the next loop. All positions within the base loop are also distinguished from each other. Hence the full orbit identifies all occurrences and offsets of nonbase loops. The remaining times are filled with base loops. For an orbit with no marks, the separated base positions identify its phase.

It remains to show that a state determines its past. The controller need not be globally one-to-one. The script groups possible input boxes whenever their corresponding successor boxes intersect, taking connected components of this finite overlap graph. This includes the last edge of every loop, whose successor is enclosed by that loop's terminal box. On the convex hull of each input group it verifies a single smooth branch and

```math
\|I-P\,DF(x)\|_\infty<1
```

for a fixed dyadic matrix $`P`$ for that group. Integration along a segment proves injectivity there. The same test proves nonsingularity of every derivative along these orbits. Equal outputs thus have equal inputs, and iteration proves equality of the entire past. The continuous coding is now a bijection from a compact space to its image. Its inverse is continuous and advancing a single edge intertwines the maps. The graph is strongly connected with more than one choice at each return, so its two-sided walk space is a Cantor set and periodic walks are dense.

### Uniform splitting

The linearized equations along any corrected orbit have the same inverse estimates. Cut at a join and keep only the nonnegative loops. Replace the first incoming equation by $`S v_0=b_s`$ at the cut. This removes a neighboring term, so the same Neumann bound gives a unique bounded solution for each $`b_s`$ with zero interior forcing. These solutions exhaust the forward-bounded directions and form a two-dimensional space at the cut. Reversing the construction, keeping the negative loops and prescribing $`U v_0=b_u`$ at their final endpoint, gives one dimension of backward-bounded directions. Their intersection is zero by invertibility on the full sequence space.

The inverse is $`B\sum_{k\ge0}(I-Dg(x)B)^k`$, with the corresponding half-line operator on each side. Each successive power reaches at most one additional loop and decays geometrically in norm. The half-line solutions therefore decay exponentially away from the join. The bounds are uniform in update time because loop lengths are bounded. The spaces vary continuously by uniform convergence and continuous dependence of each finite term on nearby derivative matrices. Propagating between joins uses only bounded products of nonsingular derivatives and their inverses. This proves uniform hyperbolicity and the claimed saddle type.

## Why an attractor cannot contain these sets

Use the [missing-predecessor theorem](step-closures.md#why-deterministic-equality-fails). In Cases 883, 335 and 448 we use its original switch histories. For Case 381 we run that same proof with [a second history](../records/frontier-steps-switch-381.json), based on the 18-step loop. The switch is near $`(-0.823736,0.639080,3.233496)`$. The same proposal and ratio floors apply. The verifier reruns the switch certificate for each case.

The histories reaching the switch or a nearby terminal squared error $`1-\delta`$ have the same repeating center in the distant past. After a cyclic shift that center is within $`10^{-14}`$ of the new base template at every position. Each corrected historical state is within $`10^{-13}`$ of the old center. Thus all the distant base blocks lie inside the enlarged tube used above.

These histories approach the exact base periodic orbit in backward time. Otherwise translate by whole base blocks tending into the past and take a diagonal subsequence. Compactness and the strict, continuous branches give a bi-infinite solution in the enlarged all-base tubes staying away from the base orbit at the origin of the translated sequence. This contradicts uniqueness in those tubes.

Suppose a compact $`C`$ with $`F(C)=C`$ attracted uniformly from a neighborhood and contained that base orbit. Each history with small positive $`\delta`$ would then start inside that neighborhood at all sufficiently early times. The terminal trial is accepted. Its output must belong to $`C`$ by attraction from those arbitrarily early states. Compactness puts the limiting acceptance-side output at $`\delta=0`$ in $`C`$ as well. Yet this point has no deterministic predecessor in the compact core $`K`$. Every compact strictly invariant set in the punctured domain lies in $`K`$ by uniform absorption, a contradiction.

If even one point of $`\Lambda`$ were in the basin of $`C`$, compactness would give $`C\cap\Lambda\ne\varnothing`$. The attracting neighborhood would then contain a point of $`\Lambda`$ whose forward orbit visits every open subset of $`\Lambda`$ infinitely often. Such walks are dense because arbitrary finite words can be joined and repeated through the common vertex. Attraction would force $`\Lambda\subseteq C`$, including the base orbit. This proves the basin exclusion.

## Reproduction

Use Python 3.12 and python-flint 0.9.0. The polynomial floor checks in the earlier controller proof also use SymPy. Run from the repository root.

```sh
python research/closures/steps_runge_kutta.py
python research/frontier/steps_graph.py
```

The second command checks all four cases under both safety conventions. Select an individual case with `--case 381` and a single convention with `--safety decimal` or `--safety binary64`. The printed floating-point summaries are for inspection. All proof decisions use outward-rounded Arb enclosures or integers.
