# Infinite itineraries inside five archived rounding cells

**2026-12-12.** For the two [posterior spheres](frontier-projection-spheres.md) and three [torus maps](../results/shape_search_20261121/projection/README.md), changing just the first coordinate of the archived start can produce permanently regular orbits with prescribed infinite itineraries. The changed starts round back to the same point even in binary128. Allowing the two transverse coordinates to vary as well, each row gives a set of starts of **Hausdorff dimension strictly above two** has the entire indicated compact invariant set as its omega-limit set.

| Map | Distance from start below | Entry step | Separation at entry above | Return times | Entropy above | Least periods include |
| --- | ---: | ---: | ---: | --- | ---: | --- |
| Case 155 | $`2^{-154}`$ | 463 | 1.29 | 11, 89 | 0.01883 | Every integer from 980 |
| Case 251 · A | $`2^{-325}`$ | 308 | 0.08 | 1, 27 | 0.09060 | Every integer from 27 |
| Case 251 · B | $`2^{-268}`$ | 246 | 0.04 | 1, 23 | 0.10160 | Every integer from 23 |
| Case 251 · C | $`2^{-268}`$ | 253 | 0.027 | 1, 23 | 0.10160 | Every integer from 23 |
| Case 394727 | $`2^{-202}`$ | 992 | 0.16 | 22, 737 | 0.00352 | Every multiple of eleven from 1485 |
| Case 1291273 | $`2^{-815}`$ | 1279 | 0.54 | 7, 455 | 0.00675 | Every multiple of seven from 455 |
| Case 2189166 | $`2^{-167}`$ | 622 | 0.49 | 7, 294 | 0.00937 | Every multiple of seven from 294 |

Separation is Euclidean distance from the **exact archived orbit** at the indicated step. Entropy is measured in nats per update on the invariant set. The three sets in Case 251 are pairwise separated by more than 0.01 in max norm. In each case the tabulated sets are also separated by more than 0.01 from the earlier [expanding constructions](product-closures.md) and, for Case 155, both certified period-two sinks.

A compact set attracting all permanently regular starts in the indicated ball must contain the corresponding invariant set. Indeed every accumulation point of an orbit approaching a closed set belongs to it. In Case 251 the ball of radius $`2^{-268}`$ forces inclusion of **all three** sets. In Case 155 neither sink attracts the entire indicated ball. The results leave open whether the exact center of any ball belongs to a regular local attracting basin. The initial boxes stay a strictly positive distance from that center.

In Cases 394727 and 1291273 the very same binary128 rounding cells also contain [singular arcs](frontier-projection-starts.md). Thus those inputs admit sharply different outcomes even at this precision. For Case 1291273 the new comparison places a set of singular starts of dimension at least two **inside the smaller ball of radius** $`2^{-815}`$. They leave the regular domain by step 1042.

## Reproduction and maps

Run `python research/frontier/torus_starts.py` with Python 3.11 or later and `python-flint==0.9.0`. The [verifier](../research/frontier/torus_starts.py) reads the [signed dyadic offsets and two new graphs](../records/frontier-torus-starts.json), the [Case 394727 graph](../records/frontier-torus-starts-394727.json) and the [Case 1291273 graph](../records/frontier-torus-starts-1291273.json). It rechecks the [three existing graphs](../records/frontier-projection-spheres.json). Graph and separation tests use 220-bit Arb arithmetic. Entry and reference trajectories use 3000 bits for Cases 394727 and 1291273 and 1280 bits otherwise. The [sphere start](../results/soft-sphere/runs/soft-sphere-cohort01/protocol.json) and the shared torus start are the exact binary values from their respective packets. The first coordinate in each is between one quarter and one half. Its binary128 round-to-nearest cell has half-width $`2^{-115}`$.

Use the [sphere equations](frontier-projection-spheres.md#model-and-certificates) or the [torus equations](product-closures.md). In both families the posterior mean $`m`$ gives the reflected vector $`V=2m(x)-x`$ and the update

```math
F(x)=\beta(x+P(V))+(1-2\beta)m(x).
```

The sphere projection normalizes the vector. Case 394727 uses one torus. Case 1291273 selects the closer of two linked tori, with a strict distance comparison throughout. Case 2189166 blends the two nearest-surface projections with weights proportional to the exponentials of the negative squared projection distances divided by the recorded mixing temperature. Every interval evaluation checks regularity, including both torus projections even if the weight of one is tiny.

## Returning graphs

Each vertex has a chart $`x_i+B_i[-1,1]^3`$. Two loops of lengths $`s,L`$ share their first vertex 0. The short loop follows indices 1 through $`s-1`$ and the long loop indices $`s`$ through $`s+L-2`$, both returning to 0. The empty list gives a self-loop. On each edge from $`i`$ to $`j`$ set

```math
H(v)=B_j^{-1}\big(F(x_i+B_iv)-x_j\big),\qquad
R(v)=H(v)-d v_1 e_1.
```

Here $`d`$ is the midpoint of the enclosure for the first diagonal derivative. The code bounds each row by

```math
b_a=|R_a(0)|+\sum_{k=1}^3\sup_{[-1,1]^3}|\partial_k R_a|,
\qquad 1+b_1<|d|,\quad b_2,b_3<1.
```

For a fixed path of vertices, write $`v,w`$ for coordinates at successive times. Update $`v_1`$ by $`(w_1-R_1(v))/d`$ and $`w_2,w_3`$ by $`H_2(v),H_3(v)`$. These simultaneous replacements preserve the sequence cube and contract its supremum metric. Finitely many strict tests give a common factor below one. Every two-sided path therefore has a unique realized orbit. Its time-zero states form a compact invariant set by diagonal subsequence extraction in the finitely many closed boxes. Every graph vertex and phase is included.

A marked vertex visited once per long loop is separated in max norm by more than 0.02 from all other vertices of that graph. Two words of equal duration with different first differing loops have different marker visits before that duration. The recurrence for word counts gives entropy at least the positive root of $`e^{-sh}+e^{-Lh}=1`$, as in the [return argument](product-closures.md). The verifier checks the strict comparisons at the listed rates.

The short loop alone gives least period $`s`$ since its distinct vertices are separated by more than 0.1. One long loop followed by any number of short loops gives a least period equal to the word duration because exactly one marker occurs. For Case 394727 divide both lengths by eleven. Every odd integer from 67 is $`67+2a`$ with $`a\ge0`$. Every even integer from 136 is $`2\cdot67+2a`$ with $`a\ge1`$, so two consecutive long loops followed by the short loops give a unique longer gap between markers. Multiplying back by eleven gives all the claimed multiples.

For Case 155, let $`n\ge980`$. Choose $`1\le b\le11`$ with $`89b\equiv n\pmod{11}`$. Then $`a=(n-89b)/11`$ is a positive integer. Follow $`b`$ consecutive long loops and $`a`$ consecutive short loops, repeating the word. One inter-marker interval per word is longer than 89. Its unique occurrence forces least period $`n`$, including the single-marker case.

## Verified entry from parallel segments

Let $`p`$ be the recorded start. Each certificate proposes an offset $`t`$ and a signed scale $`r`$ with common denominator $`2^{1400}`$ in Cases 394727 and 1291273, and $`2^{550}`$ otherwise. Allow a transverse offset $`y=(0,y_2,y_3)`$ with $`|y_i|\le2^{-2850}`$ in those first two cases and $`|y_i|\le2^{-1180}`$ otherwise. For $`|u|\le1`$ put

```math
z_0(u)=p+y+(t+ru)e_1,\qquad z_{j+1}(u)=F(z_j(u)).
```

For the listed bit count $`b`$ the verifier checks $`2^{-b-1}<|t|-|r|`$ and $`|t|+|r|+\|y\|_2<2^{-b}`$. At the entry step $`N`$ it bounds the function $`G(u)=B_0^{-1}(z_N(u)-x_0)`$ by

```math
\|G(0)\|_2<0.15,\qquad
\sup_{|u|\le1}\|G'(u)-2e_1\|_2<0.15.
```

These inequalities give the same contraction test for the first edge, now with just one incoming variable $`u`$ and $`d=2`$. Hence **every one-sided sequence of loop choices** is realized on every such segment. All its iterates exist. Comparing the archived orbit enclosure at step $`N`$ with the entire vertex-0 box proves the separation column.

To reproduce the derivative bounds, enclose $`z_j(0)`$ by a centered mean-value evaluation and $`z_j'(u)`$ by a vector enclosure $`D`$. The mean-value theorem bounds the full curve by $`z_j(0)+[-1,1]D`$. Evaluate $`DF`$ there to get $`J`$, with midpoint matrix $`P`$. Keep the derivative in the form

```math
D\subseteq v+\sum_\ell M_\ell[-1,1]^3.
```

Propagate $`v`$ and each $`M_\ell`$ by $`P`$. Add one diagonal generator enclosing $`(J-P)D`$. After 28 generators replace their sum by a containing coordinate box. This retains cancellations in the transported errors without assuming independence of the errors at different times.

## A closer obstruction in Case 1291273

At step 1042, counting the initial state as step zero, the verifier checks strict selection of the first torus on every trajectory from $`p+y`$ and of the second torus on every trajectory from $`p+y+t e_1`$. Both transverse squares stay regular through this test. Each joining segment lies in the ball of radius $`2^{-815}`$ by convexity. If its entire orbit family stayed regular up to and including that choice, the branch at step 1042 would be a continuous function from a connected interval into a discrete pair. Its two endpoint values contradict this. Thus each segment contains a start reaching the excluded set at or before that step. The projection of all these singular starts onto the last two coordinates covers a square of positive area. A coordinate projection is Lipschitz, proving Hausdorff dimension at least two. This argument allows earlier failures on the segment and does not specify which singularity is reached first.

## Size of the set of starts

Fix any infinite loop sequence. Its realizing starts form a smooth two-dimensional graph over the transverse square. Indeed the sequence contraction depends smoothly on $`y`$ in the supremum norm. The operations use finitely many smooth maps on compact boxes with regular neighborhoods. Uniform Taylor bounds on these boxes give differentiability to every order on bounded sequences near the solution. The derivative in the sequence variables has norm strictly below one, so the identity minus this derivative is invertible by the geometric series. The implicit function theorem now gives smooth dependence of the initial $`u`$ on $`y`$, including local extensions at the boundary. In particular every periodic word gives a sheet of starts converging to its periodic orbit. Every subsequential limit at a given phase realizes the same two-sided periodic itinerary and hence is the unique state at that phase.

Give the two loop choices independent equal probabilities and choose $`y`$ independently with uniform area distribution on its square. The realized start depends continuously on the transverse coordinates and future choices by compactness, diagonal extraction and uniqueness of the one-sided solution. Distinct choices give different starts because the marker is detected by the physical state. Almost surely every finite loop word occurs infinitely often. For each fixed word this follows by testing disjoint blocks, then taking a countable intersection. Shifting to longer and longer matches and taking compact limits realizes every two-sided orbit as a limit along that forward trajectory, with all phases. Conversely any accumulation point has a two-sided itinerary by the same extraction. Thus almost every start under this pushed-forward probability has exactly the full graph as its omega-limit set.

The verifier bounds the Euclidean derivative norm by 128 on every graph box enlarged by $`10^{-8}`$ in each coordinate. Two graph-following states less than $`10^{-8}`$ apart therefore separate by a factor at most 128 at the next step. Let $`C\ge1`$ bound the Lipschitz constant of the finite entry map on the full initial box. Two starts less than $`10^{-8}/(C\,128^{nL})`$ apart must agree in the first $`n`$ loop choices. A first difference would separate their marker visits by more than 0.02 within $`nL`$ steps. Thus a ball of diameter $`d<10^{-8}/(C\,128^{nL})`$ has probability at most $`K d^2 2^{-n}`$ for a fixed $`K`$. Its projection onto the transverse square has area at most $`d^2`$ and its loop choices share a prefix of probability $`2^{-n}`$. Taking the largest such integer $`n`$ for each small $`d`$ and summing over ball covers of any full-probability subset gives

```math
\dim_{\mathrm H}\{x:\omega(x)\text{ is the whole graph}\}
\ \ge\ 2+\frac{\log 2}{L\log 128}=2+\frac{1}{7L}.
```

Restricting to $`y=0`$ gives the lower bound $`1/(7L)`$ on the original line by the same argument. Neither estimate implies positive three-dimensional Lebesgue measure.


## Consequences for attraction

None of the tabulated graphs itself attracts a regular neighborhood uniformly. For any integer $`m`$ the marker histories partition a graph into more than $`m`$ disjoint nonempty compact classes using a sufficiently long finite time window. Indeed every choice of the first $`n`$ loops is distinguished by time $`nL`$, and the positive marker gap makes each finite history class closed. If the graph attracted a neighborhood, cover it by finitely many closed connected balls in that neighborhood, say $`m`$ balls. All sufficiently late images lie in a union of disjoint neighborhoods of the classes. Each ball image is connected, yet the images together must cover the invariant graph. This contradicts the number of classes.

For Cases 155 and 251 there is an additional constraint on any proposed regular attracting set whose basin contains the indicated closed ball. **One connected component must contain the entire tabulated set in Case 155 or all three tabulated sets in Case 251.** Here use the radius $`2^{-268}`$ in Case 251.

Indeed the closed ball is attracted uniformly by compactness, since each point has a neighborhood entering the uniformly attracted neighborhood in finite time. Its late images are connected and lie in a fixed compact set. Take a subsequential Hausdorff limit. The limit is connected and lies in the proposed attracting set. Every tabulated graph point lies in this same limit. To see this, fix a finite window of its two-sided path and extend the window backwards to a visit to vertex 0. For every sufficiently late prescribed observation time, one can pad the time after entry and before this visit by whole loops. The two lengths are coprime in both sphere cases, so all sufficiently large integers are available. The entry theorem realizes each resulting future. Increasing the window approximates the chosen graph point arbitrarily well by uniqueness of the two-sided solution and compactness. This holds for every graph and every sufficiently late observation time at each fixed tolerance, proving the claim.
