# Distinct Sinkhorn limit sets from inputs with the same binary64 values

[Positive four-phase graphs](frontier-steps-positive.md) · [Sparse phase graph](frontier-steps-phase.md) · [Starting cells for adaptive RK](frontier-steps-rounding.md) · [Verifier](../research/frontier/steps_cells.py)

## Results

A single rounded starting triple is consistent with **every periodic orbit in the corresponding graph as a limit set**. It is also consistent with the entire graph image as a limit set. This holds for nine starting cells in three real Sinkhorn maps. The construction leaves the first coordinate of the start fixed and changes only the other two by at most $`2^{-87}`$ in max norm. In the two positive examples the changes are below $`2^{-137}`$.

For the positive maps these new orbits follow the [four separated phase regions](frontier-steps-positive.md#real-inputs-and-phase-regions) from time zero forever. For the sparse map **each one of the six marker starting cells** realizes the entire [polygon of warning and phase-change rates](frontier-steps-phase.md#rates-that-vary-continuously), including orbits with no limiting rate. The same holds for the sparse map started in the Case 987 cell.

The symbolic sets themselves are saddles. A larger compact neighborhood attractor with a basin containing even one of the corresponding starting cells would have to contain two-dimensional unstable sheets over a Cantor set. The last column gives a strict lower bound on its Hausdorff dimension.

| Map | Dimension bound in the fixed first-coordinate slice | Dimension bound for the graph image | Necessary dimension for a neighborhood attractor |
| --- | ---: | ---: | ---: |
| Positive, Case 150 | 0.0660 | 0.0819 | 2.0159 |
| Positive, Case 987 | 0.0630 | 0.0784 | 2.0154 |
| Sparse, row rate 2.0195 | 0.0447 | 0.0541 | 2.0094 |

All assertions concern **real arithmetic after choosing the input**. A binary64 rounding cell consists of real triples that round componentwise to the same stored triple. The new starts are strictly different from the centers. The results leave open the precise limit sets of the centers and the existence of a larger attracting set.

## Maps and starting cells

Use the [positive maps](step-closures.md#reduction-to-two-column-coordinates) with binary64 log kernels and rates lifted to exact dyadics, exponentials and marginals evaluated in real arithmetic. The sparse map has [exact integer kernel](frontier-steps-phase.md#one-exact-sparse-map) and rates $`4039/2000,19/10`$. Coordinates are $`(x,z,y)`$ in that order. The positive starts are the [archived triples](../results/sinkhorn-unequal-rates/selected-100m/3x2-rows0000.json). For the sparse map use the same Case 987 start and the six [marker starts](../research/sinkhorn-phase-slip-marker/marker.cpp) given below, with the displayed input literals rounded to binary64.

| Marker start | $`x`$ | $`z`$ | $`y`$ |
| ---: | ---: | ---: | ---: |
| 1 | 0.18 | −0.07 | 0.04 |
| 2 | −0.13 | 0.37 | −0.21 |
| 3 | 0.04 | 0.01 | 0.09 |
| 4 | −0.14 | −0.27 | 0.33 |
| 5 | 0.41 | −0.09 | −0.36 |
| 6 | 0.21 | 0.25 | 0.18 |

Write $`u_*`$ for each stored triple. The construction gives a Cantor set of real starts $`u`$ with

```math
2^{-D-1}\lt\|u-u_*\|_\infty\lt2^{-D}.
```

The first coordinate may be prescribed anywhere within $`2^{-k-170}`$ of its stored value. The same conclusions hold for every such prescription. All stored coordinates have absolute value above $`1/128`$, placing the nearest rounding boundary at least $`2^{-61}`$ away.

| Map and start | $`D`$ | $`k`$ | Forward centers $`i`$ | Splice position $`j`$ | Prefix updates |
| --- | ---: | ---: | ---: | ---: | ---: |
| Positive, Case 150 | 147 | 86 | 18,501 | 2,839 | 20,805 |
| Positive, Case 987 | 137 | 85 | 8,453 | 12 | 10,189 |
| Sparse, Case 987 | 96 | 42 | 5,190 | 8,411 | 10,364 |
| Sparse, marker 1 | 183 | 42 | 11,564 | 5,439 | 19,710 |
| Sparse, marker 2 | 124 | 42 | 8,466 | 7,271 | 14,780 |
| Sparse, marker 3 | 159 | 42 | 11,940 | 6,665 | 18,860 |
| Sparse, marker 4 | 157 | 55 | 11,760 | 1,787 | 14,141 |
| Sparse, marker 5 | 87 | 42 | 5,394 | 9,751 | 9,228 |
| Sparse, marker 6 | 105 | 42 | 7,018 | 8,995 | 11,608 |

## Prefixes reaching a common vertex

Use the two vertices A and B of the corresponding graph. The base path B has length 80, 76 or 278 in the three maps respectively. Every prefix ends at B. The [verifier](../research/frontier/steps_cells.py) reruns the graph tests and uses the resulting template centers as follows.

- After $`i`$ forward centers beginning at $`u_*`$, use the suffix beginning at position $`j`$ of a specified template, indexing from zero.
- For Case 150 use AB and append twenty B circuits. For positive Case 987 use B and append twenty-two B circuits.
- For sparse start 4 use AB and append six B circuits. Refine this prefix first. For the other six sparse cells use its suffix from $`j`$ after removing its last two B circuits. This is only an initial guess for the new boundary problem.

Include a terminal center in each prefix and use finite corrections to reduce the errors. All initial coordinates, interior updates and endpoint joins are checked again after correction.

### Uniform bounds for all graph futures

Apply the [weighted prefix equations](frontier-steps-rounding.md#scaled-prefix-equations) with the first projection $`S_0(x,z,y)=x`$ and the two terminal rows $`U_B`$ of the graph frame. Use

```math
w_t=2^{\max(0,\lfloor(i-t)k/i\rfloor)},\quad
W=2^{15},\quad R=2^{-46},\quad \epsilon=2^{-164}.
```

In deviations multiplied by $`w_t`$, the comparison inverse takes the residual ball of radius $`\epsilon`$ to a tube of radius below $`R`$. The weighted residuals at the centers are below $`\epsilon/25`$, including both endpoint projections at the first join. The initial-coordinate test includes the entire allowed prescription interval. The local derivative error is below $`1/8`$ and transfer to the next circuit below $`1/5`$. The verifier divides the initial response bound by $`w_0`$ to check both displacement inequalities.

Insert a sequence of B circuits after the prefix, keeping their original centers and interior weight. On the sparse map use successive residual radii $`2^{-164},2^{-163},\ldots,2^{-46}`$. On each positive map use powers of two from $`2^{-164}`$ through $`2^{-42}`$, inserting $`3/2`$ times the smaller radius between every adjacent pair. The ratios are thus at most two and $`3/2`$ respectively. The inserted centers join exactly and each weighted interior defect is below $`\epsilon/25`$. After these circuits any legal graph future beginning at B is allowed.

Normalize each block's residual by its own radius. As in the [matching proof](frontier-steps-rounding.md#matching-the-scales), interior and neighboring errors occur in separate rows. The sparse graph has transfer below $`1/5`$, so doubling the scales gives a contraction bound $`2/5`$ with center residual below $`1/2`$. In the positive graphs, B itself has transfer below 0.62, so the scaled transfer between B circuits is below 0.93. Other graph joins have equal scales, giving the original bound 0.94. With normalized center residual below 0.04 the positive correction maps also contract the unit ball into itself. The first prefix and final graph joins have equal radii on the two sides in every case.

The [one-sided coding argument](frontier-steps-rounding.md#reading-the-future-and-the-limit-set) now applies. Distinguished positions separate all nonbase paths, and at each vertex there is just one base path. Different futures from B give different initial states by determinism. The dependence on the prescribed first coordinate and the one-sided future is continuous. Along any chosen future the real orbit approaches the bi-infinite graph orbit with that future and any compatible past. Since the graph is strongly connected, a finite connecting path reaches any desired periodic word. Repeating it gives precisely that periodic orbit as the limit set. A future containing every finite word infinitely often gives the whole graph image.

### Phase and warning conclusions

In the positive cases the verifier checks the strict phase tests on all prefix tubes and the correct phase at the first join. All later states satisfy the same tests by the graph proof. In particular these examples include both periodic limit sets and transitive limit sets with the same phase sequence for all nonnegative time.

In the sparse cases the prefix and at least one full B circuit end before the 20,000-step warm-up finishes. From the end of the prefix all states lie in the same graph tubes used by the [classifier checks](frontier-steps-phase.md#from-finite-interval-tests-to-all-walks). The vote therefore aligns any thousand-sample window after warm-up. Once the first confident reading on each parity has occurred, the classifier uses the same previous states as on the graph. The finite initialization and edge conventions have no effect on limiting rates. The [realization of the full polygon](frontier-steps-phase.md#rates-that-vary-continuously) uses only the future after a finite connection and so holds in every one of these seven cells.

## Dimension estimates in both time directions

For each path $`a:i\to j`$ use the stacked frames $`T_i,T_j`$ at its ends. Let $`J_t`$ range over the interval derivative on the graph box at position $`t`$. If the path has length $`n`$, compute upper bounds at least two for

```math
\begin{aligned}
L_a^+ &\ \ge\ \|T_j J_{n-1}\cdots J_0 T_i^{-1}\|_\infty,\\
L_a^- &\ \ge\ \|T_i J_0^{-1}\cdots J_{n-1}^{-1} T_j^{-1}\|_\infty .
\end{aligned}
```

Arb verifies the inversions on the full derivative intervals. Two orbits sharing a path satisfy the difference recurrence with the derivative averaged on a line segment in each box. The averaged matrices belong to these intervals. Thus the two bounds control separation in both directions. The algorithm groups adjacent matrix products in a balanced tree and takes the best of four valid groupings.

For the future use the matrix with entry $`(i,j)`$ given by $`\sum_{a:i\to j}(L_a^+)^{-s}`$. For the past reverse the paths and use $`L_a^-`$. For a matrix with entries $`a,b,c,d`$ in row order, its larger eigenvalue is

```math
\tfrac12\left(a+d+\sqrt{(a-d)^2+4bc}\right).
```

The verifier checks that this eigenvalue exceeds one at the indicated exponents.

| Map | Future exponent $`s_+`$ | Past exponent $`s_-`$ |
| --- | ---: | ---: |
| Positive, Case 150 | 0.0660 | 0.0159 |
| Positive, Case 987 | 0.0630 | 0.0154 |
| Sparse | 0.0447 | 0.0094 |

In each direction there is an exponent $`d>s`$ where the larger eigenvalue equals one, by continuity and decay of every entry. Let $`v`$ be its positive right eigenvector. The probabilities $`L_a^{-d}v_j/v_i`$ on outgoing paths sum to one. The mass of a word is bounded by a fixed constant times the product of its $`L_a^{-d}`$ factors because the eigenvector ratios telescope.

As in the [single-vertex dimension proof](frontier-steps-rounding.md#a-dimension-bound-inside-one-cell), different next paths at a common vertex have uniformly separated possible states by compactness, determinism and the distinguished positions. For past paths use invertibility and the offset of a distinguished position from the end of its path. If it agrees on two histories, that position identifies the same path with the same end time. The resulting separation estimate and the shortest-prefix mass bound apply in both directions. For any small ball of radius $`r`$ the future mass is bounded by a constant times $`r^{d_+}`$, and the past mass by a constant times $`r^{d_-}`$.

This gives the stated starting-slice lower bounds after the fixed finite prefix and inserted circuits. Varying the prescribed first coordinate independently adds one to the lower bounds inside the three-dimensional cells. On the graph itself one can choose independent past and future at vertex B. A ball must satisfy both prefix restrictions. Multiplying the mass bounds gives Hausdorff dimension at least $`d_++d_-`$ there, strictly above the second numerical column of the results table.

## What any larger attractor would have to contain

Let $`\Lambda`$ denote the graph image. Suppose a compact set $`C`$ attracts uniformly from a neighborhood and its basin meets $`\Lambda`$, or meets any one of the constructed families of starts. By compactness the corresponding orbit has a limit point in $`C\cap\Lambda`$. The neighborhood then contains a point of $`\Lambda`$ with dense recurrent forward orbit, by strong connectivity and the conjugacy. Thus $`\Lambda\subseteq C`$.

Take any left-infinite graph past ending at B. Use the same comparison inverse on the negative half-line and replace the terminal condition by prescribing the two coordinates $`U_B u`$ at time zero. These can vary in a common closed square of radius one hundredth of the original graph residual radius, centered at the projection of the B base center. Indeed, matching each possible final path to the base gave a projected center defect below 0.04 in normalized units on the positive graphs and below 0.5 on the sparse graph. The new bound is below 0.05 or 0.51. Removing the neighbor from this row does not increase the contraction bound, which is at most 0.94 or 0.2 respectively using separate rows.

Consequently each past gives a continuous sheet parametrized by this square. Distinct pasts give disjoint sheets by invertibility and the path markers. Each sheet approaches $`\Lambda`$ backward by the finite-dependence argument for the correction. Each point of every sheet must therefore be in $`C`$, since its arbitrarily distant predecessors lie inside the attracting neighborhood. A small ball restricts the two prescribed linear coordinates to an area bounded by a constant times $`r^2`$. Independently its pasts have mass bounded by a constant times $`r^{d_-}`$. This proves $`\dim_H C\ge 2+d_-`$ and the final column of the results table.

In particular no single periodic sink can attract a full one of these cells. The bounds on a possible larger attractor are necessary conditions. They do not prove that it exists.

## Reproduction

From the repository root with Python 3.12 and python-flint 0.9.0 run

```sh
python research/frontier/steps_cells.py
```

Use `--case 150`, `--case 987` or `--case sparse` to run one map. The verifier reconstructs all initial paths from the existing graph data and the starting literals. No additional trajectory arrays are needed.
