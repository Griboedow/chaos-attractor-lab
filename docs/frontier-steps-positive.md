# Four cyclic classes in two positive Sinkhorn maps

[Original study](sinkhorn-unequal-rates.md) · [Real map](step-closures.md#reduction-to-two-column-coordinates) · [Archive](../results/sinkhorn-unequal-rates/selected-100m/3x2-rows0000.json) · [Graph verifier](../research/frontier/steps_positive.py) · [Finite trajectory verifier](../research/frontier/steps_trace.py)

## Results

In both positive 3 × 2 examples there is a **transitive hyperbolic Cantor set with four cyclic classes**. One update takes each class to the next. The fourth iterate is mixing on each class. Two different periodic saddles in the same set are connected in both directions. The table gives strict entropy bounds per update and the beginning of the unbroken sequence of least periods divisible by four in this set.

| Case and certificate | Row and column rates | Linked periods | Entropy interval | All multiples of four from |
| --- | --- | --- | --- | ---: |
| [Case 150](../records/frontier-steps-positive-150.json) | 2.1, 1.8 | 40 and 80 | (0.00094576, 0.00094577) | 33,736 |
| [Case 987](../records/frontier-steps-positive-987.json) | 2.02, 1.9 | 40 and 76 | (0.00182846, 0.00182847) | 4,076 |

The same four phase regions contain the first **8,192 updates from each archived start**, in the same cyclic order. Both real trajectories pass close to both certified saddles. Every overlapping window of length 2,048 in each sample has two singular values greater than one. At length 1,024 this fails in 1,101 windows for Case 150 and three windows for Case 987.

The Cantor sets have two unstable directions and cannot attract a neighborhood. The finite observations do not imply that either start belongs to its Cantor set. Attraction to a larger set and the asymptotic behavior of the archived starts remain unresolved.

## Real inputs and phase regions

Use the [anchored log-ratio coordinates](step-closures.md#reduction-to-two-column-coordinates) $`(x,z,y)`$. Take the [archived](../results/sinkhorn-unequal-rates/selected-100m/3x2-rows0000.json) binary64 log kernels, rates and starting states as exact dyadic rationals and form the kernel exponentials and marginals in real arithmetic. The rates above are their short decimal representations. Write $`F`$ for one full update and $`a=\omega_x-1`$, $`b=\omega_y-1`$. The two successive triangular updates give a diffeomorphism with $`\det DF=-a^2b`$.

Use the following phase regions with $`\gamma=1/10`$ in Case 150 and $`\gamma=1/100`$ in Case 987.

| Phase | Column test | Row test |
| ---: | --- | --- |
| 0 | $`y\lt-\gamma`$ | $`x\lt-1/4-\gamma`$ |
| 1 | $`y>\gamma`$ | $`z>-1/4+\gamma`$ |
| 2 | $`y>\gamma`$ | $`z\lt-1/4-\gamma`$ |
| 3 | $`y\lt-\gamma`$ | $`x>-1/4+\gamma`$ |

Distinct regions are separated by at least $`2\gamma`$ in max norm. The cyclic order $`0,1,2,3,0`$ is proved on specific orbits below. The unbounded regions themselves are not claimed to be trapping regions.

## From a graph to exact orbits

Use two vertices, A and B. A single letter names a circuit of the corresponding known saddle. A double letter names an additional path from its first vertex to its second. Each path is subdivided into unit edges with private intermediate vertices.

| Case | A | AA | B | BB | AB | BA | Phases at A and B |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | --- |
| Case 150 | 40 | 3,748 | 80 | 4,640 | 3,543 | 4,497 | 2 and 1 |
| Case 987 | 40 | 1,640 | 76 | 1,788 | 1,776 | 1,652 | 0 and 0 |

All lengths count full scaling updates. In Case 150 a single AB passage changes the phase by three and BA changes it by one. A closed trip through both vertices takes a multiple of four updates in both cases.

### Validated path matching

The [verifier](../research/frontier/steps_positive.py) reruns the [interval Newton certificates](step-closures.md#higher-returns) for the two base orbits. It cyclically shifts the resulting templates by 10 and 68 positions in Case 150 and by 4 and 30 positions in Case 987. It appends circuits of these bases to either side of the stored numerical connections and refines the centers.

| Case | Extra circuits before departure from A or B | Extra circuits after arrival at A or B | Distinguished positions on AA, AB, BA, BB |
| --- | --- | --- | --- |
| Case 150 | 70 or 47 | 11 or 6 | 3,196, 2,848, 3,847, 3,968 |
| Case 987 | 30 or 15 | 6 or 3 | 1,298, 1,338, 1,277, 1,277 |

Apply the [finite inverse construction](frontier-steps-graphs.md#an-orbit-for-every-walk) with the [two-vertex boundary equations](frontier-steps-phase.md#verification-of-the-conjugacy). For a path from $`i`$ to $`j`$, prescribe one coordinate $`S_i`$ at the start and two coordinates $`U_j`$ at the end. Adjacent paths read the remaining two projections $`U_i`$ and $`S_j`$. The stacked frames are invertible. The residual $`g`$ records these projected endpoint differences and all one-step errors. In its supremum norm $`\|\cdot\|_*`$ the latter errors receive weight $`2^{15}`$.

Write $`P`$ for the direct sum of the comparison inverses, $`p`$ for the template centers, $`\epsilon=2^{-42}`$ and $`r=2^{-34}`$. For every compatible match the checks prove

```math
\begin{aligned}
\|g(p)\|_* &\lt\epsilon/25,\qquad
\epsilon\|P\|_{*\to\infty}\lt r,\\
\|I-D_{\mathrm{own}}g(x)P\|_{*\to *}&\lt 1/100,\\
\|D_{\mathrm{other}}g(x)P\|_{*\to *}&\lt 94/100
\end{aligned}
```

throughout the closed tubes of radius $`r`$. The map $`v\mapsto v-g(p+Pv)`$ contracts with factor below 0.95 and sends the residual ball of radius $`\epsilon`$ inside the ball of radius $`0.99\epsilon`$. This gives an exact orbit for every two-sided walk. The same derivative bounds averaged on a line segment imply uniqueness in the tubes. In particular the previously certified base orbits are the coded all-base walks. Uniform convergence of the local corrections gives continuous dependence on the walk.

All phase tests hold on the entire tubes. Positions are indexed from zero. The base boxes are pairwise disjoint within and between the two bases. Each distinguished center in the table has distance above 0.01 from every other position of every template, counting shared endpoints once. Thus all double-letter paths can be read from a two-sided orbit and the base boxes determine the remaining symbols. Invertibility of $`F`$ recovers the past from the present. The coding is a conjugacy by compactness.

The [half-line argument](frontier-steps-graphs.md#uniform-splitting) gives one stable and two unstable directions. One AB between infinite runs of A and B gives a heteroclinic orbit. A single BA gives a reverse connection. Single AA and BB excursions between repetitions of their respective bases give homoclinic orbits. Every finite word has branching extensions, so this compact shift has no isolated points. It is totally disconnected and cannot contain any nontrivial local unstable disk. The [backward-orbit criterion](step-closures.md#why-these-particular-sets-do-not-attract) excludes neighborhood attraction.

### Periods, entropy and mixing

Let $`u,v,w,s`$ be the lengths of A, AA, B, BB in order, and $`l,m`$ those of AB and BA. Put $`e=l+m`$. The [two-vertex counting argument](frontier-steps-phase.md#entropy-and-periods) applies verbatim. The verifier brackets the first positive root in $`t=e^{-h}`$ of

```math
(1-t^u-t^v)(1-t^w-t^s)-t^e=0
```

with both factors positive. This gives the entropy interval in the results table. Write $`[L]`$ for all sums with repetition from a list $`L`$, including zero. The exact least periods on this set are

```math
\begin{aligned}
&\{u,v,w,s,e\}\cup (u+v+[u,v])\cup(w+s+[w,s])\\
&\qquad{}\cup\bigcup_{j\in\{u,v,w,s\}}\bigl(e+j+[u,v,w,s,e]\bigr).
\end{aligned}
```

The last union arises from traversing both bridges at least once with at least one local loop. Putting every local loop in the first round trip and leaving all further trips empty gives a primitive word. The verifier computes the sums recursively. The last missing multiples of four are 33,732 and 4,072. In the last union, ten consecutive multiples of four occur starting at 41,736 and 4,076 respectively. Adding $`u=40`$ covers every later multiple.

These latter closed walks can all start at A. The graph is strongly connected. Any two specified words of the same initial phase can be joined through A, inserting arbitrarily long returns to A of every sufficiently large length divisible by four. Thus $`F^4`$ is mixing on each phase class. Different classes are separated by the strict coordinate tests, so these are precisely four cyclic classes.

## The archived starts

The initial phases are 0 and 3 in Cases 150 and 987. The [second verifier](../research/frontier/steps_trace.py) encloses every exact state from time zero through time 8,192 and tests its phase. The following close passes use max norm and the cyclic shifts above. The comparison is with the certified periodic points.

| Case | Time | Periodic point | Strict upper bound on distance |
| --- | ---: | --- | ---: |
| Case 150 | 5,013 | A at position 3 | 1/1,000 |
| Case 150 | 4,817 | B at position 24 | 1/1,000 |
| Case 987 | 685 | A at position 0 | 1/300 |
| Case 987 | 303 | B at position 50 | 1/300 |

For a window of $`d`$ updates starting at time $`i`$, use the ordered singular values $`\sigma_1\ge\sigma_2\ge\sigma_3`$ of $`DF^d(F^i(x_0))`$ in Euclidean coordinates. On the full window the three log rates $`(\log\sigma_j)/8192`$ lie strictly between the entries below and those entries plus $`10^{-8}`$.

| Case | First | Second | Third |
| --- | ---: | ---: | ---: |
| Case 150 | 0.00990403 | 0.00356668 | −0.04599392 |
| Case 987 | 0.02093706 | 0.01057486 | −0.09726720 |

The next table counts windows with $`\sigma_1>1>\sigma_2`$. Every other window in the indicated ranges has $`\sigma_2>1>\sigma_3`$. Each row includes **every** integer starting index $`0\le i\le8192-d`$.

| Length | Total windows | Case 150 | Case 987 |
| ---: | ---: | ---: | ---: |
| 256 | 7,937 | 1,854 | 603 |
| 512 | 7,681 | 1,568 | 238 |
| 1,024 | 7,169 | 1,101 | 3 |
| 2,048 | 6,145 | 0 | 0 |
| 4,096 | 4,097 | 0 | 0 |
| 8,192 | 1 | 0 | 0 |

### Moving frames for rigorous propagation

Take a dyadic center $`p_i`$ and invertible dyadic frame $`N_i`$ with $`F^i(x_0)=p_i+N_i v_i`$, $`|v_i|\le r_i`$ componentwise. Start with the exact point, the identity and zero radius. Choose $`p_{i+1}`$ by rounding $`F(p_i)`$ and $`N_{i+1}`$ by approximate orthogonalization of $`DF(p_i)N_i`$. Only invertibility is used and all inversions are enclosed. Let $`J_i`$ enclose the derivative on the max-norm ball of radius $`\||N_i|r_i\|_\infty`$ about $`p_i`$. The mean value formula gives the recurrence

```math
\begin{aligned}
M_i &= N_{i+1}^{-1}J_i N_i,\\
r_{i+1} &= |M_i|r_i+
\big|N_{i+1}^{-1}(F(p_i)-p_{i+1})\big|,
\end{aligned}
```

taking outward upper endpoints in the second line. Each original-coordinate enclosing radius stays below $`2^{-460}`$. The derivative for a window belongs to

```math
T=N_{i+d}M_{i+d-1}\cdots M_i N_i^{-1}.
```

The verifier doubles window lengths by multiplying adjacent products in the moving frames.

### Counting expansions without computing approximate eigenvectors

Put $`x_j=\sigma_j^2`$. Compute $`B=\sum x_j`$ by summing squared entries of $`T`$, $`C=\sum_{i\lt j}x_i x_j`$ by summing squared two-row minors, and $`D=x_1 x_2 x_3=(a^2b)^{2d}`$ by the constant determinant. The second identity follows by Cauchy–Binet applied to the principal minors of $`T^\top T`$.

Since $`0\lt D\lt1`$, a negative $`1-B+C-D=\prod_j(1-x_j)`$ proves exactly one expansion. A positive sign together with $`B>3`$ proves exactly two. Each comparison is strict in interval arithmetic.

For the full-window rates, $`x_2,x_3\le\sqrt C`$ and $`x_1 x_2\ge C/3`$ give $`x_3\le3D/C`$. Hence

```math
B-2\sqrt C\le x_1\le B,\qquad
C-6BD/C\le x_1x_2\le C .
```

Both lower bounds are positive on the full windows. Division bounds $`x_2`$ and $`x_3`$, and interval logarithms give the table. These are finite Euclidean singular growth rates. The infinite symbolic dynamics above was established separately.

## Reproduction

From the repository root with Python 3.12 and python-flint 0.9.0 run

```sh
python research/frontier/steps_positive.py
python research/frontier/steps_trace.py
```

The graph proof uses the short-cycle certificates and the two numerical path records. The finite propagation proof uses only the archive and the short-cycle certificates. Both scripts check all reported inequalities in Arb or integer arithmetic.
