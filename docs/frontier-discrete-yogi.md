# Hyperbolic saddles as limit sets from five sign-Yogi starting cells

[Attraction audit](attraction-audit.md#yogi) · [Archived inputs](../records/portrait-equations.json) · [Switching obstruction](optimizer-closures.md#switching-obstruction) · [Verifier](../research/frontier/discrete_yogi.py)

## Results

For each of the five sign-Yogi portraits, there are real initial states **within $`2^{-159}`$ of the archived start in max norm** whose orbits lie outside the basin of **every** compact neighborhood attractor. They realize every future on a certified hyperbolic Cantor set after a finite approach. All three coordinates still round to the same binary64 values as the archived ones.

Cases 4214 and 125 have **two uniformly expanding directions** on their respective Cantor sets. The starts realizing their futures also have two expanding directions, with a lower bound on growth valid over arbitrarily long times. For Case 670 a certified backward orbit from a switch to a saddle excludes attraction even though the earlier obstruction applies to only part of its switch surface.

| Case and certificate | Unstable dimension | Loop lengths $`n_A,n_B`$ | Entropy exceeds | Dimension of excluded starts exceeds | Approach length |
| --- | ---: | --- | ---: | ---: | ---: |
| [Case 44](../records/frontier-discrete-44.json) | 1 | 4, 354 | 0.00933872 | 2.0154 | 1,607 |
| [Case 7590](../records/frontier-discrete-7590.json) | 1 | 11, 1,085 | 0.00312281 | 2.0058 | 2,227 |
| [Case 4214](../records/frontier-discrete-4214.json) | 2 | 57, 3,660 | 0.00083761 | 1.0089 | 11,721 |
| [Case 125](../records/frontier-discrete-125.json) | 2 | 38, 1,208 | 0.00211867 | 1.0162 | 3,574 |
| [Case 670](../records/frontier-discrete-670.json) | 1 | 48, 9,456 | 0.00041514 | 2.0220 | 22,964 |

Entropy is in natural units per update and is less than the listed bound plus $`10^{-8}`$. Dimension means Hausdorff dimension. Every row admits a continuum of pairwise disjoint limit sets with entropy above the listed bound. The [earlier larger bounds in Cases 44 and 7590](frontier-optimizer-switch.md) apply to different sets of starts.

These results exclude a basin covering any one of the five entire starting cells. The asymptotic behavior of each **individual exact start** remains open. The estimates do not identify the limit set of a plotted orbit.

## Equation and conventions

Use the normalized autonomous recurrence from the [geometry study](yogi-geometry.md) and [parameter plane](yogi-parameter-plane.md). Write $`F(x,m,v)=(X,M,V)`$ with

```math
\begin{aligned}
\sigma&=v-x^2, & M&=bm+(1-b)x,\\
V&=v-(1-c)x^2\mathrm{sgn}(\sigma),&
X&=x-\frac{M}{\sqrt V+e}.
\end{aligned}
```

Use $`\mathrm{sgn}(0)=0`$. Use the exact dyadic values of the portrait parameters and starts, with real arithmetic thereafter. The proof also covers independent perturbations of each of $`b,c,e`$ of absolute value at most $`2^{-224}`$. A compact neighborhood attractor $`K`$ satisfies $`F(K)=K`$ and attracts a neighborhood uniformly. Basin membership means convergence in distance to $`K`$.

## A graph with two loops

Take a common vertex and two loops A and B of the tabulated lengths, each with its own intermediate vertices. Advancement by one edge on the bi-infinite walks is conjugate to $`F`$ on a compact set $`\Lambda`$. Here and below $`u`$ denotes the tabulated unstable dimension and $`s=3-u`$.

The proof uses the [finite inverse for matching paths](frontier-steps-graphs.md#a-finite-inverse-for-each-loop). For each loop the record specifies a periodic template or an excursion assembled with copies of that periodic template. The stored frame $`T`$ has $`s`$ initial rows $`S`$ and $`u`$ final rows $`U`$. Their stack is invertible. Let $`p`$ denote the centers after numerical refinement. Endpoint copies are retained separately. For a path of length $`n`$, the residual $`g`$ for triples $`z_j`$ consists of

```math
S(z_0-z_{\mathrm{prev},n_{\mathrm{prev}}}),\qquad
U(z_n-z_{\mathrm{next},0}),\qquad
z_{j+1}-F(z_j)\quad(0\le j\lt n).
```

Use max norms and multiply every step residual by $`W=2^{23}`$ before taking the maximum. Let $`P`$ be the direct sum of the comparison inverses from the linked construction. Each takes stable data at the left, unstable data at the right and forcing at each update. It computes the first coordinates forward and the remaining coordinates backward. These are comparison coordinates. The proof requires no exact numerical eigenvectors.

Throughout max-norm tubes of radius $`r=2^{-69}`$ about the centers, with $`\epsilon=2^{-96}`$, the verifier checks strict switch decisions, positive memories and

```math
\begin{aligned}
\|g(p)\|_* &\lt \epsilon/32, & \epsilon\|P\|_{*\to\infty}&\lt r,\\
\|I-D_{\mathrm{own}}g(z)P\|_{*\to *} &\lt 1/100, &
\|D_{\mathrm{other}}g(z)P\|_{*\to *} &\lt
\begin{cases}
3/5 & \text{from A},\\
10^{-4} & \text{from B}.
\end{cases}
\end{aligned}
```

The last estimate concerns the **source** of each neighboring contribution. Each boundary row reads one neighbor. On A the verifier bounds each endpoint projection by composing the exact comparison transfers before taking norms. For example, in the forward recurrence $`y_{i+1}=A_i y_i+S_{i+1}f_{i+1}`$, an endpoint reading $`Qy_n`$ contributes at most

```math
\|QA_{n-1}\cdots A_0\|+
W^{-1}\sum_{j=0}^{n-1}
\|QA_{n-1}\cdots A_{j+1}S_{j+1}\|
```

for unit residual norm. Add the direct contribution of the prescribed right endpoint. The reversed recurrence gives the other bound. On long paths the verifier uses the componentwise bounds of the linked proof.

Consequently $`v\mapsto v-g(p+Pv)`$ contracts the closed residual ball of radius $`\epsilon`$ into itself. Its fixed point specifies an orbit. Any two solutions to the same walk inside the tubes coincide by the same derivative estimates averaged on their joining segment. Each finite correction depends on finitely many loops, so uniform convergence gives continuous coding.

The distinguished position in B is separated from every other position. All positions within A are mutually separated. Markers use zero-based offsets. The sign counts refer to $`\sigma>0`$.

| Case | Marker in B | Positive signs in A | Positive signs in B |
| --- | ---: | ---: | ---: |
| Case 44 | 175 | 3 | 259 |
| Case 7590 | 241 | 8 | 800 |
| Case 4214 | 2,981 | 37 | 2,375 |
| Case 125 | 795 | 24 | 764 |
| Case 670 | 4,736 | 34 | 6,697 |

Thus the full orbit determines the walk. The [input grouping test](frontier-steps-graphs.md#distinct-walks-and-hyperbolicity) checks a single smooth branch and an invertible interval derivative on the hull of all inputs grouped by overlapping successor boxes. Equal outputs then force equal inputs. This recovers the past from the present and proves the conjugacy. The entropy is the unique positive root of $`e^{-hn_A}+e^{-hn_B}=1`$ by [counting concatenations](frontier-steps-graphs.md#entropy-and-least-periods). The verifier brackets the root.

## Uniform expansion and contraction

The [half-line inverse argument](frontier-steps-graphs.md#uniform-splitting) gives $`s`$ forward-bounded directions and $`u`$ backward-bounded directions. Their intersection is zero by invertibility on the full line. A uniform exponential estimate holds with rate

```math
\gamma=9/n_B.
```

Indeed $`n_B\ge18n_A`$. On the forward half-line weight each block by the exponential of $`\gamma`$ times the elapsed time to its start. The transfer from a preceding block now costs at most $`(3/5)e^{1/2}\lt1`$ from A or $`10^{-4}e^9\lt1`$ from B. Contributions from later blocks only decrease. The interior rows still have norm below $`1/100`$ after subtraction from identity. In reverse, give block $`i`$ ending at $`t_{i+1}`$ the weight $`\exp(\gamma(T-t_{i+1}))`$ for terminal time $`T`$. The transfer from the next block then costs its own exponential length factor, giving the reversed estimate. The inverse series thus gives decay at rate $`\gamma`$ away from a prescribed boundary. The spaces vary continuously by uniform convergence of the inverse series. Loop lengths are bounded and all intermediate derivative matrices have bounded inverses.

## Exclusion from every compact attracting basin

If a point of $`\Lambda`$ approached $`K`$, compactness would give $`K\cap\Lambda\ne\varnothing`$. The attracted neighborhood would contain a point of $`\Lambda`$ visiting every open subset of $`\Lambda`$ infinitely often. Such walks are dense by concatenation. This forces $`\Lambda\subseteq K`$.

For all rows except Case 670, $`c\lt1/2`$. The [switching obstruction](optimizer-closures.md#switching-obstruction) forces the signs of every regular attracted orbit to become periodic. The dense walk has arbitrarily late, arbitrarily long runs of either loop. Their proportions of positive signs differ, which rules out eventual periodicity.

### A terminal contact in Case 670

Append one path of length 5,192 to a left-infinite sequence of A loops. Replace the final $`U`$ equation by $`v_n-x_n^2=\delta`$ for $`0\le\delta\le\epsilon/32`$. Use the row $`(-2x_n,0,1)`$ at the terminal center for its linearization. At $`\delta=0`$ the terminal residual is below $`\epsilon/32`$. Its additional derivative error on the tube is bounded by $`2r\|P_n\|_{*\to\infty}\lt1/100`$, where $`P_n`$ reads the endpoint of the comparison solution. The incoming residual, step and gain tests still hold. Thus for every such $`\delta`$ a backward history exists, with terminal $`x,m`$ both negative. The histories approach the exact A orbit in backward time, since finite corrections far to the left agree with those of the all-A walk.

If $`\Lambda\subseteq K`$, those histories start in the attracted neighborhood arbitrarily far back. Uniform attraction puts their terminals and the next images in $`K`$. Take a convergent subsequence for $`\delta\downarrow0`$ through positive values. The limiting image has $`V=c x^2`$ at a contact $`v=x^2`$, $`xm>0`$. Any predecessor has the same $`x=X+M/(\sqrt V+e)`$ and $`m=(M-(1-b)x)/b`$. Only the lower branch could realize that image, using $`v_*=(2c-1)x^2`$. Its own predecessor has position $`x_*=x+m/(\sqrt{v_*}+e)`$, so $`|x_*|\ge|x|`$. Every update gives $`v_*\ge\min(c,1-c)x_*^2`$, impossible for $`1/2\lt c\lt2/3`$. This contradicts surjectivity on $`K`$.

## Starts inside the rounding cell

Fit one prefix to the beginning of any infinite future of loops. Its incoming boundary prescribes the first $`s`$ physical coordinates within $`2^{-181}`$ of the archived values, independently. Denote that projection by $`S_0`$. If $`i`$ is the stored `seed_at` splice index, use scaled deviations at time $`j`$ with weight

```math
w_j=2^{\max(0,\lfloor80(i-j)/i\rfloor)} .
```

The step matrices become $`(w_{j+1}/w_j)DF`$, and the physical tubes have radii $`r/w_j`$. The initial boundary residual also carries weight $`w_0`$. At the archived values it is below $`\epsilon/32`$, so prescribing any allowed coordinates keeps it below $`\epsilon/16`$. The endpoint weight is one. The verifier applies the same estimates with the prefix joined to the common base center, using the checked loop joins for the remaining discrepancy. Its initial center displacement plus $`\epsilon\|P_0\|_{*\to\infty}/w_0`$ is below $`2^{-159}`$. All archived coordinates exceed $`2^{-10}`$ in absolute value, so this is strictly inside a single rounding cell.

The same inverse proves expansion along the $`u`$ directions $`\ker S_0`$ at each constructed start. On a finite prefix followed by any number of complete loops, take a tangent solution with $`S_0 v_0=0`$ and supply its final $`Uv_N`$ as boundary data. The backward weighted estimate above, assigning the prefix the weight of the first free loop, gives $`\|v_0\|\le C e^{-\gamma N}\|v_N\|`$ with one constant independent of the number and order of loops. The fixed prefix length is absorbed into $`C`$. Bounded inverse derivatives within each of the finitely many loop types extend the bound to intermediate times.

Two futures first disagree at a common return. The B marker forces distinct starting states, so each prescribed-coordinate slice contains a Cantor set. Finite correction iterates far into the common future agree with those for any bi-infinite extension. Consequently the prefix orbit approaches that coded orbit with the stated time shift and has the same limit set. This proves exclusion for these starts, including those converging to periodic saddles.

For dimension, the verifier bounds the framed derivative product along each loop by $`L_a\ge2`$ throughout its tube. If $`d`$ denotes the tabulated dimension minus $`s`$, the check is $`L_A^{-d}+L_B^{-d}>1`$. The [cylinder mass argument](frontier-steps-rounding.md#a-dimension-bound-inside-one-cell) gives dimension strictly above $`d`$ in each slice and above $`s+d`$ after varying the initial coordinates independently. The [batch construction](frontier-optimizer-switch.md#a-continuum-of-disjoint-limit-sets-at-one-parameter-value) applies to these loops as well. Choose nearby rational batch frequencies with enough orderings for the listed entropy. Interpolate by floor differences at irrational frequencies. Distinct asymptotic loop frequencies give distinct time frequencies of the B marker, uniformly on long intervals, so the resulting limit sets are disjoint.

## Growth and convergence in other starting cells

The same argument gives a quantitative result for pairs of starts in the [Runge–Kutta cells](frontier-steps-rounding.md) and [Sinkhorn cells](frontier-steps-cells.md). The claims refer to the constructed subsets, including both controller safety conventions and all seven sparse starting cells. Use the coordinates of the respective proofs. Write $`S_0`$ for the initially prescribed projection. In the table $`L`$ is the longest graph path and $`\rho`$ bounds the normalized transfer after matching the different residual scales.

| Certified family | $`S_0`$ | $`L`$ | $`\rho`$ | Uniform rate $`\gamma`$ |
| --- | --- | ---: | ---: | ---: |
| [RK23 Case 381](frontier-steps-graphs.md#the-graph-and-the-dynamics) | $`(q,p)`$ | 365 | 0.4 | $`0.8/365`$ |
| RK23 Case 883 | $`(q,p)`$ | 345 | 0.4 | $`0.8/345`$ |
| RK45 Case 335 | $`(q,p)`$ | 1,702 | 0.4 | $`0.8/1702`$ |
| RK45 Case 448 | $`(q,p)`$ | 1,028 | 0.4 | $`0.8/1028`$ |
| [Positive Sinkhorn Case 150](frontier-steps-positive.md#from-a-graph-to-exact-orbits) | $`x`$ | 4,640 | 0.94 | $`0.05/4640`$ |
| Positive Sinkhorn Case 987 | $`x`$ | 1,788 | 0.94 | $`0.05/1788`$ |
| [Sparse Sinkhorn at row rate 2.0195](frontier-steps-phase.md#a-graph-of-itineraries) | $`x`$ | 3,194 | 0.4 | $`0.8/3194`$ |

Take any two constructed starts with the same initial path sequence through a graph boundary at time $`N`$. Their state differences $`d_t`$ satisfy, with one constant per family independent of $`N`$ and the sequence,

```math
\|d_t\|\le C\left(
e^{-\gamma t}\|S_0d_0\|+
e^{-\gamma(N-t)}\|U_N d_N\|
\right),\qquad 0\le t\le N.
```

Here $`U_N`$ is the outgoing projection at the terminal vertex. The estimate also holds for tangent solutions, and for all five Yogi constructions at the rate $`9/n_B`$ above.

To prove this, use the derivative averaged on the segment joining the corresponding states at each time, or the derivative itself for a tangent solution. The convex tubes stay on the tested branches. Each linear problem has just two possible nonzero boundary inputs, $`S_0d_0`$ and $`U_N d_N`$. Split the solution by linearity and apply the forward and backward block weights respectively. The [controller matching bounds](frontier-steps-rounding.md#matching-the-scales) and [scaling matching bounds](frontier-steps-cells.md#uniform-bounds-for-all-graph-futures) give the displayed transfers. Each satisfies $`\rho e^{\gamma L}\lt1`$. As before, interior errors stay in separate rows. Give the prefix and all fixed transition circuits the weight of the first free block. Their fixed lengths, scale factors and the bounded displacement within a block affect only $`C`$. The weighted inverses therefore have bounds independent of the number of free blocks, proving the estimate.

Two consequences concern actual physical coordinate directions.

- For the same infinite future, let $`N\to\infty`$. The terminal differences remain bounded. Starts with that future form a Lipschitz graph over the prescribed coordinates, with pairwise distances decaying at least as fast as $`C e^{-\gamma t}\|S_0d_0\|`$.
- With identical prescribed coordinates, initial distances are bounded by $`C' e^{-\gamma N}\|d_N\|`$. For tangents this gives uniform exponential growth on the initial proposal line in the controllers and on the initial $`(z,y)`$ plane in Sinkhorn. A bound on forward derivatives from any intermediate time to the next boundary extends the lower growth estimate to every time. The change between proposal and log proposal at the start has bounded nonzero derivative.

There is also a **uniform moving-window bound**. Let $`s_1\ge s_2\ge s_3`$ be the singular values of the derivative over any $`n`$ successive steps beginning at time $`j\ge0`$ on one of these constructed trajectories. Write $`u=\dim\ker S_0`$. Then

```math
s_u\ge c_0 e^{\gamma n}
```

with $`c_0>0`$ independent of the starting time, window length and coded future. Indeed the finite linear argument can begin at *any* graph join, with the incoming projection of that vertex. Removing the earlier neighbor only removes a transfer term. Take the last preceding join or the original start, and propagate the kernel of that projection up to time $`j`$. Its image has dimension $`u`$ because the growth estimate at the next join rules out a kernel. The partial transfers up to $`j`$ and from $`j+n`$ to the next join have uniformly bounded norms. Applying the full-join lower bound and dividing by those two upper bounds proves the estimate on this subspace and hence for $`s_u`$.

Conversely, from any graph join the forward half-line problem has a bounded solution for each prescribed incoming vector. Removing the earlier neighbor and applying the forward weights gives an $`s`$-dimensional subspace of solutions decaying uniformly at rate $`\gamma`$, where $`s=3-u`$. The incoming vector is a bounded projection of the initial tangent vector. For an interior starting time, take the preimage of this subspace under the finite transfer to the next join. Its codimension is at most $`u`$, even if that transfer is singular. Enlarging the constant to absorb the bounded initial and terminal fragments gives $`s_{u+1}\le C_0 e^{-\gamma n}`$. Thus **every sufficiently long window has exactly $`u`$ expanding singular values**, with a common threshold for each family. No numerical value of the threshold is asserted.

In all rows with $`u=2`$ the absolute one-step determinant $`D`$ is constant. It equals $`b`$ for sign Yogi and $`(\omega_x-1)^2(\omega_y-1)`$ for Sinkhorn with row and column rates $`\omega_x,\omega_y`$. In every case $`D\lt1`$. For the three Sinkhorn rows the respective determinants in absolute value are below 0.969, 0.937 and 0.936. Hence $`s_3\le c_0^{-2}D^n e^{-2\gamma n}`$. This gives a stronger decay estimate for the smallest singular value in these rows.

These estimates give no lower growth bound at an arbitrary point of a rounding cell. Local attraction to larger sets in the positive and sparse Sinkhorn examples remains unresolved.

## Reproduction

Run from the repository root with Python 3.12 and python-flint 0.9.0.

```sh
python research/frontier/discrete_yogi.py
```

Use `--case 670` or another identifier for a single row. The script reads the dyadic inputs from the [portrait registry](../records/portrait-equations.json). The compact records store the periodic, excursion and contact templates, frames and splice indices. Refinement and forward iteration only propose centers. Acceptance uses integer comparisons and outward-rounded Arb bounds, with the original switch rule checked again throughout the tubes.
