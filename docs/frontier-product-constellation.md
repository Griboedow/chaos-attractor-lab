# Positive entropy in the Case 29 and Case 370279 traps

Both attracting sets entered by the archived runs contain uniformly
hyperbolic saddle orbits of arbitrarily long periods. The following
bounds come from compact invariant subsets inside the respective cores.
We determine the **exact entropy and least periods on those subsets**.

| Case and trap | Return loops | Entropy exceeds, nats per step | All even least periods from | Number of distinct earlier least periods |
| --- | ---: | ---: | ---: | ---: |
| [Case 29, posterior circle](frontier-projection-return.md) | 7 | 0.0058188 | 1622 | 250 |
| [Case 370279, ring torus](frontier-projection-scroll.md) | 11 | 0.0410215 | 82 | 6 |

The entire [Case 370279 attractor](frontier-projection-scroll.md#periodic-certificates-and-entropy)
has exactly the even least periods from eight onwards, by combining
the table with a separate short-period classification. The Case 29
attractor has periods beginning at 50. Its seven-loop subsystem
starts at 86. For example, the two coded subsystems have respectively
31 and 97,195,593,591,008,508,214,340,201 distinct saddle orbits of
least period 1622.

The [earlier expanding subsystems](product-closures.md) at the same
parameters, with loop lengths 6 and 306 in Case 29 and 7 and 224 in
Case 370279, approach singular inputs under arbitrarily small
perturbations. Those subsystems cannot belong to a regular attractor
or its open basin. The branches here lie inside regular traps. A plotted
point cloud need not fill the corresponding attracting core.

## Data and verification

Run the [circle](frontier-projection-return.md) and
[torus](frontier-projection-scroll.md) return-region verifications,
then `python research/frontier/product_constellation.py` with
`python-flint==0.9.0`. The [branch verifier](../research/frontier/product_constellation.py)
imports the [exact model](../research/closures/product.py) and reads
the recorded binary64 values from the
[Case 29 report](../results/soft-constellations/runs/soft-constellation-long01/report.json)
and [Case 370279 parameters](../results/shape_search_20261121/projection/case-370279.json).

The [503 rows for the initial two loops of Case 29](../records/frontier-product-constellation.json)
and [852 rows for Case 370279](../records/frontier-product-370279.json)
give the three coordinates of a center $`c_i`$ followed by a matrix
$`G_i`$ in row-major order. Each entry is interpreted as the exact
binary64 value obtained by parsing the JSON number. All branch
inequalities use Arb at 220 bits.

The seven-loop graph reuses the initial Case 29 centers. Multiply
the three columns of each of the 503 matrices by its three
[scale factors](../records/frontier-product-29-weights.json) in order,
without rounding the products to binary64. Append the new centers and
matrices from five independent lists, in order of loop lengths
[394](../records/frontier-product-29-394.json),
[442](../records/frontier-product-29-442.json),
[444](../records/frontier-product-29-444.json),
[606](../records/frontier-product-29-606.json) and
[644](../records/frontier-product-29-644.json).
Each list has one fewer row than the length because all loops share
vertex zero. The verifier checks the entire enlarged graph again.

## Trapped dynamics

Put $`X_i=c_i+G_i[-1,1]^3`$. For Case 29 the first two loops are

```math
0\to1\to\cdots\to85\to0,\qquad
0\to86\to\cdots\to502\to0.
```

Each remaining loop starts and ends at vertex 0 and takes the next
available consecutive vertices in between. The two main graphs
have ordered length lists

```math
\begin{aligned}
 \mathcal L_{29}&=(86,418,394,442,444,606,644),\\
 \mathcal L_{370279}&=(10,68,72,74,76,88,90,92,94,98,100).
\end{aligned}
```

For Case 29, box 0 is within max-norm distance $`0.000006`$ of

```math
(0.8790253749404995,\ 0.15729216748906086,\ 0.4424491162385672).
```

For Case 370279, box 0 is within max-norm distance $`0.000011`$ of

```math
(0.8476447487170332,\ 0.7496691437653211,\ 0.3442003231571107).
```

The return-region certificates admit the $`2^{-16}`$ neighborhoods of
these binary64 centers after six and one steps respectively. Every
bi-infinite graph path visits vertex 0 arbitrarily far in the past.
Thus a realizing orbit has an arbitrarily distant past in the trap
and lies in the attracting core.

For edge $`i\to j`$ put $`h(z)=G_j^{-1}(F(c_i+G_i z)-c_j)`$.
Subtract $`d z_1`$ from the first output component, taking $`d`$ to be
the midpoint of the enclosure for $`D_1 h_1`$. With

```math
R_k=|h_k(0)|+\sum_{\ell=1}^3
\sup_{z\in[-1,1]^3}|D_\ell h_k(z)-d\,\mathbf{1}_{k=\ell=1}|,
```

the verifier checks

```math
(R_1+1)/|d|\lt q,\qquad R_2\lt q,\qquad R_3\lt q.
```

The bound $`q=0.9981`$ holds for all 3,034 edges in Case 29 and
$`q=0.999`$ for all 862 edges in Case 370279. On sequences in the
cubes use the edge at time $`t`$ to set

```math
z'_{t,1}=z_{t,1}+\frac{z_{t+1,1}-h_1(z_t)}{d},\qquad
z'_{t+1,k}=h_k(z_t)\quad (k=2,3).
```

The row bounds keep every component inside the cube and give
supremum-norm contraction by at most $`q`$. The unique fixed sequence
realizes the path and respects its periodicity.

## Full histories and markers

A marker is a box separated from every other box in its graph.
In each graph the verifier separates one marker per loop after the
shortest one by a max-norm gap greater than 0.002. In order they are

```math
\begin{aligned}
 M_{29}&=(312,703,1158,1566,2030,2637),\\
 M_{370279}&=(48,105,186,273,334,429,520,619,704,817).
\end{aligned}
```

In each graph the boxes along the shortest loop also have pairwise
gaps, greater than 0.014 and 0.042 respectively. Thus a full state
history determines its graph path. A visit to a marker locates that
whole loop. All remaining times between marked loops or in unmarked
tails must follow the shortest loop, with phases determined by the
adjacent marked loops. If there are no markers, pairwise separation
determines the phases.

Let $`Y`$ be the set of all time-zero states realized by the graph.
The realization map from paths to histories is continuous in the
product topology. Indeed every sequence of converging paths has
subsequential limits of its orbit sequences by compactness, and each
limit must be the unique realization of the limiting path. Thus $`Y`$
is compact and $`F(Y)=Y`$. Every full history in $`Y`$ occurs. For
each $`n`$ realize its state at time $`-n`$, shift the path forward
$`n`$ steps, and take a converging subsequence. The forward trajectory
from time $`-n`$ is determined by that state. Therefore the limit
realizes the full history. This proves conjugacy of the path shift
with the natural extension, the space of all two-sided histories in
$`Y`$ under time shift.

The marker classes and their complement give disjoint nonempty
relatively open and closed subsets of $`Y`$. Consequently $`Y`$ is
strictly smaller than the two-component attracting core in each case.

## Uniform saddle estimates

On all boxes $`|\det DF|`$ exceeds 0.0007 in Case 29 and 0.0027 in
Case 370279. In normalized coordinates write $`H=Dh`$. The row
estimates imply

```math
 1+|H_{12}|+|H_{13}|\lt q|H_{11}|,\qquad
 \sum_j|H_{kj}|\lt q\quad (k=2,3).
```

Indeed the first row budget includes the cost $`|H_{11}-d|`$,
which dominates $`q|H_{11}-d|`$. Thus the cone of vectors whose
first coordinate dominates in absolute value maps strictly into
itself and expands by at least $`1/q`$ in the max norm. The inverse
derivative has the same properties on the complementary closed cone.
The determinant check justifies this inverse at every point.

Along each full history, pulling transverse planes back from the
future and pushing first-coordinate lines forward from the past gives
a stable plane and an unstable line by the
[cone argument](frontier-product-pair.md#uniform-hyperbolicity).
This argument uses invertible derivatives along a specified history.
It needs no global inverse of the map. Only finitely many frames occur,
so the exponential estimates are uniform in physical coordinates.
The splitting depends continuously on the full history. In particular
every periodic orbit in $`Y`$ is hyperbolic with exactly one expanding
direction.

## Markers and periods

A point fixed by $`F^n`$ gives a unique **periodic** full history
with the same period by repeating its forward segment. Conversely
each periodic full history has a periodic state of the same least
period, since every past state then also occurs in the future.
The graph conjugacy therefore preserves periodic point counts.

For either length list $`\mathcal L`$, the least periods in the
corresponding $`Y`$ are exactly the individual lengths and the sums
of lengths using at least two distinct loop types, with repetitions
allowed. A periodic path can be started at vertex zero. If it uses
only one type its least period is that length. For any proposed sum
using several types, group all copies of each type consecutively in
a cyclic word. Some marked type occurs. The gaps between consecutive
visits to its marker include a unique longest one containing all
other types. This proves primitivity of that cyclic word.

The verifier starts with all pair sums of distinct lengths, then
repeatedly adds any length up to the test cutoff in increasing order.
Include the single lengths as well. If the shortest length is $`s`$,
it suffices to check all even integers from $`T`$ to $`T+s-2`$ to
cover all even periods from $`T`$ by adding short loops. In both
main graphs this block lies above $`s`$, so adding copies of the
shortest loop yields mixed words. The verifier also checks absence
of $`T-2`$ and counts all earlier periods. For Case 370279 they are
10, 68, 72, 74, 76 and 78.

The smaller Case 29 graph on the **unscaled** initial 503 rows is
verified independently. Its first box has radius below $`10^{-6}`$,
its 504 edges obey $`q=0.9981`$, and $`|\det DF|>0.03`$.
Its marker 324 has a gap above 0.041. The same proof gives entropy
above 0.0033274, periods 86 and 418 and all $`86m+418n`$ for positive
integers $`m,n`$. The threshold there is 17,976.

## Entropy

Let $`N_n`$ count loop words of total length $`n`$, including the
empty word. For $`N_n=0`$ at negative indices,

```math
 N_0=1,\qquad N_n=\sum_{\ell\in\mathcal L}N_{n-\ell}\quad(n>0),
 \qquad
 \sum_{n\ge0}N_n z^n=\frac{1}{1-\sum_{\ell\in\mathcal L}z^\ell}.
```

The number of points fixed by $`F^n`$ in $`Y`$ is
$`\sum_{\ell\in\mathcal L}\ell N_{n-\ell}`$ for $`n>0`$.
Indeed mark the loop containing time zero, with the shared vertex
assigned to the outgoing loop. There are $`\ell`$ choices of the
offset and the remaining loops fill $`n-\ell`$ steps. Subtracting
the counts of points of all proper divisor periods and dividing by
$`n`$ gives the number of cycles of least period $`n`$. The verifier
uses this independent count through the period test block and at
least through 1622.

The generating series has radius the unique positive root $`\rho`$
of $`\sum_{\ell\in\mathcal L}\rho^\ell=1`$, by absolute convergence
at smaller modulus and divergence at $`\rho`$. Thus
$`\limsup N_n^{1/n}=1/\rho`$. The path shift has entropy
$`-\log\rho`$. Indeed arbitrary path segments differ from whole loop
words by at most two partial loops of bounded length with finitely
many choices. The exponential growth of segment counts gives shift
entropy by covering with cylinders of any fixed extra width at
the ends.

Since $`Y`$ is a continuous factor of the path shift, its entropy
is at most that value. For the reverse bound compare any two
different words of the same total length started at box 0 and
extended to full paths. At the first differing loop at least one
has a marker. Its visit occurs strictly before the same marker
could occur in the alternative continuation, which must traverse
a different loop first. Therefore the segments have a positive
uniform separation. This proves

```math
 h_{\mathrm{top}}(F|_Y)=-\log\rho.
```

The verifier checks $`\sum_{\ell\in\mathcal L}\exp(-\ell h)>1`$
for each tabulated $`h`$, giving the strict entropy bounds.
