# Saddle dynamics accessible from one uncertain coordinate

In each of the [two folded shells](../results/product-highorder/selected-summary.json)
and the [folded wings](../results/product-alphabet/selected-summary.json),
one can leave the second and third initial coordinates **exactly fixed**
and prescribe an arbitrary infinite sequence of two returns. All three
coordinates still round to the [archived start](../results/product-alphabet/runs/product-alphabet-cohort01/report.json)
even in binary128. These are exact orbits of the real recurrence.

| Case | Euclidean change in start | Entry steps | Return lengths $`p,L`$ | Marker step on long return | Entropy exceeds, nats per update |
| --- | --- | ---: | --- | ---: | ---: |
| 6 | Between $`2^{-194}`$ and $`2^{-193}`$ | 699 | 4, 395 | 116 | 0.00858 |
| 7 | Between $`2^{-632}`$ and $`2^{-631}`$ | 1,491 | 10, 546 | 248 | 0.00539 |
| 988 | Between $`2^{-249}`$ and $`2^{-248}`$ | 775 | 7, 271 | 99 | 0.00995 |

Each graph has one expanding direction and two contracting directions
along full histories. It is distinct from the
[uniformly expanding subsystem](product-closures.md#expanding-returns) of
the same map. It fails to attract a neighborhood. An ambient attractor
containing these histories and the fate of the precise archived start
remain open.

Each initial annulus also contains a family of starts of **Hausdorff
dimension strictly above two** asymptotic to the graph. For every
periodic orbit in the graph some starts converge to it in phase. Others
have the entire graph as their omega-limit set or have divergent time
averages of a continuous observable.

## What holds at the exact start

The entries of $`X_0=(0.317,-0.211,0.419)`$ denote the exact binary64
values. Use the [real posterior and sphere projection](product-closures.md#exact-maps-and-verification)
at the archived parameters. On the entire coordinate cube of half-width
$`2^{-3900}`$ about $`X_0`$ all steps through the indicated time are regular.

| Case | Time $`t`$ | $`\lvert\partial_1(F^t)_1\rvert`$ exceeds | $`\lvert\det DF^t\rvert`$ is below |
| --- | ---: | ---: | ---: |
| 6 | 423 | $`2^{185}`$ | $`2^{-419}`$ |
| 7 | 1,220 | $`2^{621}`$ | $`2^{-210}`$ |
| 988 | 607 | $`2^{241}`$ | $`2^{-392}`$ |

The [verifier](../research/frontier/residual_products.py) runs with
`python research/frontier/residual_products.py` and `python-flint==0.9.0`.
At 3,950 bits it advances each box $`X`$ from its midpoint $`c`$ by
$`F(c)+DF(X)(X-c)`$, transports the first coordinate vector through the
interval derivatives, and multiplies the one-step determinant bounds.
These finite-time tests do not imply asymptotic rates.

## From shooting proposals to an infinite itinerary

Each graph consists of two directed loops through the same vertex. A
separate finite path enters that vertex from a tiny box near the start.
All vertices carry charts $`c_i+G_i[-1,1]^3`$. The verifier regenerates
the proposals from one cycle seed and integer indices per case.
It joins pieces of a midpoint trajectory to repeated cycle phases,
adjusts them by linearized shooting with one free initial coordinate,
orthogonalizes successive derivative images and relaxes trial widths
forward in the last two coordinates and backward in the first. These
numerical choices only select charts.

At 1,150 bits the code checks agreement of the shared charts, the
initial annulus, the nonzero determinants and the following bounds
on every directed edge $`i\to j`$. Write

```math
h(z)=G_j^{-1}(F(c_i+G_i z)-c_j),\qquad
R_k=|h_k(0)|+\sum_{l=1}^3\sup_{z\in[-1,1]^3}
|\partial_l h_k(z)-d\,\mathbf1_{k=l=1}|.
```

With $`d`$ the midpoint of the enclosure for $`\partial_1h_1`$ and
$`q=0.999`$, the verified inequalities are

```math
1+R_1\lt q|d|,\qquad R_2\lt q,\qquad R_3\lt q.
```

On a prescribed one-sided path starting at the entrance box, fix the
last two normalized coordinates at time zero arbitrarily in the square.
On the other coordinates of bounded sequences in the cubes use

```math
z'_{t,1}=z_{t,1}+\frac{z_{t+1,1}-h_1(z_t)}{d},\qquad
z'_{t+1,k}=h_k(z_t)\quad(k=2,3).
```

The bounds keep the sequence inside the cubes and give a contraction
with constant at most $`q`$ in the supremum norm. Its unique fixed point
realizes the path. The entrance frame is diagonal with the last two center
coordinates exactly those of $`X_0`$. Setting the fixed pair to zero gives
the stated single-coordinate change. On bi-infinite graph paths the
same proof requires no boundary data. The row estimates also give the
[stable plane and unstable line](frontier-product-constellation.md#uniform-saddle-estimates)
by the forward and backward cone bounds.

The realization depends continuously on the itinerary and the fixed pair.
Indeed any sequence of converging data has a subsequence of realizations
converging coordinatewise by compactness, and uniqueness identifies each
subsequential limit. Write $`Y`$ for all states of the two-sided graph.
This is a compact invariant set. A one-sided realization and a two-sided
realization of its shared forward tail approach one another. After shifting
the starting time to the common vertex, applying the contraction $`n`$
times at coordinate $`t>n`$ cannot use the left boundary. Hence the
normalized discrepancy there is at most $`2q^n`$. The finitely many
frames give convergence in the original coordinates.

## Distinct itineraries and failure of attraction

The marker chart has max-norm gap above 0.25 from every other graph chart.
Distinct phases of the short return have pairwise gaps above 0.1.
At the first different choice of return, the two forward orbits are
therefore separated at the marker time of the long choice. The other
orbit could only reach that marker then by having begun the long return
at the same instant.

For full histories the marker times locate every long return and thus
the intervening short phases. Histories without markers are distinguished
by short phase. As in the
[full-history proof](frontier-product-constellation.md#full-histories-and-markers),
each full orbit lifts to a walk by realizing its tails from time $`-m`$ and taking a diagonal limit as $`m`$ increases. Thus the graph shift models the natural extension of $`F|_Y`$. Equivalently
the graph gives an entropy upper bound by the continuous realization
onto $`Y`$, and marker-separated words give the matching lower bound.
The entropy $`h_*`$ is the unique positive solution of

```math
e^{-p h_*}+e^{-L h_*}=1.
```

Indeed the adjacency matrix has a positive eigenvector of eigenvalue
$`e^{h_*}`$ by assigning each nonbase vertex weight $`e^{-r h_*}`$
for its remaining return time $`r`$ and assigning the base weight one.
The number of length-$`n`$ choices from the base grows at that rate,
and any two different prefixes separate by time $`n+L`$. The verifier
checks the displayed lower rates by strict substitution.

The exact least periods on $`Y`$ are $`p,L`$ and every $`ap+bL`$ with
$`a,b\ge 1`$ integers. The cyclic word consisting of one run of each type
is primitive. Every periodic point gives a periodic history, and the
marker argument preserves its least period.

In Case 6 every period from 1,581 occurs, in Case 7 every even period
from 2,732, and in Case 988 every period from 1,898. Indeed divide
both lengths by their greatest common divisor to get coprime lengths
$`u,v`$. For any integer $`n>uv`$ choose $`1\le a\le v`$ with
$`au\equiv n\pmod v`$. Then $`n-au`$ is a strictly positive multiple
of $`v`$. The thresholds are sharp for these graphs because $`uv`$
itself would require $`a`$ to be a positive multiple of $`v`$.

Repeating a periodic code after entrance gives convergence in phase
to that cycle. A code containing
every finite return word arbitrarily late has omega-limit set $`Y`$ by
continuity and forward-tail convergence. For another example choose
alternating blocks of short and long returns, each with duration exceeding
the total previous duration times its block index. A continuous function
equal to one on the marker and zero on the other graph charts exists by
their positive separation. Its averages at successive block ends approach
zero and $`1/L`$ on alternate subsequences.

Finite windows of marker visits partition $`Y`$ into arbitrarily many
disjoint nonempty compact classes. If a neighborhood were uniformly
attracted to $`Y`$, cover $`Y`$ by finitely many closed balls in that
neighborhood and take more classes than balls. Eventually their connected
images would lie in disjoint open neighborhoods of the classes and
still cover $`Y`$ by invariance. This is impossible.

## Dimension of the accessible starts

On every chart the verifier checks $`\|2m-x\|_2>2^{-10}`$.
All levels have magnitude below two, the inverse temperature is below
50 and $`0<\beta<1`$. Thus the diagonal posterior derivative has norm
at most 400 globally by the variance formula. Normalization of two
vectors of length at least $`r`$ is $`1/r`$-Lipschitz by the cosine rule.
Consequently any two chart points, even from different charts, satisfy

```math
\|F(x)-F(y)\|_2\le (1+400+801\cdot 2^{10})\|x-y\|_2
<2^{20}\|x-y\|_2
```

for distinct points. Choose the return symbols independently with
probabilities $`e^{-p h_*},e^{-L h_*}`$, and the fixed pair uniformly on
the square. Push this law forward to initial points. A ball of radius
$`\rho`$ whose diameter times $`2^{20(E+n+L)}`$ is below 0.25 forces
all choices begun before graph time $`n`$ to coincide, where $`E`$ is the
entry time. Their cylinder probability is at most $`e^{-nh_*}`$.
The fixed pair must also lie in a rectangle of area at most
$`C\rho^2`$ by diagonality of the entrance frame. Taking the largest such
integer $`n`$ gives a ball mass bounded by a constant times
$`\rho^{2+h_*/(20\log 2)}`$. Summing this bound over any cover gives

```math
\dim_H\{\text{constructed starts}\}\ge 2+\frac{h_*}{20\log 2}>2.
```

Fixing the pair instead gives the lower bound $`h_*/(20\log 2)`$
on the single-coordinate slice. Neither dimension estimate implies a
positive-volume basin.
