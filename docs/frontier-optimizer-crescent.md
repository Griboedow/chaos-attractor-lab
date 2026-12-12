# Three expanding directions in smooth Yogi Case 39

The autonomous map behind the [feathered crescent](yogi-tanh.md)
has an invariant **Cantor repeller with 18 disjoint phases**.
On it, the entropy is $`\log(2)/9>0.077`$ nats per update.
Every nonzero tangent vector in the ambient three-dimensional space
has lower exponential growth rate **above 0.026 per update**.
There are exactly four cycles of period 18 and six of period 36 on
this set, and cycles of every period divisible by 18.

This phenomenon persists on a parameter box containing the scout and
the effective TensorFlow Addons coefficients of the autonomous map.
The [peak return theorem](frontier-optimizer-peak.md) locates this repeller
inside a connected attracting set approached by the portrait trajectory.
The repeller itself fails the neighborhood-attraction test. The
[finite-time bounds](optimizer-closures.md#finite-expansion-after-warmup)
on the pictured orbit have a different scope.

[Portraits](../README.md) · [Equations](yogi-tanh-structure.md) · [Interval verifier](../research/frontier/optimizer_crescent.py)

## Map and parameters

Put $`a=1-b`$, $`g=1-c`$. Write $`F(x,m,v)=(X,M,V)`$ where

```math
M=bm+ax,\qquad V=v-gx^2\tanh(k(v-x^2)),\qquad X=x-\frac{M}{\sqrt V+e}.
```

The involution $`R(x,m,v)=(-x,-m,v)`$ commutes with $`F`$.
The theorem holds for **every** independent perturbation in the table.
Coefficients stay fixed during iteration.

| Parameter | [Center](../results/yogi-tanh/render/analysis.json) | Closed radius |
| --- | ---: | ---: |
| $`b`$ | 0.9891246411297471 | $`2\cdot10^{-8}`$ |
| $`c`$ | 0.4454789482569322 | $`2\cdot10^{-8}`$ |
| $`e`$ | 0.0000693550097565182 | $`2\cdot10^{-8}`$ |
| $`k`$ | 2446.6273997990243 | 0.001 |

Both readings of the [library coefficients](../results/yogi-tanh/upstream/analysis.json),
decimal and binary64, lie inside the box. The time-dependent bias factors
are absent.

## Two inverse branches on one box

Define $`G=RF^9`$ and $`D=Z+B[-1,1]^3`$ with

```math
Z=\begin{pmatrix}0.1363793\\0.00116436\\0.02830534\end{pmatrix},
\qquad
B=10^{-3}\begin{pmatrix}
0.4702&-0.4030&0.34266\\
0.06796&-0.00625&-0.03584\\
-0.16796&-0.32812&0.13963
\end{pmatrix}.
```

Given $`(X,M,V)`$, recover $`x=X+M/(\sqrt V+e)`$,
$`m=(M-ax)/b`$, $`p=x^2`$. The remaining inverse coordinate is
$`v=p+t/k`$, where

```math
f(t)=t-gkp\tanh t-k(V-p)=0,\qquad
f'(t)=1-gkp(1-\tanh^2 t).
```

Use three branch labels. The label $`-1`$ means $`f'>0,t<0`$,
the label $`+1`$ means $`f'>0,t>0`$, and 0 means $`f'<0`$.
There is at most one root for each label by the shape of the derivative.
For $`s=-1`$ or $`s=0`$, pull back nine times in the indicated order

```math
s,\quad 0,\quad -1,\quad -1,\quad +1,\quad +1,\quad +1,\quad +1,\quad +1,
```

and reflect the final point. Call the resulting function $`P_s`$.
Then $`G P_s`$ is the identity wherever the inverses exist.
Use the metric $`\|u\|_W=\|W^{-1}u\|_2`$ given by

```math
W=10^{-3}\begin{pmatrix}
0.74532&0&0.15045\\
0.072795&0.110415&-0.051128\\
0.045409&-0.65188&-0.987295
\end{pmatrix}.
```

The [verifier](../research/frontier/optimizer_crescent.py) proves all
of the following strict inequalities on the entire parameter box.

* Both pullbacks exist throughout $`D`$, stay at positive memory and
  avoid critical points.
* Both images lie in the interior of $`D`$. Their third coordinates in
  the $`B`$ chart are below $`-0.05`$ for $`P_{-1}`$ and above
  $`0.05`$ for $`P_0`$.
* $`\|W^{-1}DP_s W\|_2<0.79`$ for both branches.
* The enclosures after zero through eight pullbacks, combined at each
  depth over the two choices, and their nine reflections are pairwise
  disjoint.

To find the box we refined a short return to the reflected state, then
tracked alternative preimages that returned close to the same orbit.
The two matrices serve different purposes. The first separates the
images. The second controls the growth of every infinitesimal direction.

## Symbolic dynamics and expansion

Convexity of $`D`$ turns the derivative bounds into Lipschitz bounds.
For each one-sided binary sequence $`s_0,s_1,\ldots`$ with letters
$`-1,0`$, the nested boxes
$`P_{s_0}\cdots P_{s_{n-1}}(D)`$ have diameters at most
$`0.79^n\mathrm{diam}_W(D)`$. Their intersection is one point. Distinct
sequences separate at the first differing symbol after applying the
corresponding number of $`G`$ iterates. This continuous coding is
therefore a homeomorphism onto a Cantor set $`K`$, and $`G`$ acts on
$`K`$ as the full one-sided shift.

Since $`F^9 K=RK`$ and $`F^{18} K=K`$, the set

```math
\Lambda=\bigcup_{j=0}^{17} F^j K
```

is invariant with equality. For $`1\le i\le8`$ the depth-$`i`$
pullbacks of points in $`K`$ give $`F^{9-i} RK`$, because
$`K=P_{-1}K\cup P_0 K`$. This identifies all the tested phase boxes.
In particular $`F`$ visits the phases in cyclic order, and a return to
$`K`$ requires a multiple of 18 steps.

On $`K`$ the map $`F^{18}=G^2`$ is a full four-symbol shift by
grouping consecutive letters in pairs. Each other phase is a continuous
factor under $`F^j`$, so its entropy for $`F^{18}`$ is at most $`\log 4`$.
Entropy on a finite union of invariant closed sets is the maximum,
as follows by summing their separated-set counts. Thus the entropy on
$`\Lambda`$ for $`F`$ is $`\log 4/18`$. There are $`4^n`$ points in
$`K`$ fixed by $`F^{18n}`$. Subtracting shorter periods and dividing
by the number of visits to $`K`$ gives 4 and $`(16-4)/2=6`$ cycles
for the first two periods. Primitive words exist at every length.

On $`K`$, inversion gives minimum expansion $`1/0.79`$ for $`DG`$ in
the $`W`$ metric. Consequently $`DF^{18}`$ expands by at least
$`1/0.79^2`$ there. Every derivative on the intervening phases is
invertible, and compactness supplies a positive lower bound for all
products of length at most 18 there. Splitting any orbit segment into
an initial partial return, complete returns and a final partial return
proves, for every $`z\in\Lambda`$ and every $`u\ne0`$,

```math
\liminf_{n\to\infty}\frac1n
\log\frac{\|DF^n(z)u\|_2}{\|u\|_2}
\ \ge\ -\frac{\log(0.79)}9>0.026 .
```

In particular every Lyapunov exponent that exists on this set is positive.
The conclusion includes nonperiodic orbits.

## Why this set repels

The strict inequalities defining the two inverse itineraries persist in
open neighborhoods of the corresponding compact images of $`K`$. Choose
a neighborhood $`U`$ of $`K`$ inside $`D`$ so small that any point of
$`U`$ whose $`G`$ image stays in $`U`$ is one of the two indicated
pullbacks of that image. Any forward $`G`$ orbit staying in $`U`$
therefore belongs to $`K`$, by the nested coding. The same holds for
$`G^2`$ in a smaller neighborhood whose $`G`$ image lies in $`U`$.

Each of the other phases has empty interior. Indeed $`F^j`$ is locally
a diffeomorphism along $`K`$, so finitely many compact patches cover
$`K`$ whose images are closed with empty interior. If $`\Lambda`$
attracted a neighborhood uniformly, all $`F^{18n}`$ images of a small
open ball about a point in $`K`$ would remain in the disjoint phase
neighborhoods. To arrange this, apply uniform attraction for late times
and continuity for the finitely many earlier times. Each such image is
connected and meets $`K`$, so it must stay in the small neighborhood
of $`K`$ above. The whole ball would then lie in $`K`$, a contradiction.
This excludes attraction of the coded set, including when it lies inside
a larger attracting set.

## Checking the enclosures

Run `python research/frontier/optimizer_crescent.py` with Python 3.12,
`python-flint==0.9.0` and SciPy. One successful verification used 585
cells for the first choice and 705 for the second, counting parent cells.
The partition is adaptive. A failed bound triggers subdivision into eight
cubes or a hard failure. Floating-point scalar root finding proposes centers
only. Strict interval endpoint signs and an interval derivative bound check
each root at the center before a mean value step tightens its enclosure.

On each cell use the normalized coordinates of the original $`B`$ chart.
Carry the center value, the Jacobian $`L`$ there and an interval Hessian
$`H_i`$ on the whole cell for each output coordinate. For deviations
$`h`$ from the center, the gradient row is enclosed by
$`L_i+h^\mathsf{T}H_i`$, and the Taylor remainder by
$`h^\mathsf{T}H_i h/2`$. The explicit coordinate updates use the chain
rule. For the implicit one put $`T=\tanh t`$, $`S=1-T^2`$ and
$`J=1/(1-gkpS)`$. Differentiation gives

```math
dt=kJ\left(dV+(gT-1)dp\right).
```

Enclose $`t`$ in a trial band around its center. The verifier checks the
branch signs on the band and that $`|dt\,h|`$ is strictly less than its
added radius. Along any segment from the center a first exit is then
impossible. The slope stays nonzero, so the inverse continues along
the entire segment. Branch uniqueness makes the cellwise inverses agree
where cells touch. The second derivative uses

```math
H_v=J H_V+\big(1+(gT-1)J\big)H_p
+gSJ\left(dp^\mathsf{T}dt+dt^\mathsf{T}dp-2pT\,dt^\mathsf{T}dt\right).
```

Finally, for the interval matrix $`A=W^{-1}DP_s W`$, positivity of all
three leading principal minors of $`0.79^2 I-A^\mathsf{T}A`$ certifies
the Euclidean norm bound. This computation covers every point of the box
and every switch choice in the stated sequences.
