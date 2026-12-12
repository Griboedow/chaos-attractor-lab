# Exact Sinkhorn phase changes, warnings and misses

[Classifier](sinkhorn-phase-slip-marker.md) · [Period 138](sinkhorn-certified-138-orbit.md) · [Period 278](step-closures.md#the-278-step-phase-slip) · [Graph proof method](frontier-steps-graphs.md#an-orbit-for-every-walk) · [Verifier](../research/frontier/steps_phase.py) · [Numerical seeds](../records/frontier-steps-sparse.json)

## Results

The two previously certified cycles of periods **138 and 278 belong to the same transitive hyperbolic set**. Exact trajectories can spend arbitrarily long intervals near either cycle and pass in both directions. This gives a continuum of limiting rates of phase change. The graph contains saddles of every even least period from 22,364. Its entropy per update lies strictly between 0.00099625 and 0.00099626.

The geometric warning has two different kinds of failure on exact orbits of this same map.

| Least period | Warnings per circuit | Paired changes per circuit | Verified failure |
| ---: | ---: | ---: | --- |
| 2,206 | 16 | 15 | One false alarm at position 1,780 |
| 930 | 0 | 1 | No warning anywhere on the cycle |
| 1,008 | 1 | 2 | One missed change and one correctly flagged change |

The first example belongs to the graph below. The other two are separate certified saddles. **No claim of attraction of the displayed bands follows.** The hyperbolic set itself cannot attract a neighborhood. Whether a larger attracting set contains these trajectories remains open.

## One exact sparse map

Use the kernel with rows $`(2,4),(3,0),(0,3)`$ and marginals given by its own sums. The rates are $`\alpha=4039/2000`$ and $`\beta=19/10`$. In the anchored log-ratio coordinates the real map is

```math
\begin{aligned}
H(y)&=\log((2+4e^y)/6),\\
x'&=(1-\alpha)x+\alpha H(y),\\
z'&=(1-\alpha)z+\alpha(H(y)-y),\\
y'&=(1-\beta)y+\beta\log\frac{7(2+3e^{x'})}{5(4+3e^{z'})}.
\end{aligned}
```

This is a diffeomorphism. Recover $`y`$ first from the last equation and then recover $`x,z`$ from the two row equations.

## A graph of itineraries

There are two vertices A and B. Use six directed paths between them. Each has the indicated number of updates and private intermediate vertices. The single letters denote circuits of the original periodic orbits. The two-letter names denote additional paths, so AA denotes a single excursion.

| Path | From | To | Updates | Geometric warnings | Paired changes |
| --- | --- | --- | ---: | ---: | ---: |
| A | A | A | 138 | 1 | 1 |
| B | B | B | 278 | 1 | 1 |
| AA | A | A | 2,206 | 16 | 15 |
| AB | A | B | 2,500 | 15 | 16 |
| BA | B | A | 3,180 | 13 | 12 |
| BB | B | B | 3,194 | 11 | 11 |

Every two-sided walk respecting these endpoints determines an exact orbit. Advancing one update is conjugate to advancing one unit edge. The counts apply to **every occurrence of the path in any such walk**, including changes whose warning lies in the preceding path. The shift is transitive because the graph is strongly connected. The common period of the graph is two.

### Verification of the conjugacy

The [verifier](../research/frontier/steps_phase.py) uses the [same block equations and proof](frontier-steps-graphs.md#an-orbit-for-every-walk) with a different frame at each vertex. The incoming row $`S`$ has dimension one and the outgoing matrix $`U`$ has two rows. Both stacked frames are checked to be invertible. For a path from $`i`$ to $`j`$ prescribe the first coordinate in frame $`i`$ at its start and the last two coordinates in frame $`j`$ at its end. A neighboring path therefore reads $`S_j`$ at the final point or $`U_i`$ at the initial point. All compatible joins are tested.

The base paths use the interval certificates of their own exact cycles. Each additional path starts from a numerical connection, with eleven copies of A or eight copies of B added on the departure side and one circuit of the destination on the arrival side. The two directions were sought by fitting nearby returns of the cycles and of numerical trajectories. Finite corrections propose dyadic centers. The tests require no assumption on that search.

Take interior weight $`W=2^{15}`$, residual radius $`\epsilon=2^{-46}`$ and path radius $`r=2^{-34}`$. For clarity, write $`P`$ for the direct sum of the comparison inverses and $`p`$ for the centers. The interval tests establish

```math
\begin{aligned}
\|g(p)\|_*&<\epsilon/2,\qquad \epsilon\|P\|_{*\to\infty}\lt r,\\
\|I-D_{\mathrm{own}}g(x)P\|_{*\to *}&<1/8,\\
\|D_{\mathrm{other}}g(x)P\|_{*\to *}&<1/5 .
\end{aligned}
```

As in the graph proof, $`g`$ records the updates within each path and the three projected endpoint differences. The last two bounds hold for every $`x`$ within $`r`$ of its centers. These estimates give a unique exact orbit for every walk and continuous dependence on the walk. The previously certified base orbits lie in their all-base tubes and therefore coincide with those two coded walks.

The base positions are pairwise separated by more than $`2r`$ in max norm, both within and between the cycles. In addition the positions 1,753 on AA, 1,711 on AB, 2,656 on BA and 2,518 on BB are each more than 0.01 from every other template position, counting the common endpoint once. These four distinctions identify all nonbase passages in any two-sided orbit. The remaining symbols are determined by the base positions. The diffeomorphism supplies uniqueness of the past. This proves conjugacy.

The [half-line argument](frontier-steps-graphs.md#uniform-splitting) gives one stable and two unstable directions. A single AB between infinite runs of A and B is a heteroclinic orbit. A single BA gives the reverse connection. Single AA and BB excursions between repetitions of their respective bases give homoclinic orbits. Exponential convergence follows from the same contraction since a change in a distant symbol takes at least that many block iterations to influence a fixed block. The set is a Cantor set, so its nontrivial local unstable disks preclude neighborhood attraction by the [backward-orbit argument](step-closures.md#why-these-particular-sets-do-not-attract).

### Entropy and periods

Weight an update by $`t=e^{-h}`$. Summing paths between the two vertices gives

```math
R(t)=
\begin{pmatrix}
t^{138}+t^{2206}&t^{2500}\\
t^{3180}&t^{278}+t^{3194}
\end{pmatrix}.
```

The series counting concatenations is $`\sum_{j\ge0}R(t)^j`$. As before, bounded partial paths at either end do not change the exponential growth rate. The radius is the first positive $`t`$ where the larger eigenvalue reaches one. The verifier checks the sign change of $`\det(I-R(t))`$ at the stated entropy bounds with both diagonal entries below one. This brackets the entropy since the larger eigenvalue increases strictly with $`t>0`$.

For periods put $`a=138`$, $`b=2206`$, $`c=278`$, $`d=3194`$ and $`e=2500+3180=5680`$. Let $`[L]`$ denote all sums of entries from a list $`L`$ with repetition, including zero. The least periods are exactly

```math
\begin{aligned}
&\{a,b,c,d,e\}\\
&\quad{}\cup (a+b+[a,b])\cup(c+d+[c,d])\\
&\quad{}\cup\bigcup_{j\in\{a,b,c,d\}}(e+j+[a,b,c,d,e]).
\end{aligned}
```

At just one vertex this is the [mixed-loop criterion](frontier-steps-graphs.md#entropy-and-least-periods). A circuit visiting both vertices needs equal positive numbers of AB and BA passages. A pure round trip has least period $`e`$. With any local loops present, put all loops of each type in a single run during the first round trip and take the other round trips without loops. The resulting word is primitive since an occupied visit at one vertex occurs just once. This proves both directions. The script computes these sums up to 22,638. The last missing even period is 22,362. Every even length from 22,502 through 22,638 occurs in the final union, which is closed under addition of 138. This proves coverage thereafter.

## What the warning measures

Use the fixed [phase classifier and geometric test](sinkhorn-phase-slip-marker.md#what-was-measured) with the archived decimal coefficients as rational numbers. The statements concern complete two-sided orbits, with no truncation near the ends of a sample. The time origin is the start of the named path, indexed from zero.

A geometric flag at $`i`$ requires the state to lie in the recorded box and its distance to its fourth iterate to be at most 0.0452. Two readings belong to one group if consecutive flags are at most 36 steps apart. Each parity separately uses the last confident binary label corrected by the period-four convention. Changes within eight steps across the two parities form a pair. The [runner](../research/sinkhorn-phase-slip-marker/marker.cpp) dates a pair by the change on aligned parity zero. A warning matches a change 8 through 40 steps later. Lead time subtracts four updates because the flag needs that look-ahead.

### From finite interval tests to all walks

All time lengths are even. The linear parity vote disagrees with the template parity at 0, 6, 2, 17, 61 and 69 positions respectively in table order. Any thousand consecutive updates touch at most nine paths and at most two of the four long kinds counted with multiplicity. There are at most $`2\cdot69+9\cdot6<500`$ disagreements. Thus the vote always recovers the alignment. Changing the time origin changes the corrected label on each parity by a fixed binary offset and preserves the comparisons.

The script checks every strict decision on the full interval tube. The final four states of every path lie outside the geometric box, so testing the lag never needs an unverified endpoint extension. On each parity the incoming last confident phase is one in local coordinates. The final confident value, corrected for shifting the time origin by the path length, is again one. Confident readings on both parities occur in every path. These checks give the same lists of changes for every legal predecessor.

The script enumerates all compatible neighboring paths. It verifies gaps greater than 36 between geometric flags, gaps greater than 16 between changes on the same parity, and a one-to-one pairing across parities within eight updates. Each path is longer than the matching horizon. Tests on neighboring paths therefore account for every warning and every change, including across joins.

Every paired change in the graph has exactly one warning with **14 or 18 updates of lead** under the runner's timing convention. Every flag matches except the one at position 1,780 on each AA. The [earlier-change convention](step-closures.md#the-278-step-phase-slip) gives 13 updates on B because the other parity changes one step before aligned parity zero.

### Rates that vary continuously

For any walk admitting limiting rates, the pair of rates **(warnings, paired changes) per update** belongs to the convex hull of

```math
\frac{(1,1)}{138},\qquad
\frac{(1,1)}{278},\qquad
\frac{(16,15)}{2206},\qquad
\frac{(11,11)}{3194},\qquad
\frac{(28,28)}{5680}.
```

Indeed a long finite walk decomposes into simple circuits plus a remainder of bounded length, with at most two partial paths at the ends. The displayed vectors are the rates on all simple circuits. Conversely any convex combination is attainable. At stage $`k`$, repeat each circuit for its target proportion of $`k`$ updates, rounded to whole circuits. Join them by bounded connecting paths. Each stage has bounded rounding and connection error while total elapsed time grows quadratically. Incomplete last stages cost only a vanishing fraction of the total. The resulting orbit has the prescribed rates. Alternating increasingly dominant runs on A and B also gives orbits with no limiting rate.

### Two missed-change certificates

Two additional close returns found around missed events give numerical seeds for periods 930 and 1,008. The [same interval Newton proof](step-closures.md#higher-returns) checks least period, exclusion of all proper divisors and two unstable multipliers in each case. The classifier is then rerun on enclosing boxes, with periodic wraparound. Here the incoming normalized previous phase is zero on both parities. The vote has respectively 22 and 21 disagreements per circuit.

| Period | Aligned parity zero changes | Other parity changes | Flags |
| --- | --- | --- | --- |
| 930 | 426 | 425 | None |
| 1,008 | 758, 920 | 761, 919 | 902 |

The 930-step circuit gives a paired phase change with no flag at any time. On the 1,008-step circuit the flag precedes the second change with 14 updates of lead. The first change is missed. Thus the warning is neither necessary nor sufficient in the full sparse map. The tests establish exact itineraries and timing. They do not identify a cause of band merging.

## Reproduction

Use Python 3.12 and python-flint 0.9.0. From the repository root run

```sh
python research/frontier/steps_phase.py
```

The verifier reconstructs all templates from the [certificate](../records/frontier-steps-sparse.json) and the existing short-cycle seeds, checks every join and independently encloses both longer counterexamples. Printed decimal summaries are not used in acceptance.
