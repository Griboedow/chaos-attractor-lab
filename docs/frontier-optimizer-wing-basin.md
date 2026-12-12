# A separate attractor for the serrated wings

Adamax Case 4099 has at least **three disjoint attractors**. The two
[68-cycles](optimizer-closures.md#the-two-adamax-sinks) coexist with a
connected attracting set $`K`$ of Hausdorff dimension two. This third
set contains the [18-phase binary dynamics](frontier-optimizer-sheets.md#a-binary-shift-in-case-4099)
with two uniformly expanding directions. Its topological entropy exceeds
**0.077 nats per update**. The autonomous portrait trajectory belongs
to $`K`$ from step one onward.

All **32,768** registered volume starts can now be assigned to these
three basins. The proof uses the exact binary inputs followed by real
iteration. Seven assignments differ from what the floating-point
far-endpoint flag might suggest.

| Destination | Flagged far | Other starts | Total |
| --- | ---: | ---: | ---: |
| Wing attractor $`K`$ | 4 | 32,329 | **32,333** |
| Original 68-cycle | 218 | 1 | **219** |
| Reflected 68-cycle | 214 | 2 | **216** |
| Total | 436 | 32,332 | **32,768** |

For the wing basin the conclusion is convergence in distance to
$`K`$. Density there and the individual infinite-time exponents of
the sampled trajectories remain undetermined. The counts classify a
finite sample and give no certified basin probabilities.

[Portraits](../README.md) · [Study](adamax-geometry.md) · [Original finite exclusion](optimizer-closures.md#replay-of-the-outliers) · [Reset sheets](frontier-optimizer-sheets.md) · [Verifier](../research/frontier/optimizer_wing_basin.py)

## A section bounded by peak height

The trapping and entropy proofs cover all fixed parameters in the box

```math
|b-0.9|\le10^{-8},\qquad |c-0.5|\le10^{-8},\qquad |e-0.000005|\le10^{-8}.
```

Write $`a=1-b`$ and work on $`u\ge0`$ with

```math
M=bm+ax,\qquad U=\max(cu,|x|+e),\qquad X=x-s M/U.
```

The autonomous map $`F`$ uses $`s=1`$ and commutes with the reflection
$`R(x,m,u)=(-x,-m,u)`$. For the return lemma allow arbitrary choices
$`1\le s\le1.00000001`$ at successive updates.

Define $`L`$ by linear interpolation at $`r=j/20`$ using the listed
heights divided by $`10^5`$, in order from $`j=0`$ through $`20`$.

```math
\begin{gathered}
85894,\ 85223,\ 84846,\ 84479,\ 83810,\ 83037,\ 82262,\\
81265,\ 80087,\ 78663,\ 78498,\ 78797,\ 82038,\ 86608,\\
90374,\ 89034,\ 88812,\ 88129,\ 87364,\ 86579,\ 85894.
\end{gathered}
```

A negative peak belongs to $`D`$ when

```math
x=-P,\qquad m=\frac{aPr}{b},\qquad
0\le r\le1,\qquad L(r)\le P\le3,\qquad 0\le u\le1.5P.
```

The lower cutoff depends on the phase of the momentum reversal.
It lies strictly between 0.78 and 0.91. Every point in the section
takes a strict reset with $`U=P+e`$.

**Return lemma.** Every point in $`D`$ reaches $`RD`$ within 13
updates. At the positive peak all height and upper memory bounds
are strict. The reversed statement follows by symmetry.

The [interval proof](../research/frontier/optimizer_wing_basin.py)
starts with the rectangle $`[0.75,3]\times[0,1]`$ in $`P,r`$.
Discard a box only when it lies strictly below the boundary. The first
momentum equals $`-aP(1-r)`$. Starting after that update, advance
while the momentum remains negative. Whenever the next momentum
$`M`$ might be nonnegative, the current state might be the positive
peak. Verify

```math
0.78\lt x\lt 3,\qquad u<1.5x,\qquad x>L(-bm/(ax)).
```

Indeed $`m\le0`$ and $`M\ge0`$ put the argument in $`[0,1]`$.
The checker can skip the last comparison when $`x>0.91`$.
It encloses $`L`$ by taking the hull of all possibly touched affine
pieces, evaluated on the whole argument interval. If still-negative
momenta are possible, retain that part by replacing $`M`$ with
$`\min(M,0)`$ in the enclosure before continuing. Failure of any
bound or of the time limit requires subdivision in $`P`$ or $`r`$.
The proof closes after 412,129 boxes including subdivisions.

At an exact zero of the new momentum, the next position repeats
the peak height, $`u`$ resets to $`x+e`$, and the momentum after
that is strictly positive. Both equal-height peaks have strict
margins because $`L(0)=L(1)`$. The momentum immediately before
this turn is strictly negative. Consequently each start has a
neighborhood reaching the opposite section within bounded time.
Continuity gives entry at the same turn in the strict case and at
one of two consecutive times at a tie.

## Compactness and neighborhood attraction

Use the autonomous map and put

```math
E=\bigcup_{j=0}^{12}F^j(D\cup RD),\qquad K=\bigcap_{n\ge0}F^n E.
```

The return lemma gives $`F E\subset E`$. Both sections are compact
and path connected. Each meets its own image by taking $`r=1`$,
after which $`r=0`$, with the same height. By forward invariance we may include the
thirteenth images without enlarging the union. Consecutive images
of each section intersect, and a return links those two chains.
Hence $`E`$ is connected. Nested
compactness gives nonempty compact connected $`K`$, invariant
with equality and uniformly attracting $`E`$.

Every point of $`E`$ reaches one of the peak sections by the
bounded returns, and then has a neighborhood entering a section
by the strict margins above. Continuity pulls these neighborhoods
back for the finite initial segment. A finite cover of $`K`$ thus
gives a neighborhood attracted uniformly. Every point of $`K`$
visits $`|x|>0.78`$ repeatedly. At the exact binary parameters the
136 certified cycle enclosures all have $`|x|<0.716`$, so neither
cycle meets $`K`$. The fixed point is excluded as well.

## The expanding subsystem lies inside

The [reset polygon](frontier-optimizer-sheets.md#a-binary-shift-in-case-4099)
and both inverse branches pass the same derivative, strict inclusion
and switching tests over the entire parameter box. The two words close
on 1,082 and 4,034 interval boxes. The second update from any projected
reset in the polygon reaches $`D`$ with $`1.94<P<2.22`$. To check
this, enclose its chart in
$`[-0.118,0.068]\times[-0.180,0.054]`$ using the four axis facets
and advance that whole box twice, starting with $`u=0`$.

In consequence every point of the reset output patch has prehistories
of arbitrary length visiting $`D\cup RD`$. For example, repeat the
first inverse word and alternate reflections. These histories give
membership in every $`F^n E`$ by forward invariance. Therefore $`K`$
contains the whole patch, including the coded Cantor set and all
its phases. This proves positive area and the entropy claim.
The [finite-sheet upper bound](adamax-structure.md#every-autonomous-limit-set-lies-on-finitely-many-sheets)
applies to $`K`$ by compactness and equality invariance, giving
finite area and dimension exactly two.

At the exact binary parameters the [99-symbol inverse word](frontier-optimizer-sheets.md#area-and-finite-entry)
takes the projected start box into this polygon. The entire reset
output from the box of radius $`10^{-5}`$ around the portrait start
thus belongs to $`K`$. Over the whole parameter box the same initial
box already lies in $`D`$, proving attraction there too.

## Bias correction

For the real bias-corrected update $`s_t=1/(1-b^t)`$ at step
$`t\ge1`$, the allowed multiplier bounds hold from step 181 onward.
A trajectory reaching either section at a time at least 180 stays
bounded by compactness of the sections, bounded return times and
continuity. It approaches the corresponding autonomous $`K`$.
Indeed, for each fixed $`n`$ and late time $`t`$, take a section
visit between times $`t-n-12`$ and $`t-n`$. Along a subsequence
the offset is constant and the section point converges. Since the
multipliers tend to one, each limit point of the trajectory lies in
$`F^n E`$. Intersect over $`n`$. The argument also covers switching
off bias correction after the registered warmup.

All [22 signed cold starts](../results/adamax-geometry/cohorts/protocol.json)
with zero memories enter a section by step 163 for the autonomous
recurrence. With bias retained, each has a certified visit between
steps 180 and 186. The [normalized library input](../results/adamax-geometry/upstream-long/protocol.json)
using exact ratios of the stored binary values of initial position,
epsilon and learning rate enters at step 184 with bias. Its own
normalized floor lies inside the parameter box. These claims concern
real recurrences at the specified inputs. The separate zero start
remains fixed.

## Exact volume sample

The [checker](../research/frontier/optimizer_wing_basin.py) regenerates
the [Sobol coordinates](../results/adamax-geometry/approach/protocol.json)
with SciPy 1.17.0, verifies their SHA-256 and promotes all coordinates
to their exact binary values. It verifies every input individually,
with the autonomous binary coefficients. The 32,333 wing starts
reach a section by step 688. In particular the four previously unresolved
indices reach it as follows.

| Zero-based index | Certified visit |
| ---: | ---: |
| 8399 | 476 |
| 18753 | 437 |
| 28465 | 407 |
| 29966 | 376 |

The checker repeats the [432 earlier basin certificates](optimizer-closures.md#replay-of-the-outliers).
Three more inputs enter the same contraction boxes. Index 10534
enters the original box at step 8275. Indices 12071 and 18823 enter
the reflected box at steps 4375 and 4308 respectively. Their
accumulation sets are exactly the indicated cycles.

Run `python research/frontier/optimizer_wing_basin.py` from the repository
root with Python 3.12, python-flint 0.9, NumPy and SciPy 1.17.0.
