# The Adamax crown and its exceptional basin

For [Case 847](adamax-geometry.md) a proper **connected compact attractor**
$`K`$ has a basin with one-dimensional complement in the three-dimensional
state space. Every initial state either hits a specified two-cycle in finite
time or approaches $`K`$. These outcomes are mutually exclusive.

The point $`O=(0,0,e)`$ belongs to $`K`$. There are homoclinic orbits
to $`O`$ following **every finite word** from the twelve [reset
strips](optimizer-closures.md#entropy-on-the-reset-sheets). The closure
of these excursions contains a compact chain-transitive subsystem of
entropy above **0.3485 nats per update**. Thus even a smaller attracting
set containing the fixed point must have positive entropy.

All **32,768** [volume starts](../results/adamax-geometry/approach/protocol.json)
approach $`K`$. They enter the two-dimensional global attractor by
step 129. The [portrait start](../results/adamax-geometry/render/analysis.json)
belongs to that global set after two updates and approaches $`K`$.
None of these autonomous inputs has a repeated state at any finite time.
The theorem does not assign a positive Lyapunov exponent to an individual
sample or identify its accumulation set with all of $`K`$.

[Portraits](../README.md) · [Global attraction](attraction-audit.md#two-scalar-optimizers) · [Area and finite entry](frontier-optimizer-sheets.md#area-and-finite-entry) · [Interval verifier](../research/frontier/optimizer_crown.py)

## An isolated period-two source on the sheets

In the nonnegative memory half-space the recurrence is

```math
M=bm+ax,\qquad U=\max(cu,|x|+e),\qquad X=x-s M/U,\qquad a=1-b.
```

Write $`F`$ for the autonomous map with $`s=1`$ and
$`R(x,m,u)=(-x,-m,u)`$ for the commuting reflection. Except for
the specific start replays and the connection from the two-cycle,
the proof allows changes of up to $`10^{-15}`$ in each coefficient
about the registered binary64 numbers

```math
(b,c,e)=(0.36351296468637884,\ 0.42910876222886146,\ 0.000005).
```

On the compact [global attractor](attraction-audit.md#two-scalar-optimizers)
$`A`$ every state lies on a bounded full orbit. Along those orbits

```math
|x|,\ |m|\le B_*=c/(c-b),\qquad u\le B_*+e<7.
```

Indeed $`M`$ is the infinite geometric average of the past positions
starting with $`x`$, and $`U`$ dominates their moduli weighted by
the corresponding powers of $`c`$. Thus $`|M|/U\le J=a/(1-b/c)`$.
The mean lag bound gives $`|M-x|\le bJ/a`$. If a maximum of
$`|X|`$ on $`A`$ exceeded $`J+bJ/a=B_*`$, its predecessor
would have $`|x|>bJ/a`$, the same sign as $`M`$. This is impossible
since a step toward zero either reduces the amplitude or overshoots
by at most $`J`$. Invariance gives the claimed bounds for both memories.

Set $`d=a/(2(1+b))`$. The two-cycle has points $`(Z,d)`$ and
its reflection, where

```math
Z=(d-e,-2d(d-e))^\mathsf{T},\qquad
B=\begin{pmatrix}1&0\\-0.029&0.639\end{pmatrix},\qquad \rho=0.0005.
```

Let $`V`$ be the union of the two closed reset regions defined by

```math
(x,m)^\mathsf{T}=\pm(Z+Bt),\qquad \|t\|_2\le\rho,\qquad cu\le |x|+e.
```

**Backward isolation.** On $`A`$, every predecessor of a point in
$`V`$ lies in the interior of $`V`$. The chart radius contracts by
a factor less than 0.99 going backward. Moreover $`A\cap V`$ consists
of exactly two closed disks, one graph over each projected disk.

Here is the proof. For a target in the positive chart write its coordinates
as $`(p,m,U)`$. Temporarily allow $`1\le s\le1.00000001`$
at each of the six preceding updates, with the old memory at most 7.
Since $`p<0.235`$, $`-m>0.108`$ and the preceding position is
$`p+sm/U`$ of modulus at most $`U`$, we have

```math
0.108\lt U(U+0.235),\qquad 0.22\lt U\le (p+e)/c<0.55.
```

If the last update was a memory step, including a tie, its incoming
memory was $`U/c`$. Invert by replacing

```math
x\leftarrow x+s m/u,\qquad
m\leftarrow(m-ax)/b,\qquad u\leftarrow u/c
```

in that order, starting at $`(p,m,U)`$. Before replacing $`u`$
on passes 2 through 6, the checker proves $`|x|+e<u`$. Thus these
too had to be memory steps. The resulting memory exceeds 7. The
verification divides $`[0.22,0.55]`$ into 33 equal parts and uses
the circumscribed chart square.

Hence the last step was a strict reset. A positive predecessor
position would require a quadratic root with discriminant
$`(p+e)^2+4sm<0`$. Thus its position is negative and

```math
U=\frac{e-p+\sqrt{(e-p)^2-4sm}}{2}.
```

This gives the unique memory on the graph. The reflected inverse
in projected coordinates is $`(U-e,(-m-a(U-e))/b)`$. At $`s=1`$
it fixes $`Z`$ and its chart derivative has Euclidean norm less
than 0.99 throughout the square. For the enlarged multiplier interval
the derivative with respect to $`s`$ in the chart has norm below 1.
Thus even with bias in that range the predecessor has radius at most
$`0.99\rho+10^{-8}<\rho`$, with strict reset.

Conversely every projected point of either disk admits unlimited
autonomous pullbacks by this formula, alternating the signs. The
strict reset at each target is checked using the reconstructed memory.
The resulting bounded histories show that the full graphs belong to
$`A`$. This also proves convergence backward to the two-cycle.

## A proper attractor and an exhaustive alternative

Take $`B_0=A\setminus\mathrm{int}\,V`$ and define

```math
K=\bigcap_{n\ge0}F^n B_0.
```

Backward isolation gives $`F B_0\subset A\setminus V`$. The set
$`B_0`$ is connected. Indeed removing the interiors of the two disks
leaves both boundary circles intact. In a separation of $`B_0`$ into
two disjoint closed sets, each circle would lie entirely on one side.
Restoring each closed disk to the side containing its boundary would
separate $`A`$, a contradiction. Nested compactness now gives compact
connected $`K`$, invariant with equality and disjoint from $`V`$.

To check attraction in the ambient space, compactness implies that
on some neighborhood of $`A`$ every predecessor of $`V`$ still lies
in $`\mathrm{int}\,V`$. Otherwise a sequence of counterexamples
converging to $`A`$ contradicts backward isolation. A sufficiently
small bounded neighborhood of $`K`$ avoids $`V`$ and stays near
$`A`$ forever. For late times this follows from uniform global
attraction on bounded sets, and for the finitely many early times
from continuity and invariance. Hence no such trajectory enters $`V`$.
Any limit along a sequence of starts there and times tending to infinity
has, for every $`n`$, an $`n`$-step predecessor in $`B_0`$ by taking
a convergent subsequence $`n`$ steps earlier. All such limits lie in
$`K`$, proving uniform attraction.

Every orbit eventually stays near $`A`$. From then on it either
avoids $`V`$ after some time, giving the same conclusion, or stays
in $`V`$ forever. In the latter case all sufficiently late memories
are below 7. The backward contraction over arbitrarily many steps
forces chart radius zero. One further reset gives exactly the
two-cycle.

The exceptional set has **Hausdorff dimension one**. To see the upper
bound, fix a finite time of hitting the cycle. Work backward between
successive resets, counting a tie as a reset. For any fixed projected
target and any fixed length $`k`$ from the preceding reset, the older
position and momentum are polynomials in $`1/U`$ by successive
inversions with denominators $`U,U/c,\ldots,U/c^{k-1}`$.
The required position at the reset is
$`\pm(U/c^{k-1}-e)`$. Equating these expressions gives a nonzero
polynomial equation after clearing powers of $`U`$, because only the
last expression grows linearly with $`U`$. Thus there are finitely many
older projected points at each stage. The first reset leaves only a
vertical memory interval free. Any initial memory-only segment pulls it
back by smooth inverse maps at positive memory. A segment with no reset
before the hit has at most one preimage per terminal point. Taking the
countable union over all hit times proves the bound. A vertical interval
at either cycle projection maps exactly onto the cycle, giving equality.

## Homoclinic excursions with arbitrary finite itineraries

Here a homoclinic orbit is a nonconstant full orbit tending to $`O`$
in both time directions. We construct such an orbit for every finite
sequence of the twelve [verified strip choices](optimizer-closures.md#entropy-on-the-reset-sheets).
Use the same reset chart $`(t,y)`$, $`|t|\le0.092`$,
$`|y|\le0.0092`$. A continuous path across its two $`t`$ faces
can be restricted to a subpath following any prescribed strip and
crossing again, after that strip's stated number of updates and possible
reflection. This is the intermediate value argument from the strip
proof. A crossing path at the input and a final path into the stable
side of $`O`$ therefore suffice.

### Entry from the fixed point

Let $`T=8.48\cdot10^{-7}`$ and $`\delta=5.86\cdot10^{-6}`$.
On $`0\le x\le T`$, $`-\delta x\le m\le0`$ and
$`0\le u\le x+e`$ the map $`RF`$ preserves both memory inequalities
and expands $`x`$ by a factor above $`10^5`$ for positive $`x`$.
Indeed $`M\ge(a-b\delta)x`$, and the new ratio of momentum modulus
to position is at most $`(T+e)/(1-(T+e)/(a-b\delta))<\delta`$.

Start with $`m=0,u=e`$ and vary $`x`$ from 0 to $`T`$. At each
step restrict the continuous image path up to its first crossing of
$`x=T`$. After any number of steps one may extract a path across

```math
5.18\cdot10^{-7}\le x\le8.48\cdot10^{-7},\qquad -5\cdot10^{-12}\le m\le0.
```

The checker verifies that six further autonomous updates cross the
chart. Both end faces pass strictly beyond their corresponding faces,
and the entire image satisfies the strict reset and $`y`$ bounds.
Alternating reflections in the preliminary steps simply chooses the
initial sign.

### Exit to the fixed point

After a chosen word, restrict the crossing to
$`0.055\le t\le0.068`$ and make four updates. The entire rectangle
reaches a strict reset at negative position. After reflection write
the projected coordinates as $`(P,m_0)`$, with $`0.16<P<0.225`$.
Seek alternating positions $`x_i=(-1)^i h_i`$ from this point,
where $`h_0=P`$, $`0\le h_i\le P\lambda^i`$ and $`\lambda=0.2`$.
Define

```math
U_1=P+e,\quad U_{i+1}=\max(cU_i,h_i+e),\qquad
G_i=\frac{bU_i h_{i-1}+U_{i+1}h_{i+1}}{a-bU_i-U_{i+1}}.
```

Writing the momentum as the position difference times the denominator
shows that the equations are $`h_i=G_i`$ for $`i\ge1`$ and

```math
D=m_0-\frac{U_1(P+G_1)-aP}{b}=0.
```

In the proposed box $`U_1\le w=0.225+e`$,
$`U_2=cU_1`$ and $`U_i\le v=cw`$ for $`i\ge2`$. The inequality
$`bw/\lambda+v\lambda<a-bw-v`$ shows that each update $`G_i`$
maps into its prescribed interval. On the left end face the checker
gives $`D>0`$, on the right $`D<0`$, using the whole range
$`0\le h_2\le0.04P`$.

Parametrize the exit path by $`r\in[0,1]`$, from left to right.
At finite depth $`N\ge2`$ use variables $`h_i/P`$ with
$`h_{N+1}=0`$. Update these variables by $`G_i/P`$ and update
$`r`$ by clipping $`r+D`$ to $`[0,1]`$. This continuous map of a
closed box to itself has a fixed point by Brouwer's theorem. The two
strict end signs force $`D=0`$. A diagonal limit as $`N`$ grows
gives an infinite forward trajectory tending to $`O`$ since
$`h_i\to0`$, $`U_i\to e`$ and the momenta vanish.

For a fixed word, now let the number of preliminary steps from the
fixed-point cone tend to infinity. Compactness and diagonal extraction
give a full orbit. With time zero at the cone exit, its position
modulus at depth $`j`$ into the past is at most $`T\,10^{-5j}`$.
The momentum bound and reset identity then give convergence to $`O`$
in the past. The finite itinerary survives by closed strip restrictions
and the uniform bounds at the stable end. The exit from the cone is
bounded away from zero, so this orbit is nonconstant.

### Consequences

The closure of the union of these full orbits and $`O`$ is compact
and invariant with equality. All the orbits lie in $`A`$ and avoid
$`V`$, since a visit there would force backward convergence to the
two-cycle. Thus the closure lies in $`K`$. It is chain transitive.
One can follow each excursion forward near $`O`$, make an arbitrarily
small jump to the distant past of any other excursion, and follow it
forward. Continuity extends such finite chains to the closure.

For different words of the same total return time, the first differing
strip gives uniform separation at a common time. The original
[weighted word count](optimizer-closures.md#entropy-on-the-reset-sheets)
therefore gives entropy above 0.3485 on this closure itself. Any
compact attracting set containing $`O`$ must contain all the excursions,
since arbitrarily long backward tails begin inside its uniformly
attracted neighborhood. The same holds for any attracting set meeting
the closure. Indeed a sufficiently fine chain starting on a compact
attracting set cannot travel a fixed distance from it. Choose a small
closed neighborhood attracted uniformly, a block length sending it
strictly into a smaller neighborhood, and use continuity over that finite
block to control the chain errors. The neighborhoods can be taken
arbitrarily small by stability, which follows from uniform attraction
and continuity over finite times.

At the exact binary parameters there is also a connection from the
two-cycle to $`O`$ for each finite word. The reset segment at
$`x=0.19`$, $`-0.222271\le m\le-0.222132`$ has 220 inverse
steps into the period-two disks and hence full prehistories approaching
the cycle. Seven forward updates cross the same chart. Use the same
strip and exit argument.

## Exact starts and bias correction

For the autonomous [volume sample](../results/adamax-geometry/approach/protocol.json)
and all 22 [signed cold starts](../results/adamax-geometry/cohorts/protocol.json)
the checker locates a strict reset outside $`V`$. It verifies 220
successive reflected inverse reset steps from the projected point
into the period-two disk. Hence the reset output is in $`A`$,
and its bounded prehistory has the same preceding projection outside
$`V`$. Backward isolation places the output in $`B_0`$. Membership
in $`B_0`$ holds by step 129 for the whole volume sample and by
step 118 for the signed cold starts. For the entire portrait box
of radius $`10^{-5}`$ the [earlier prehistory](frontier-optimizer-sheets.md#area-and-finite-entry)
starts from a reset at time one with $`x<-0.5`$, giving the same
conclusion from step two.

For the bias-corrected update $`s_t=1/(1-b^t)`$ the
[cold-start lag bound](adamax-structure.md#a-bound-for-cold-starts-when-the-first-memory-decays-faster)
keeps $`|x|\le B_*`$ once the position is in this range. Its
step and lag bounds apply even for larger initial positions. At
time 180 the checker proves $`|x|,u<6`$ for all 22 signed starts
and the [normalized library input](../results/adamax-geometry/upstream-long/protocol.json).
This last input uses the exact ratios of the stored binary initial
position and epsilon to the learning rate. Memory stays below 7 and
all further multipliers are in the allowed range. Time 190 lies
outside $`V`$. The six-step predecessor test therefore excludes
$`V`$ at every later time.

These bounded trajectories approach the corresponding autonomous
$`K`$. Every accumulation point has a bounded full autonomous
history outside $`\mathrm{int}\,V`$ by diagonal extraction, since
$`s_t\to1`$. The history lies in $`A`$, giving membership in
$`K`$. Switching off the correction after the registered warmup
gives the same conclusion.

## No exact repetition

For the autonomous binary inputs, the portrait, all 22 nonzero cold
starts and all 32,768 volume starts have **no repeated state at any
finite time**. The portrait also avoids the switching equality forever.
This allows asymptotic convergence to a periodic orbit.

All coordinates are rational. Let $`\nu`$ denote the exponent of two
in a nonzero rational, and write $`X,M,U`$ in this section only for
$`\nu(x),\nu(m),\nu(u)`$. We have
$`\nu(b)=\nu(a)=-32`$, $`\nu(c)=-54`$ and $`\nu(e)=-70`$.
Exact rational iteration for at most six steps verifies a seed with

```math
X<-70,\qquad M\lt X,\qquad S=X+U-M\le0,\qquad
D=2X-M\not\equiv0\pmod{32}.
```

At each such step $`M'=M-32`$. On a memory step $`U'=U-54`$,
so the valuation of the position increment exceeds $`X`$ by
$`22-S`$. Thus $`X'=X`$, $`S'=S-22`$, $`D'=D+32`$.
On a reset $`U'=X`$. The increment has valuation $`M-32-X`$,
different from $`X`$ since $`D\ne-32`$. This gives
$`X'=\min(X,M-32-X)`$, $`S'\le0`$ and $`D'=-|D+32|`$.
The inequalities persist on both branches. The strict decrease of
$`M`$ excludes even eventual periodicity.

For the portrait, step four has $`(X,M,U)=(-114,-184,-70)`$.
The odd unit of $`m`$, obtained by dividing by $`2^M`$ and
reducing modulo eight, is 5. Thereafter $`X-M\ge3`$ because
both candidate valuations for $`x'`$ exceed $`M'`$ by at least 3.
Since the unit of $`b`$ is 7, the momentum unit alternates between
5 and 3. Also $`D`$ stays divisible by four.

A first switch tie would require $`X-U=-54`$. The initial difference
$`-44`$ increases by 54 on every memory step, so a reset must first
occur. If a tie comes $`k\ge1`$ updates after the last reset input,
the difference immediately after that reset had to be $`-54k`$.
The reset formulas give $`D+32=54k`$ at its input, forcing $`k`$
even. Write $`u_*,m_*,x_*`$ for the reset output. The old position
has valuation higher than $`\nu(x_*)`$ by $`54k`$. Thus
$`m_*`$ has the odd unit of $`-x_* u_*`$ modulo eight. All
intervening memory steps preserve the position unit because their
increments have valuation at least 22 higher. At the tie
$`|x|+e=c^k u_*`$. The floor has strictly higher valuation by
at least 44, so the momentum unit would be the unit of
$`\pm c^k u_*^2`$, necessarily 1 or 7. This contradiction proves
strict branch selection throughout the portrait.

## Verification

Run `python research/frontier/optimizer_crown.py` with Python 3.12,
python-flint 0.9, NumPy and SciPy 1.17.0. The checker verifies the
input hash and recomputes all 12 strip crossings. For the two entry
paths and the four-step exit it uses centered derivative enclosures
with the same [switch bounds](../research/closures/optimizer_wings.py)
on the entire input box. These tests close with 69, 49 and 285 boxes
respectively. The period-two connection uses the
[moving frames](frontier-optimizer-sheets.md#verification) of the
inverse-sheet proof. Every start replay uses exact binary inputs
followed by real iteration enclosed with Arb.
