# Optimizer attractors and exact starts

Smooth Yogi Case 2850 has a two-component attractor with entropy above
**0.38 nats per update**. Applying bias correction from the very same cold
start leads to a fixed point. Adamax Case 4099 has at least two distinct
attracting cycles of least period 68. Four sign-Yogi cases exclude every
connected attracting set and every attracting pair of reflected connected
wings. All five sign-Yogi portrait starts avoid exact ties and exact returns
forever.

[Portraits](../README.md) · [Definition of attraction](attraction-extensions.md) · [Bias](#switching-the-bias-correction) · [Adamax](#the-two-adamax-sinks) · [Sign changes](#switching-obstruction) · [Arithmetic](#no-exact-state-repeats)

We study real recurrences. An **exact binary input** means the rational
number represented by the registered binary64 value, followed by exact
real iteration. The statements concern the normalized coordinates in the
[registry](../records/portrait-equations.json). A finite precision replay
can follow a different itinerary. Every assertion of attraction uses compact
invariance with equality and uniform attraction of a neighborhood. Attraction
of a specified start means that its distance to that set tends to zero.
Identifying the entire set with a single orbit's accumulation set requires
a separate proof.

Write $`a=1-b,\ g=1-c`$. The two autonomous Yogi maps on $`v\ge0`$ are

```math
M=bm+ax,\qquad V=v-gT x^2,\qquad
F(x,m,v)=\left(x-\frac M{\sqrt V+e},M,V\right),
\qquad T=\tanh(k(v-x^2))\ \text{or}\ \mathrm{sgn}(v-x^2).
```

Here $`\mathrm{sgn}(0)=0`$. Reflection $`R(x,m,v)=(-x,-m,v)`$
commutes with both maps. The unbounded fixed ray $`x=m=0`$ excludes
global compact attraction. In fact no compact attracting set meets the
ray. Its intersection would be closed and relatively open on the ray,
since every fixed point in the attracted neighborhood must already belong
to the set.

## The folded ribbons

For [Case 2850](../results/yogi-tanh/render/analysis.json), the following
proof covers every independent parameter perturbation of at most
$`10^{-6}`$ around the listed decimals

```math
(b,c,e,k)=(0.05067918724846095,\ 0.39045379066839814,
0.00122058437219709,\ 15.279463603263238).
```

The [verifier](../research/closures/optimizer_ribbons.py) uses the folded map
$`G=RF`$. On the positive wing put $`d=\sqrt v+e`$ and use the chart

```math
p=\frac{-m}{-m/d-x},\qquad r=-m/x=\frac{pd}{p-d},\qquad
p'=a-br,\qquad G(x,m,v)=\left(x\left(\frac{p'}{\sqrt V+e}-1\right),-p'x,V\right).
```

Indeed the new denominator in the definition of $`p`$ is the old $`x`$.
Restrict to $`x>0`$, $`d<p`$ and $`0.83\le p\le0.98`$. Use closed
grid cells of widths $`1/900,1/1800`$ in $`x,v`$, each crossed with
the whole $`p`$ interval. Start with the cells covering
$`[0.419,0.481]\times[0.179,0.224]`$. This seed contains the portrait
start and the second iterate of **every** $`(0.73,0,v_0)`$ with
$`0\le v_0\le10^{-6}`$, including both decimal and binary interpretations
of the listed start coordinates.

For each cell the ratio $`r`$ increases with $`d`$ and decreases with
$`p`$. Its endpoint bounds give $`0.83<p'<0.98`$. Enclose the activation
by monotonicity. Add an arbitrary error of size at most $`10^{-8}`$ to
$`V`$, intersect this enclosure with each touched grid row and recompute
the new $`x`$ over that intersection. Allow an independent error of
$`10^{-8}`$ in this last coordinate. Insert all touched cells into the
queue once. The errors include a neighborhood in the two coordinates,
since the shear that recomputes $`x`$ is continuous at positive $`V`$.
Thus every true image lies strictly in the interior, even at grid lines.

The queue closes with **60,330** face-connected cells, with lower-corner
indices in $`[80,545]\times[168,600]`$. All satisfy $`d<0.83`$.
Their compact connected union $`W`$ obeys $`GW\subset\mathrm{int}W`$.
Consequently $`K=\bigcap_{n\ge0}G^n W`$ is a nonempty connected attractor
for $`G`$ by [nested compactness](attraction-extensions.md). For $`F`$,
$`K\cup RK`$ is an attractor with **exactly two** components exchanged at
each step. The two components are separated by the gap around $`x=0`$.
Every accumulation point of each specified orbit lies in this union.

### Two crossing times

In physical coordinates use $`Z+B(u,y,z)^\mathsf{T}`$ with

```math
Z=(0.450545,-0.407081,0.202991)^\mathsf{T},\qquad
B=\begin{pmatrix}1&0.0299&0.6783\\0.2534&1&0\\-0.5862&0&1\end{pmatrix}.
```

The block $`H=[-0.026,0.026]\times[-0.005,0.017]\times[-0.0055,0.003]`$
lies in the seed. For each of the following restrictions of its first
coordinate, the verifier bounds the indicated iterate on both end faces.
On the whole strip whenever $`|u'|\le0.026`$, the other two image
coordinates lie strictly inside their respective intervals of $`H`$.

| Iterate | Strip in $`u`$ | Left image $`u'`$ | Right image $`u'`$ |
| --- | --- | --- | --- |
| $`G`$ | $`[-0.008,0.008]`$ | $`>0.026`$ | $`<-0.026`$ |
| $`G^3`$ | $`[0.018,0.025]`$ | $`<-0.026`$ | $`>0.026`$ |

For a subdivided box with local deviations $`\Delta`$ from its center,
advance the physical center $`z_t`$ and enclose the derivative from the
original local coordinates by

```math
L_0=B,\qquad L_{t+1}=DG(z_t+L_t\Delta)L_t.
```

The mean value bound gives the stated box at each step. The derivative
uses $`Q=kg(1-T^2)x^2`$, $`V_x=2x(Q-gT)`$ and $`V_v=1-Q`$.
Transform the final center and derivative by $`B^{-1}`$. Subdivision
weights only choose a direction to bisect. All tests use interval bounds.

A continuous path across $`H`$ contains a subpath crossing either chosen
strip. Its image has a subpath crossing $`H`$, by taking the last hit of
the near face before the first hit of the far face. Repetition realizes
every finite word with letters of costs 1 and 3. Prepend arbitrarily many
cost-1 letters. The points at the ends of those prefixes lie in successively
deeper images of $`W`$. A convergent subsequence realizes the desired word
on $`K`$ by continuity and closedness of the strips.

Two distinct words of total cost $`n`$ separate at their first mismatch
by a fixed positive strip gap before time $`n`$. Reflection is an isometry,
so the same separation works for $`F`$. The counts satisfy
$`N_n=N_{n-1}+N_{n-3}`$ for $`n\ge3`$, with $`N_0=N_1=N_2=1`$.
Induction gives growth at least a constant times $`\lambda^n`$ for
$`\lambda^3=\lambda^2+1`$, $`\lambda>1.465`$. Hence the entropy of
the attracting set exceeds $`0.38`$ nats per update. This lower bound
makes no statistical claim about the portrait orbit.

## Switching the bias correction

For the real recurrences with the registered bias corrections, replace the
denominator in the $`x`$ update at step $`t\ge1`$ by

```math
D_t=(\sqrt V+e)\frac{1-b^t}{\sqrt{1-c^t}}
\quad\text{(smooth, TensorFlow Addons)},\qquad
D_t=\left(\sqrt{\frac{V}{1-c^t}}+e\right)(1-b^t)
\quad\text{(sign, Optax)}.
```

The [tail verifier](../research/closures/optimizer_cold.py) proves
$`(x_t,m_t,v_t)\to(0,0,v_\infty)`$ with $`0.268<v_\infty<0.270`$
for both of the following inputs.

* [Smooth Case 2850](../results/yogi-tanh/upstream/analysis.json) uses the
  coordinatewise hull of the scout and effective parameters and the same
  $`(0.73,0,v_0)`$, $`0\le v_0\le10^{-6}`$, as above. This includes
  $`10^{-5}/k`$ and the archived cold start $`v_0=6.544732367348481\cdot10^{-7}`$.
  The library replay recorded $`v=0.2687027981061488`$. The bound for the
  exact recurrence is independent of this observation.
* [Sign Case 44](../results/yogi-geometry/upstream02/protocol.json) uses
  $`(0.73,0.0001,0.01)`$ and the hull with the archived normalized start.
  Both cases include the binary and decimal readings of the inputs.

Use $`r=\max(|x|,|m|/1.1)`$, $`\rho=0.0035`$ and $`q=0.96`$.
After 12 interval steps, subdividing the smooth initial $`v`$ range into
1,024 pieces, the bounds are

```math
r<\rho,\qquad 0.268+\frac{\rho^2}{1-q^2}\lt v<0.270.
```

As long as $`r\le\rho`$ and $`v>0.268`$, the accumulator decreases
by at most $`x^2`$. Provided $`V`$ remains in the same band,
$`(\sqrt{0.268}+e)(1-b^{13})\le D_t\le(\sqrt{0.270}+e)/\sqrt{1-c^{13}}<a`$.
The two weighted absolute row sums $`(a+1.1b)/D_t-1`$ and
$`(a+1.1b)/1.1`$ are below $`q`$. Inductively the total loss up to
and including each next update is at most $`\rho^2/(1-q^2)`$, closing
the bound on $`V`$. Monotonicity then gives the limit. In Case 2850,
bias correction alone therefore changes the destination of the same start.

### The boundary start

[Case 7591](../results/yogi-geometry/boundary-audit/analysis.json) uses
the autonomous sign recurrence at the Case 7590 parameters. For its exact
binary input, $`x_0=`$ `0.73`, $`m_0=0`$, $`v_0=`$ `0.5328999999999999`,
the first test has $`v_0<x_0^2`$. Rounding the square before comparison
can change that test. The exact orbit converges to the fixed ray with
**$`0.0280522<v_\infty<0.0280523`$**.

Let $`l,h`$ be the two endpoints, $`\rho=10^{-9}`$, $`q=0.75`$ and
use the maximum norm of $`(x,4m)`$. After 200 interval steps the norm
is below $`\rho`$ and $`l+20\rho^2/(1-q^2)<v<h`$. For any sequence
of $`D\in[\sqrt l+e,\sqrt h+e]`$ the products of the matrices

```math
\begin{pmatrix}1-a/D&-b/(4D)\\4a&b\end{pmatrix}
```

have maximum row sum below 2 for lengths 1 through 4 and below $`q`$
at length 5, checked by interval multiplication. Within block $`j`$,
counted from zero, the norm stays below $`2\rho q^j`$, so the total
decrease of $`v`$ is bounded by $`20\rho^2 q^{2j}`$. As before the
current bound on $`x`$ already controls the next $`V`$ before the
matrix is applied. Summation proves the induction and convergence.

## The two Adamax sinks

For [Case 4099](../results/adamax-geometry/outlier-analysis/cycle.npz)
take the exact binary parameters $`(b,c,e)`$ from `(0.9,0.5,5e-6)`.
The real update is $`M=bm+ax`$, $`U=\max(cu,|x|+e)`$,
$`F(x,m,u)=(x-M/U,M,U)`$. There are **two disjoint attracting
cycles of least period 68** related by reflection. Each phase is within
$`5\cdot10^{-6}`$ in maximum norm of the corresponding registered
phase or its reflection.

The [certificate](../research/closures/optimizer_adamax.py) uses the box
$`Z+B[-10^{-6},10^{-6}]^3`$ with

```math
Z=\begin{pmatrix}0.6676113943185321\\0.03448240294376897\\0.7157902850043487\end{pmatrix},
\qquad
B=\begin{pmatrix}
0&-0.24535722&-0.43427209\\
0&-0.47149213&-0.32959591\\
1&-0.84705077&-0.83831634
\end{pmatrix}.
```

Set $`B_0=B_{68}=B`$. Intermediate frames are proposed by rounded QR,
then treated as exact binary inputs with interval inverses. With
$`H=[-10^{-6},10^{-6}]^3`$, advance the center $`z_i=F^i(Z)`$
and the local derivative enclosure from $`L_0=I`$ by

```math
P_i=z_i+B_i L_i H,\qquad L_{i+1}=B_{i+1}^{-1}DF(P_i)B_i L_i.
```

The mean value bound puts each phase in $`P_i`$. On each box the
branches have a gap greater than $`10^{-4}`$ and any reset branch
has fixed nonzero sign of $`x`$. The verifier gives
$`\|B^{-1}(z_{68}-Z)\|_\infty<10^{-12}`$ and
$`\|L_{68}\|_\infty<0.9`$. The return is a strict contraction into
the initial box. Its unique fixed point gives an attracting cycle,
since neighborhoods of all its phases enter that box by continuity.
The 68 phase boxes and all their reflections are pairwise disjoint,
which proves both least period and distinctness.

### Replay of the outliers

The [approach protocol](../results/adamax-geometry/approach/protocol.json)
and the [436 far indices](../results/adamax-geometry/outlier-analysis/analysis.json)
specify the zero-based scrambled Sobol sample. Regenerate it with SciPy
1.17.0, seed 2026110125. The verifier checks the SHA-256 of the entire
regenerated input subset before promoting its coordinates to exact binary
values. The [entry table](../records/optimizer-adamax-entries.json) gives
a certified visit time to the initial box, positive for the original
orientation and negative for the reflection. The checks use a separate
interval replay from step zero for each input.

| Exact conclusion | Count |
| --- | ---: |
| Converges to the original 68-cycle | 218 |
| Converges to the reflected 68-cycle | 214 |
| Separated through step 16,384 | 4 |

For the first 432 starts, certified entry occurs by step 10,240. Their
accumulation sets are exactly their respective cycles. Zero entries
correspond to indices **8399, 18753, 28465, 29966**. For each of these,
at every step from 1 through 16,384 the distance in maximum norm to
each of the 136 true phases exceeds $`0.0005`$, and at step 2,048
it exceeds $`0.05`$. The [separate wing-basin proof](frontier-optimizer-wing-basin.md) now places all four of these starts in the third basin.

## Entropy on the reset sheets

Both [Adamax portraits](../results/adamax-geometry/render/analysis.json)
have a [global attractor](attraction-audit.md#two-scalar-optimizers)
containing a positive-entropy subsystem. The following bounds hold for
both decimal and exact binary interpretations of the coefficients.
The subsystems need not themselves attract the illustrated starts.

| Case | Return lengths including multiplicities | Entropy in nats per update |
| --- | --- | ---: |
| 847 | 3, 5, 7, 7, 8, 9, 9, 9, 10, 10, 10, 12 | $`>0.3485`$ |
| 4099 | 12, 29, 29 | $`>0.05089`$ |

Use reset sections $`cu\le |x|+e`$ over $`(x,m)^\mathsf{T}=Z+B(t,y)^\mathsf{T}`$
with $`|t|\le R`$, $`|y|\le H`$. The centers, bases and half-widths are

```math
\begin{aligned}
Z_{847}&=(0.18184909,-0.01266914)^\mathsf{T},&
B_{847}&=\begin{pmatrix}-0.97489764&-0.97078355\\0.22265351&-0.23995686\end{pmatrix},&
(R,H)&=(0.092,0.0092),\\
Z_{4099}&=(-0.69073188,-0.04092324)^\mathsf{T},&
B_{4099}&=\begin{pmatrix}-0.99910242&-0.60097523\\0.0423598&-0.79926765\end{pmatrix},&
(R,H)&=(0.039,0.006).
\end{aligned}
```

The [verifier](../research/closures/optimizer_wings.py) lists the disjoint
strips restricting $`t`$, a duration $`k`$, an orientation $`r=\pm1`$
and the sign at the left face. The first update forgets the initial
$`u`$, so use $`u=0`$ to evaluate the return. After $`k`$ updates
multiply the first two coordinates by $`r`$. The end faces land strictly
beyond opposite $`t`$ faces. Wherever $`|t'|\le R`$, the new point
satisfies $`|y'|\lt H`$ and the strict reset test. In Case 4099 the
entire section and its reflection avoid both certified 68-cycles, as
checked against the phase enclosures above.

To enclose a return use the same moving frames as in the contraction
test, with two initial derivative columns. If a box meets a branch cut,
enclose both choices of $`U`$, allowing slopes
$`U_x\in[-1,1]`$, $`U_u\in[0,c]`$. On a segment of initial points
each iterate is piecewise rational with finitely many pieces, since
each step uses maxima, absolute values and positive denominators.
The derivatives along each piece are bounded by these interval products,
including a piece confined to a cut where either formula agrees along
the segment. Integrating along the segment justifies the centered bound
across the cuts.

The [path argument](#two-crossing-times) now realizes every word.
The orientation accumulated at a visit depends only on the common prefix
because reflection commutes with the map. A mismatch separates the true
orbits by at least the minimum physical gap between the strips. Prepend
arbitrarily many visits, choosing the starting reflection to cancel their
orientation. The sections are bounded and the global attractor attracts
bounded sets, so compactness realizes the same words on that attractor.
Two-sided codes also follow by compactness, with at most 29 updates
between visits in Case 4099. In particular these coded orbits cannot
converge to either 68-cycle.

For any $`h`$ with $`\sum_i\exp(-h k_i)>1`$, the weight
$`\exp(-hn)`$ summed over all words of total duration $`n`$ and then
over all $`n`$ diverges by the geometric series over word lengths.
Consequently the limsup exponential rate in total duration is at least
$`h`$. The strict inequality checked at each displayed bound persists
for slightly larger $`h`$.

## Switching obstruction

For sign Yogi define $`\sigma=v-x^2`$. Call a trajectory regular when it
never meets $`\sigma=0`$. For Cases **44, 7590, 4214 and 125** there
is **no connected compact attracting set and no attracting union of a
connected set and its reflection**. Moreover, every regular trajectory
attracted to any compact attracting set must eventually have a periodic
sequence of switch signs, with both signs present.

Let $`K`$ be such an attracting set. It avoids the fixed ray. It also
avoids $`v=0`$, since $`V=0`$ forces $`x=v=0`$. To see why this
last assertion excludes every such point of $`K`$, take two successive
preimages in $`K`$. The earlier preimage has $`x=v=0`$ and must map
to another point with $`x=0`$. This forces $`m=0`$, a contradiction.

For $`c<1/2`$ there cannot be bounded points tending in distance to
$`K`$ with $`\sigma\to0^+`$ whose images also tend in distance to
$`K`$. Otherwise take a converging subsequence. Its limiting image
has $`V=c x^2`$, $`x\ne0`$. Any predecessor of that image must
have the same old $`x=X+M/(\sqrt V+e)`$ and $`m=(M-ax)/b`$.
The upper branch would require $`v=x^2`$ in a strict branch.
The equality branch gives $`V=x^2`$. The lower branch would require
$`v=(2c-1)x^2<0`$. This contradicts surjectivity on $`K`$.

Thus a uniform positive gap above the switch holds on $`K`$ and on
all sufficiently late images of a uniformly attracted neighborhood.
Connectedness forces $`K`$ entirely above the switch or entirely in
$`\sigma\le0`$. The conclusion also holds for a connected pair related
by reflection because $`\sigma`$ is unchanged. In the first case $`v`$
decreases along every orbit in $`K`$ and the telescoping sum gives
$`x\to0`$, hence $`m\to0`$, contradicting exclusion of the fixed ray.
In the second case every regular orbit in the neighborhood must eventually
use only the lower branch by the gap. Then $`v`$ increases by at least
$`g x^2\ge g v`$ at each step, impossible near $`K`$. Regular points
exist in every open box at positive $`v`$. On each strict branch the
map is a local diffeomorphism of determinant $`b`$ by the three successive
updates of $`m,v,x`$. Thus first-hit preimages of the switch form a
countable union of null sets.

For the periodicity assertion choose a finite union of open boxes $`W`$
around $`K`$ inside the attracted neighborhood with $`v>0`$. Let $`N`$
be a common time after which the positive gap holds on every image.
The starts in $`W`$ with strict branches for the first $`N`$ updates
form an open semialgebraic set, with finitely many connected components.
Each component maps after $`N`$ steps onto an open connected set.
This image avoids the switch, since an open neighborhood of any switch
point contains points in the forbidden gap. The next image is again open
and connected. Induction therefore gives just one infinite sign suffix
per component. Every sufficiently late tail of a regular attracted orbit
starts in $`W`$, so only finitely many infinite suffixes occur. Two
must coincide, proving eventual periodicity. The preceding monotonicity
arguments exclude constant tails.

**Case 670** has $`1/2<c<2/3`$. The same positive-side obstruction
holds at any limiting contact with $`xm\ge0`$. Indeed the only possible
predecessor of the limiting image would have $`v_*=(2c-1)x^2>0`$.
Its own predecessor has position $`x_*=x+m/(\sqrt{v_*}+e)`$ and
must satisfy $`v_*\ge\min(c,1-c)x_*^2`$ on any branch. This contradicts
$`|x_*|\ge|x|`$ and $`2c-1<\min(c,1-c)`$. Contacts with $`xm<0`$
require a separate argument.

## No exact state repeats

For **all five sign portraits**, with exact binary inputs from the
[registry](../records/portrait-equations.json), the real trajectory never
hits a tie and no two states are equal. Thus the regularity hypothesis
above holds for the actual portrait starts. This excludes finite-time
capture into a cycle. It allows asymptotic convergence to a cycle, and
a periodic sign itinerary need not be a periodic state trajectory.

All coordinates at finite times are algebraic. Use an
[extension of the 2-adic valuation, section 6](https://math.stanford.edu/~conrad/154Page/handouts/ostrowski.pdf#page=14)
to the algebraic closure, normalized by $`\nu(2)=1`$ and
$`\nu(0)=+\infty`$. Denote the valuations of $`b,c,e,x_n,m_n,v_n`$ by
$`B,C,E,X_n,M_n,V_n`$. Addition of terms with unequal valuations takes
the smaller valuation. Both $`B,C`$ are negative, so $`1-b,1-c`$
have valuations $`B,C`$ as well. The [finite verifier](../research/closures/optimizer_switch.py)
checks the input valuations, initial real signs by intervals, and the
arithmetic inequalities below.

| Case | Initial signs | $`(B,C,E)`$ | $`(X_0,M_0,V_0)`$ | $`(X_2,M_2,V_2)`$ |
| --- | --- | --- | --- | --- |
| 44 | `+-++` | (−55,−54,−55) | (−54,−53,−54) | (−96.5,−164,−135) |
| 7590 | `-+` | (−51,−52,−72) | (−55,−56,−58) | (−86,−158,−132) |
| 4214 | `--` | (−51,−53,−66) | (−54,−56,−57) | (−78,−158,−160) |
| 125 | `++` | (−51,−56,−66) | (−55,−57,−56) | (−76.5,−159,−165) |
| 670 | `++` | (−52,−53,−66) | (−55,−58,−49) | (−81,−162,−162) |

In each case $`M_1=B+\min(M_0,X_0)`$, $`V_1=C+2X_0`$ and
$`\delta_1=\nu(x_1-x_0)=M_1-V_1/2>X_0+1`$. Hence $`X_1=X_0`$.
For equal first signs, $`\nu(x_1^2+x_0^2)=2X_0+1`$ gives
$`V_2=V_1+1`$. For opposite signs the difference of squares gives
$`V_2=C+1+X_0+\delta_1`$. In either case the old $`v_0`$ has larger
valuation. Then $`M_2=M_1+B`$ and $`X_2=M_2-\min(E,V_2/2)`$.

### Four alternating valuation patterns

For all rows except Case 44, from $`n=2`$ onward the strict minima
at each step, assuming a nonzero sign, give

```math
M_{n+1}=M_n+B,\qquad V_{n+1}=C+2X_n,\qquad
X_{n+1}=M_{n+1}-V_{n+1}/2.
```

| Case | $`(X_3,M_3,V_3)`$ | $`(X_4,M_4,V_4)`$ |
| --- | --- | --- |
| 7590 | (−97,−209,−224) | (−137,−260,−246) |
| 4214 | (−104.5,−209,−209) | (−129,−260,−262) |
| 125 | (−105.5,−210,−209) | (−127.5,−261,−267) |
| 670 | (−106.5,−214,−215) | (−133,−266,−266) |

From step 3 the triples shift by $`(B,2B,2B)`$ every two steps.
Indeed this shift preserves or strengthens $`M_n<X_n`$,
$`V_n>C+2X_n`$, $`E>(C+2X_n)/2`$ and the strict dominance of the
new increment in $`x`$. The only possible ties $`V_n=2X_n`$ are
odd steps of Case 4214 and even steps of Case 670, starting at step 2
or later.

To exclude them write $`f\sim h`$ for $`\nu(f/h-1)\ge10`$.
Let $`U_n=v_n/m_n`$ and $`W=2(1-c)x_0^2/(b m_1)`$. For these two
cases $`U_2\sim\pm W`$ since $`\delta_1-X_0\ge26`$,
$`V_0-V_2\ge100`$ and $`X_1-M_1\ge53`$. At every step $`n\ge2`$,

```math
x_n\sim -m_n/\sqrt{v_n},\qquad
U_{n+1}\sim\pm\frac{1-c}{b U_n},\qquad
v_n/x_n^2\sim U_n^2.
```

The first estimate uses $`E-V_n/2\ge14`$ and $`X_{n-1}-X_n\ge24`$.
The second follows for either strict sign from $`V_n-C-2X_n\ge49`$
and $`X_n-M_n\ge80`$. Inverting and multiplying preserve this
relative precision. At a possible tie, $`U_n^2`$ is therefore equivalent
to $`((1-c)/(bW))^2`$ for Case 4214 or $`W^2`$ for Case 670.
Exact rational evaluation gives valuation 9 or 3 respectively for the
difference of these quantities from 1. Neither reaches 10. Thus no first
tie is possible, closing the induction.

### The remaining cancellation in Case 44

Here $`X_3=-96.5`$, $`M_3=-219`$, $`V_3=-247`$ and
$`\nu(x_3-x_2)=-95.5=X_2+1`$. The two equal signs at steps 2 and 3
give $`\nu(x_2^2+x_3^2)=2X_2+1`$, so the step-4 triple is
$`(-151,-274,-246)`$. After dividing each entry of the state by
2 to the power of its valuation, each unit has residue 1. To check this,
the rational inputs have unit residue 1. The leading term of $`v_1`$
has residue 1, hence so does its normalized square root in characteristic
two. The leading term in the step-2 difference of squares is
$`2x_0(x_1-x_0)`$. Thus the normalized $`v_2`$ and $`x_2^2`$ have
residue 1. The step-4 sum of squares is led by $`2x_2^2`$. The dominant
terms for $`m_4`$ and $`x_4`$ then give the same residue.

Inductively for $`n=4+2j`$ the triple is
$`(-151-55j,-274-110j,-246-110j)`$ with all three residues 1.
Then $`V_{n+1}=-356-110j`$, $`M_{n+1}=-329-110j`$. The increment
has valuation $`X_n`$ and normalized residue 1. Cancellation implies
$`X_{n+1}>X_n`$, enough to exclude a tie and ensure
$`V_{n+2}=V_{n+1}`$. The next increment dominates, giving the asserted
even triple and residues again. In every case $`M_n`$ strictly decreases
forever. This proves nonrepetition.

## Finite expansion after warmup

The [growth verifier](../research/closures/optimizer_rates.py) gives
rigorous bounds for all three normalized log singular values of a
**4,096-step derivative product** starting at time **10,000**.
Each row starts at time zero with the exact binary portrait input, except
the explicitly marked row using the [effective library coefficients and
initial state](../results/yogi-tanh/upstream/analysis.json) with continuous
bias correction. Derivatives in the latter row keep the clock fixed.
These rates concern a finite interval of the exact trajectory. They give
no lower bound for an infinite-time exponent.

| Case | Largest | Second | Third |
| --- | ---: | ---: | ---: |
| 39 | (0.0808, 0.0810) | (0.0091, 0.0095) | (−0.0630, −0.0628) |
| 39 with bias | (0.0783, 0.0785) | (0.0117, 0.0121) | (−0.0626, −0.0624) |
| 44 | (0.2015, 0.2017) | (−0.2010, −0.2007) | (−3.5493, −3.5490) |
| 7590 | (0.3080, 0.3083) | (−0.0730, −0.0726) | (−0.4595, −0.4592) |
| 4214 | (0.0508, 0.0511) | (0.0112, 0.0116) | (−0.0955, −0.0953) |
| 125 | (0.1122, 0.1124) | (0.0209, 0.0213) | (−0.1679, −0.1676) |
| 670 | (0.0210, 0.0213) | (−0.0170, −0.0167) | (−0.0240, −0.0237) |

Let $`P`$ denote the product. Simultaneously propagate its second exterior
power by multiplying the matrices of signed two-row, two-column minors of
each step. This avoids cancellation in minors of a long product.
Compute the Frobenius norms $`f=\|P\|_F`$, $`w=\|\bigwedge^2 P\|_F`$
and the absolute determinant $`D`$, the latter by multiplying
$`|b(1-Q)|`$ at each step with $`Q`$ as in the
[crossing calculation](#two-crossing-times) for smooth Yogi and zero
on each strict sign branch. The singular values of the exterior square
are pairwise products. The largest singular value of a three-dimensional
operator lies between its Frobenius norm divided by $`\sqrt3`$ and that
norm. With $`C=\sqrt3`$ this yields

```math
\frac fC\le s_1\le f,\qquad
\frac{w}{Cf}\le s_2\le\frac{Cw}{f},\qquad
\frac{D}{w}\le s_3\le\frac{CD}{w}.
```

The table encloses $`\log(s_i)/4096`$. In particular two independent
directions expand in both Case 39 runs and in Cases 4214 and 125 over
this interval.

### A different destination at Case 39

The [state-box experiment](../results/yogi-tanh/cohorts/analysis.json)
has one Case 39 exception to the numerical expansion pattern. For the
exact binary start at index 4 in the [Sobol protocol](../results/yogi-tanh/cohorts/protocol.json),
$`(-0.07626075222423878,-0.0012163315173178493,0.2787112573171904)`$,
the orbit converges to $`(0,0,v_\infty)`$ with
$`0.11569222\lt v_\infty\lt0.11569223`$.

Use the [boundary-start proof](#the-boundary-start) with the weight 16
in place of 4, these new endpoints, $`\rho=10^{-8}`$ and $`q=0.99`$.
The verifier bounds the weighted norm at step 3,000 by $`\rho`$, with
$`v`$ inside the band and above its lower endpoint by more than
$`72\rho^2/(1-q^2)`$. Interval matrix products contract by $`q`$ at
length 18 and have norm below 2 for the shorter lengths. Thus the loss
of $`v`$ in block $`j`$ is at most $`72\rho^2 q^{2j}`$. This proves
convergence for the exception. A [separate trapping proof](frontier-optimizer-peak.md) places the Case 39 autonomous portrait inside a compact attracting set off the fixed ray.

## Reproduction

Run from the repository root with Python 3.12 and `python-flint==0.9.0`.
The Sobol replays also use NumPy and `scipy==1.17.0`. The scripts read
archived inputs and fail on any unresolved inequality.

```sh
python research/closures/optimizer_ribbons.py
python research/closures/optimizer_cold.py
python research/closures/optimizer_adamax.py
python research/closures/optimizer_wings.py
python research/closures/optimizer_switch.py
python research/closures/optimizer_rates.py
```
