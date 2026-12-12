# The Memory Scroll: three shapes in an Ikeda map with intensity memory

A one-state moving average of intensity turns the planar Ikeda map into a
three-dimensional system. A numerical search found three layered shapes,
shown here as point samples: the **Memory Scroll**, a loop and fan, and a
braided ring. The ring is particularly instructive: with the memory disabled,
the same field parameters converged to a fixed point in six tested runs;
with memory enabled, that fixed point is numerically unstable and the
sampled orbits form the ring.

For **all three pictured settings**, a [symbolic coding proof](attraction-extensions.md#ikeda-memory)
constructs a mixing subsystem inside the attracting set with entropy
above log(1.1) per step. It persists under simultaneous parameter
changes of up to 0.0000001 in each coefficient. Whether a typical orbit
on the visible ribbons visits this subsystem is open.

At a separate setting, an [interval certificate](#interval-certificate-six-and-288-coexist)
verifies that attracting cycles of minimal periods 6 and 288 coexist
for the same exact parameters. A [numerical extension](#five-more-numerical-doublings-to-9216)
tracks the longer branch to period 9,216 at a nearby setting. A separate
[analytical result](#when-memory-changes-stability-and-when-it-rules-out-cycles)
explains how filtered memory can change stability, and gives a regime
where every finite physical start settles to one of seven fixed points.
The [complete equilibrium diagram](#all-seven-equilibria-and-their-stability-windows)
shows that all seven are unstable at the certified 6/288 coexistence setting.

![Memory Scroll: a big loop folds into several layered ribbons. At right, the same sample viewed from another angle.](assets/ikeda-memory-scroll.webp)

<!-- drawing-date -->
*First recorded portrait: **2026-12-06**.*
<!-- /drawing-date -->

![The Memory Scroll, a loop and fan, and a braided ring at three parameter sets.](assets/ikeda-memory-triptych.webp)

<!-- drawing-date -->
*First recorded portrait: **2026-12-06**.*
<!-- /drawing-date -->

Each shape uses 220,000 consecutive iterates from the origin after 20,000
warm-up steps. No curves connect the dots. Color is stored intensity. Each
view uses an orthographic projection and equal coordinate scale within that
panel; the panels are framed independently.

## The map

Let z = x + iy be the complex field and u its stored intensity. The drive is
normalized to 1. One round trip first updates the memory and then uses it
in the field rotation:

```math
u' = r u +(1-r)|z|^2,\qquad
z' = 1+bz\exp\!\left[i\left(\theta-\frac{c}{1+u'}\right)\right].
```

With r = 0, the field equation is the familiar planar Ikeda map. With
0 < r < 1, the phase responds to an exponentially weighted intensity
history. This is a simple mathematical modification, not a calibrated
device model. It differs from the lab's
[earlier detuning-memory experiment](../results/art_20261122/memory-transplant/README.md),
which adds a slow detuning to an instantaneous intensity-dependent phase.
Related optical and Ikeda feedback systems have substantial prior art;
the names here label these portraits, not claims of historical priority.
[Ikeda (1979)](https://doi.org/10.1016/0030-4018(79)90090-7) ·
[Ikeda and Matsumoto on time-delayed optical feedback](https://www.sciencedirect.com/science/article/pii/0167278987900583).

## Exact trapping and volume contraction

For 0 < b,r < 1, choose a radius R > 1/(1−b), a positive U > R², and
any 0 < a < 1. The solid cylinder |z| ≤ R, −a ≤ u ≤ U maps strictly into
its interior: |z′| ≤ 1+bR < R, while −ar ≤ u′ ≤ rU+(1−r)R².
In particular u′ > −1, so the step is smooth there. Iterating this trapping
region and intersecting its nested compact images gives a compact invariant
set attracting that region. This is not a proof that a portrait is the whole
set or that its visible ribbons are chaotic.

The two substeps are a memory shear with determinant r, followed by a
fixed-memory planar rotation and scaling of determinant b². Thus the
determinant of the complete Jacobian is exactly b²r, independently of state.

## Finite-time measurements

The coarse search drew 3,500 parameter sets with the supplied seeded script,
measuring a single tangent vector over 4,000 steps after 1,600 warm-up.
2,078 draws met the screen thresholds. Of these, 64 low-to-moderate-phase
candidates were inspected visually. The three chosen shapes each had
500,000-step full QR measurements from six starts in both binary64 and
extended-precision arithmetic.

| Portrait | b, r, θ, c | Leading rate over 12 runs | Second rate over 12 runs |
| --- | --- | ---: | ---: |
| Memory Scroll | 0.87, 0.45, 1.2, 16 | 0.45372 to 0.45690 | −0.64668 to −0.64340 |
| Loop and fan | 0.77, 0.67, 2.8, 27 | 0.44501 to 0.44908 | −0.53343 to −0.53047 |
| Braided ring | 0.96, 0.68, 2.7, 27 | 0.27792 to 0.28121 | −0.26958 to −0.26604 |

Each of four consecutive quarter-windows retained a positive leading rate
in every selected run. The maximum absolute error in the sum of rates
against log(b²r) was below 4×10⁻¹⁴. Eight single-parameter perturbations
of the Scroll also had positive leading rates in all tested runs
(100,000 measured steps each). These are finite samples, not a proof of
an open chaotic parameter window. Two visually promising discarded
candidates reached negative leading rates for some of the long-run starts.

## What changes when memory is switched on?

At a fixed point u = |z|², hence its equation is independent of r. At the
Braided ring parameters other than r, six no-memory runs end within
6×10⁻¹⁴ of one another after 20,000 iterations. The shared approximate fixed
point is (0.90481224, 3.08353008, 10.32684294). Its complex multipliers have
modulus approximately 0.9600 at r=0 and 1.2017 at r=0.68. The remaining
multiplier at r=0.68 is approximately 0.4340. The calculation uses the analytic
Jacobian evaluated at the numerical fixed point. Thus the memory switch
changes local stability without moving the equilibrium. These observations
do not classify the bifurcations between the two parameter values or exclude
other basins.

## When memory changes stability, and when it rules out cycles

Memory does not move the equilibria. It can nonetheless make the **same**
equilibrium attracting, then unstable, then attracting again as memory
increases. There is also a different, nonlocal effect: in a class that
includes the Ikeda map below, sufficiently slow scalar memory rules out
*every* nonfixed recurrent orbit in a trapping region.

### The fixed-point polynomial

For a smooth map in any finite dimension, consider the update
$`u'=ru+(1-r)h(x)`$ and $`x'=f(x,u')`$ with scalar memory and $`0\le r<1`$.
At equilibrium $`u=h(x)`$, independent of $`r`$. At that equilibrium let
$`A=f_x`$, $`v=f_u`$, and $`\ell=Dh`$. Write $`Q=\det(\lambda I-A)`$ for frozen
memory and $`P=\det(\lambda I-A-v\ell)`$ for instantaneous feedback.
The full characteristic polynomial is exactly

```math
p_r(\lambda)=(1-r)\lambda P(\lambda)+r(\lambda-1)Q(\lambda).
```

Indeed, in $`\lambda I`$ minus the full Jacobian, subtract $`v`$ times
the bottom row from the top block. Its blocks are then
$`[\lambda I-A,-\lambda v]`$ and $`[-(1-r)\ell,\lambda-r]`$.
Expansion gives $`(\lambda-r)Q-(1-r)\lambda\ell\,\mathrm{adj}(\lambda I-A)v`$;
the final scalar involving the adjugate is $`Q-P`$ by the rank-one
determinant identity. This is a polynomial identity, including at the
eigenvalues of $`A`$.

Thus $`p_r(1)=(1-r)P(1)`$: if $`P(1)\ne0`$, varying $`r<1`$ cannot take a
multiplier through $`+1`$. If $`A`$ is strictly Schur stable (all its eigenvalues
lie inside the unit disk), then $`Q(1)>0`$ and the slow multiplier near $`r=1`$
is

```math
1-(1-r)P(1)/Q(1)+O((1-r)^2).
```

The other multipliers stay strictly inside the disk. In particular,
if $`P(1)\ne0`$, its sign predicts linear stability near $`r=1`$, not at
intermediate settings. This is a discrete root locus in the sense of
[Evans's root-locus method](https://bwang-ccny.github.io/files/ME41100/Root_Locus_Method.pdf).

### An exact example with two stability windows

For $`z'=a+\beta e^{i\Phi(u')}z`$ and $`h(z)=H(|z|^2)`$, put
$`d=\beta^2`$, $`s=2\beta\cos\Phi(u)`$ and $`g=\ell v`$ at equilibrium,
with $`0<\beta<1`$. Radial sensing gives $`\ell A^{-1}v=0`$: the gradient
is parallel to $`z`$ and $`A^{-1}v=i\Phi'(u)z`$ is perpendicular to it.
Thus $`Q=\lambda^2-s\lambda+d`$ and $`P=\lambda^2-(s+g)\lambda+d`$.
Write $`\tau=s+r+(1-r)g`$, $`\sigma=d+rs`$, $`\delta=rd`$; then
$`p_r=\lambda^3-\tau\lambda^2+\sigma\lambda-\delta`$.

The cubic has all roots strictly inside the unit disk if and only if:

```math
\begin{aligned}
1-s+d-g&>0,\\
(1+r)(1+s+d)+(1-r)g&>0,\\
(1-d)(1-rs+r^2d)+rd(1-r)g&>0.
\end{aligned}
```

To see this, $`\delta<1`$ is automatic, so Schur reduction gives a quadratic
with coefficients $`1-\delta^2,-\tau+\delta\sigma,\sigma-\delta\tau`$.
Its two endpoint inequalities and the inequality that its constant term
be less than the leading coefficient give the three displayed conditions.
The first condition is independent of $`r`$. The second cuts out at most
an initial interval, since at $`r=1`$ its value is positive. The third is
automatic for $`g\ge0`$ (the term $`1-rs+r^2d=|1-r\beta e^{i\Phi}|^2`$
is positive); for $`g<0`$ it is an upward quadratic in $`r`$. So there are
at most two strict stability windows for each fixed point.

Both windows really can occur. Set $`a=1`$, $`\beta=9/10`$, $`H(y)=y`$ and
choose a phase with $`\Phi(100/181)=\pi/2`$ and $`\Phi'(100/181)=181/120`$;
a linear phase already works. The equilibrium is
$`z=(100+90i)/181`$, $`u=100/181`$, and $`(d,s,g)=(81/100,0,-3/2)`$.
The first two inequalities always hold. The third becomes
$`(13689r^2-12150r+1900)/10000`$: positive at $`r=0`$ and $`9/10`$,
negative at $`1/2`$. This gives two local attraction windows separated
by an interval of instability, not a claim about what replaces the
fixed point there.

### Very slow memory forces ordered recurrent dynamics

Let $`D=B\times I`$ be a forward-invariant compact region, where $`I`$
is a real interval. Suppose $`h`$ is $`H_0`$-Lipschitz on $`B`$, and on
$`B\times I`$ the map $`f`$ is uniformly $`\beta`$-Lipschitz in $`x`$ and
$`L`$-Lipschitz in memory, with $`\beta<1`$. Assume the intermediate memory
update stays in $`I`$. If one can choose $`K>L/(1-\beta)`$ such that

```math
q=r-(1-r)H_0K\ \ge\ \frac{\beta K}{K-L},\qquad q>0,
```

then on the compact invariant core $`S=\bigcap_{n\ge0}F_r^n(D)`$,
the state $`x`$ is a $`K`$-Lipschitz function of $`u`$ and the induced
map of $`u`$ is strictly increasing on its compact domain. In particular,
every recurrent point of $`D`$ is a fixed point.

**Proof.** For two points write $`X=\|x_1-x_2\|`$ and $`U=|u_1-u_2|`$.
If $`X\le KU`$, the difference in memory keeps its sign (unless both points
coincide), and $`U'\ge qU`$. Then
$`X'\le\beta X+LU'\le KU'`$, so this pairwise cone is forward invariant.
Any pair outside the cone in $`S`$ would have paired prehistories in $`S`$
that stay outside it: compactness and forward invariance imply $`F_r(S)=S`$.
For every such step $`U'<X'/K`$, hence
$`X'\le [\beta/(1-L/K)]X`$, with factor strictly below one.
Iterating from bounded prehistories forces $`X=0`$, a contradiction.
This proves the graph property, and sign preservation gives the order.
A nonfixed point on that graph moves monotonically in $`u`$ away from its
starting value, so it cannot recur. Every recurrent point in $`D`$ lies
in $`S`$, because each nested image of $`D`$ is closed. This proof uses only
uniform Lipschitz bounds, and the condition holds sufficiently close to
$`r=1`$ for any allowed fixed $`K`$.

In the intensity-memory Ikeda map, take $`D=\{|z|\le26,\ 0\le u\le26^2\}`$,
$`\beta=0.96`$, $`c=27`$, $`H_0=52`$, and $`L=\beta\,26\,c=673.92`$.
For $`K=33696`$ the inequality holds, conservatively, for
$`0<1-r\le10^{-8}`$. This bound is deliberately not sharp; it proves
a regime without any recurrent cycles or chaotic recurrence inside this
region, not where the photographed shapes disappear. It does not explain
the 6/288 coexistence at intermediate memory. The slow graph is related
to [discrete fast–slow theory](https://doi.org/10.3934/dcds.2022142); the
argument here uses global contraction of the frozen map to give a
direct, quantitative conclusion on a trapping region.

**Convergence corollary.** If the fixed points in $`D`$ are finite, every
forward orbit in $`D`$ converges to one of them, even if it starts away
from the core. Let $`a<b`$ be the liminf and limsup of its memory if they
differ. For any $`t`$ strictly between them there are infinitely many
upcrossings and downcrossings of $`t`$. Subsequence limits of the states
before those crossings belong to $`S`$, because all the nested images
are closed. If their memory coordinates are $`u,v`$, respectively, then
$`u\le t\le T(u)`$ and $`v\ge t\ge T(v)`$ for the induced map $`T`$. Strict
increase would make $`T(u)<T(v)`$ if $`u<v`$, so $`u=v=t`$ and $`T(t)=t`$.
That would give an equilibrium at every $`t`$ between $`a`$ and $`b`$.
Therefore the memory converges, and its limit can identify only one
point of the graph $`S`$. Compactness then gives convergence of the
full orbit to that fixed point.

### All seven equilibria and their stability windows

For the specific intensity-memory map with exact $`\beta=0.96`$,
$`\theta=2.7`$, $`c=27`$, an equilibrium has
$`z=1/(1-\beta e^{i\Phi(u)})`$, so $`u=|z|^2\le625`$. With
$`\Phi(u)=\theta-c/(1+u)`$, the scalar equation is
```math
E(u)=u\,[1+\beta^2-2\beta\cos\Phi(u)]-1=0.
```
The [interval verifier](../research/ikeda-memory/certificate/verify-fixed-points.js)
covers all of $`[0,625]`$ with a subdivision. It drops a box only when
the interval evaluation excludes zero, or when the derivative has a
strict sign and the endpoints have the same strict sign. It counts a
unique root in each monotone box with opposite endpoint signs, then
bisects the bracket. There are exactly seven. The first Schur expression
is $`E'(u)`$; when negative it forces a real multiplier greater than one
since $`p_r(1)<0`$ and $`p_r(\lambda)\to+\infty`$ as $`\lambda\to+\infty`$.
For the positive-slope roots the verifier brackets every zero of the
third Schur expression and checks its ordering relative to the zero
of the second. Its [reference output](../research/ikeda-memory/certificate/fixed-points.json)
gives the outward-rounded endpoints as decimal strings.

| Equilibrium intensity (rounded) | Strict linear stability in r (boundaries rounded) |
| ---: | --- |
| 0.37807959 | (0.97644262, 1) |
| 0.61898877 | None |
| 0.90971989 | (0.99199216, 1) |
| 1.76330460 | None |
| 2.25644484 | (0.99463775, 1) |
| 7.80925803 | None |
| 10.32684294 | [0, 0.06220960) and (0.99361732, 1) |

![Number of strictly stable equilibria, with a zoom near r = 1.](assets/ikeda-memory-equilibrium-windows.svg)

Away from crossing settings the count of strictly stable equilibria is
**1 → 0 → 1 → 2 → 3 → 4** as memory slows. None of the seven equilibria
moves. At the certified coexistence of the 6- and 288-cycles
($`r=0.095346`$), **all seven equilibria are unstable**. This rules out
fixed points as competing attractors there, not other periodic or
aperiodic attractors. Linear tests do not decide nonlinear stability
at the crossing settings. Reproduce the classification with
`node research/ikeda-memory/certificate/verify-fixed-points.js`.

Combining the convergence corollary with the cone bound gives an
explicit regime: for **$`0<1-r\le10^{-8}`$**, every finite initial state
with $`u\ge0`$ converges to one of the seven equilibria. Indeed,
$`|z'|\le1+0.96|z|`$ eventually makes $`|z|\le25.5`$; the memory recurrence
then gives $`\limsup u_n\le25.5^2<676`$, so the orbit enters $`D`$.
Four equilibria are locally exponentially attracting in this regime.
The bound is sufficient, not the threshold where the last cycle vanishes.

## Reproduce

From the repository root, enter [research/ikeda-memory](../research/ikeda-memory/):

```sh
node scan.js > screening-hits.json
c++ -std=c++17 -O3 -ffp-contract=off verify.cpp -o verify
./verify 0.87 0.45 1.2 16 500000
./verify 0.77 0.67 2.8 27 500000
./verify 0.96 0.68 2.7 27 500000
python control.py
python render.py --output figures
```

The Python scripts use NumPy, Matplotlib, and Pillow. The verifier reports
the mantissa width of each run, since extended precision varies by platform.
The [saved runs](../research/ikeda-memory/results/) retain exact starts in the
runner, precisions, exponents, ranges, and determinant checks. Floating-point
trajectories need not match point by point across software versions.

## When the cloud becomes six dots

Keep the braided-ring field parameters fixed (b = 0.96, θ = 2.7, c = 27),
but lower memory from r = 0.68 to r = 0.105. From the origin, the orbit
draws the left panel during steps 20,001–120,000. After about
1.38 million steps in the illustrated run it settles onto a six-cycle.
The first three 100,000-step tangent growth rates are +0.7721, +0.7852,
and +0.7672; the final six windows give about −0.00614 per step.
The two panels show the same trajectory, projected onto (x, y cos 28° +
u sin 28°) at the same scale. Only the time changes, not the parameters.

![The origin orbit at r=0.105 draws a layered loop before settling onto six points in the same projection.](assets/ikeda-cloud-six.webp)

<!-- drawing-date -->
*First recorded portrait: **2026-12-06**.*
<!-- /drawing-date -->

The repeat criterion is a sup-norm difference below 10⁻⁸ between states
six steps apart for 600 consecutive comparisons. At r = 0.105, 11 of
12 runs meet this criterion and end on the same six positions up to cyclic
relabeling (six starts, binary64 and a 64-bit mantissa, two million steps
each). First sustained closure ranges from 27,659 to 1,411,420 steps in
this build; the two runs from the origin take 1,384,691 and 1,402,412.
Different arithmetic or operation ordering can change individual lifetimes
substantially. The twelfth run is censored at two million steps, not counted
as a different attractor. At r = 0.120, none of 12 million-step runs meet
the six-closure criterion during the allotted time; this does not establish
asymptotic chaos at that control value.

A 70-digit Newton calculation closes the numerical six-cycle to below
3×10⁻⁷⁰. Its derivative over one circuit has a real multiplier near
8.84×10⁻⁷ and a pair near −0.26992 ± 0.92529i (modulus about 0.96385),
consistent with attraction and the late tangent measurements. The sampled
six positions have minimum pairwise sup-norm separation 2.63. This is
numerical evidence, not an interval certificate, and a long positive
finite-time exponent alone neither identifies a chaotic saddle nor proves
the global basin. The result is separate from the r = 0.68 braided-ring
portrait. For related delayed-intensity optical feedback in continuous time,
see [Erneux et al., *Ikeda Hopf bifurcation revisited* (2004)](https://www.sciencedirect.com/science/article/abs/pii/S0167278904000673).

To reproduce the transient experiment, enter
[research/ikeda-memory/transient](../research/ikeda-memory/transient/)
from the repository root:

```sh
mkdir -p r105 r120
g++ -std=c++17 -O3 -ffp-contract=off transient.cpp -o transient
./transient .105 2000000 r105 > r105/summary.csv
./transient .120 1000000 r120 > r120/summary.csv
python cycle.py
python render_six.py r105/0-53-points.csv ikeda-cloud-six.webp
```

The Python cycle refinement uses mpmath. The output directories contain
summaries and the tangent and lag-six data for each 100,000-step window.
The runner also regenerates the point samples used for the illustration.

## How long does the cloud last?

At r = 0.105, the exact waiting time is fragile even though the ensemble
gives a consistent order of magnitude. For one near-origin start, moving
the factor b inside the rotation products changed the measured waiting
time from **3,694,268** to **357,658** iterations. Both use a 53-bit
significand and represent the same map in exact arithmetic. Across the
128 paired starts, the median absolute difference was 352,909 steps.

![Survival curves for five ensembles and a paired scatter plot. In the scatter plot, one initial state takes 3.69 million steps with one arithmetic ordering and 0.36 million with the other.](assets/ikeda-six-cycle-survival.webp)

Each row below has 128 runs. The near and wide sets use two distinct
pseudorandom seeds to sample x and y in [−s,s) and u in [0,s), with
s = 0.001 and 1, respectively. All variants of a set reuse its initial
coordinates. A run counts as captured at the first of 101 consecutive
visits, six steps apart, within 10⁻⁸ in sup norm of one known cycle phase.

| Starts | Significand / expression | Mean steps | Still outside after 1,000,000 |
| --- | --- | ---: | ---: |
| Near | 53-bit, ordinary | 492,795 | 16 / 128 |
| Near | 53-bit, reordered | 523,292 | 18 / 128 |
| Wide | 53-bit, ordinary | 561,852 | 21 / 128 |
| Near | 64-bit, ordinary | 398,499 | 10 / 128 |
| Wide | 64-bit, ordinary | 471,980 | 14 / 128 |

All 640 runs, covering 256 distinct initial states, passed the capture
test within four million steps in this C++ experiment. About 8–16% per
group lasted past one million steps; the extended-precision groups were
shorter-lived in these samples. This is a finite-sample measurement, not
evidence that the distribution is precision-independent, an exponential
law, proof of a chaotic saddle, or a claim about all initial states.

The [raw timings](../research/ikeda-memory/transient/survival.csv) and
[source](../research/ikeda-memory/transient/survival.cpp) are included.
From `research/ikeda-memory/transient`:

```sh
g++ -std=c++17 -O3 -ffp-contract=off survival.cpp -o survival
./survival > timings.csv
python render_survival.py timings.csv ikeda-six-cycle-survival.webp
```

Check the output's `bits` column: on some platforms `long double` has
only 53 significand bits. Exact waiting times can vary across platforms
and math libraries. The figure script uses NumPy and Matplotlib.

## One map, two destinations: six and eighteen

At **r = 0.100**, with the other parameters unchanged, the transient
does not always have the same destination. It can settle onto six points
or onto **18 distinct points arranged in six nearby triplets** in the xy
projection. The blue diamonds and orange dots show the two cycles at the
same scale. A screen that looks for period six alone misses the orange
orbit and can mistake an already settled trajectory for a long transient.

![Two cycles in the xy plane, with the six orange triplets near the six blue phases. Two speckled outcome grids show the same starting states in 53-bit and 64-bit arithmetic.](assets/ikeda-six-eighteen.webp)

<!-- drawing-date -->
*First recorded portrait: **2026-12-07**.*
<!-- /drawing-date -->

At 75 decimal digits, Newton refinement gives return residuals below
2 × 10⁻⁷⁴ and maximum return-multiplier moduli of 0.9523608011 and
0.8756641839 for the six- and 18-cycle respectively. The 18 phases have
minimum pairwise sup-norm separation 0.1827508841, and the two orbits
are separated by at least 0.1862175487 in the same norm on the refined
points. This is numerical evidence of two distinct, locally attracting
cycles, not an interval certificate or evidence of how the 18-cycle arose.

The two grids use the **same 61 × 61 starts** in
−0.001 ≤ x,y ≤ 0.001 at initial u = 0.0005. The color records which
reference phase was revisited 41 consecutive times at the corresponding
period, within 10⁻⁸ and by step 200,000. All starts met one of those tests.
The 18-cycle got 2,625 of 3,721 starts in 53-bit arithmetic and 2,673
in 64-bit arithmetic, but **1,528 individual starts (41%) switched
color** between the runs. Here 53 and 64 count significand bits.
The similar proportions are descriptive of this grid, not estimates of
the global basin volumes; the speckled plots are not a determination of
the exact basin boundary or a proof that it is fractal.

Reproduce from [research/ikeda-memory/coexistence](../research/ikeda-memory/coexistence/).
The directory includes refined phases and compact destination grids
(1 = period six, 2 = period 18, 0 = unresolved). The reference plot uses an
x86-style extended-precision `long double`; check the reported precision
on other platforms. Python requires mpmath, NumPy and Matplotlib.

```sh
python coexist.py > coexist-phases.csv
g++ -std=c++17 -O3 -ffp-contract=off coexist-slice.cpp -o coexist-slice
./coexist-slice 61 | python compact_grid.py > coexist-grid-compact.csv
python render_coexist.py coexist-phases.csv coexist-grid-compact.csv ikeda-six-eighteen.webp
```

## Four doublings on the eighteen-cycle branch

The 18-cycle has two different local endpoints. As memory r decreases,
the attracting branch gives way to **36, 72, 144 and 288 points**.
Increasing r instead brings it to an unstable 18-cycle at a fold;
this happens without either cycle merging with the period-six orbit.

![Three views of the period-doubling windows with progressively tighter horizontal scales, and a fourth panel showing the attracting and unstable period-18 branches meeting at a fold.](assets/ikeda-18-doublings.webp)

At 60 decimal digits we solved the n-step return equation together
with det(D Fⁿ + I) = 0. At each root one real multiplier passes −1,
with positive slope as r increases, and the other two are inside the
unit circle. Locally seeded simulations recover attracting orbits of
double the period below the crossings. Separate Newton refinements
resolve all their phases and confirm attraction at the sample values:

| Period change | r at the −1 crossing (approx.) | Child sample r | Child maximum multiplier modulus |
| --- | ---: | ---: | ---: |
| 18 → 36 | 0.0961715122984283 | 0.09616 | 0.838446 |
| 36 → 72 | 0.0954565222779777 | 0.09540 | 0.557784 |
| 72 → 144 | 0.0953604117870481 | 0.095355 | 0.310622 |
| 144 → 288 | 0.0953464336188307 | 0.095346 | 0.677885 |

At the 288-cycle sample the minimum sup-norm phase separation is
4.58 × 10⁻⁵. The six-cycle remains locally attracting at all four
child samples. The figure shows selected phase neighborhoods from
locally seeded runs, not a global basin scan; gaps do not imply
absence of the branch. Four numerical doublings do not establish an
infinite cascade, universal scaling, or chaos beyond these windows.

At the upper fold r ≈ **0.1006964515600**, the 18-step return has a
+1 multiplier, and solving the return with phase x as the continuation
coordinate gives a local maximum of r. At r = 0.10069582 the two
locally continued 18-cycles have largest modulus 0.945116 and 1.037612,
respectively. This is numerical evidence of a saddle-node of period-18
cycles, not an interval certificate or a statement about global branches.

Reproduce from [research/ikeda-memory/doublings](../research/ikeda-memory/doublings/):

```sh
python continue_cycles.py > continuation.csv
g++ -std=c++17 -O3 -ffp-contract=off sample_windows.cpp -o sample_windows
./sample_windows > window-samples.csv
python render_windows.py continuation.csv window-samples.csv ikeda-18-doublings.webp
```

The continuation requires mpmath; the plot requires Matplotlib. The
root solver also reports return residuals, minimum phase gaps and spectra
to stderr.

## Where the six-cycle loses attraction

The same six-cycle **still exists** at the control r = 0.120, but the
complex pair of multipliers of the six-step return map has modulus
1.008829 there. Numerical continuation finds the stability crossing at
r = 0.117724783885689. The pair crosses outward (derivative of its modulus
with respect to r ≈ +3.57060), the remaining multiplier is ≈ 1.6310×10⁻⁶,
and the pair is not at a resonance of order 1 through 4.

For the six-step map, the first Lyapunov coefficient in the radial
normal form is **+0.06570328** with the right eigenvector normalized to
Euclidean length 1 as described by [Kuznetsov and Sacker](https://www.scholarpedia.org/article/Neimark-Sacker_bifurcation).
The crossing, its slope and the positive cubic coefficient together
numerically indicate a subcritical Neimark–Sacker bifurcation: a small
repelling invariant curve of the return map is expected on the locally
attracting side of the six-cycle. The calculation agrees at 45 and 75
decimal digits, but is not an interval proof and does not establish a
global basin boundary.

![Trajectories started along the positive x direction either return or leave the vicinity of the cycle near the stability crossing.](assets/ikeda-six-cycle-local.webp)

The plot moves a single phase of the orbit along positive x, at fixed y
and u. A probe stops when the distance to that phase is below 10⁻⁸, above
0.5, or after 400,000 six-step returns. At r = 0.11740, an offset of
0.032148 returned while 0.039292 left. At r = 0.11772, 0.0055341 left;
0.0045279 kept contracting but had not reached the return threshold by the
cap. Just above the crossing, a perturbation as small as 0.001 left too.
These are one-dimensional probes; they do not prove global escape or the
existence of a second attractor.

Reproduce from the same directory with `python normal.py 75`, then
`python local_probe.py > local-probe.csv` and
`python render_local.py local-probe.csv ikeda-six-cycle-local.webp`.

## Interval certificate: six and 288 coexist

For the **exact** parameters b = 0.96, θ = 2.7, c = 27 and
r = 0.095346, the map has two distinct locally attracting periodic
orbits of **minimal periods 6 and 288**. Every phase of one is at
sup-norm distance greater than 0.2426 from every phase of the other.
At r = 0.100 the same test verifies coexisting attracting cycles of
minimal periods 6 and 18, separated by more than 0.1862. The certificate
also verifies attracting cycles at the three intermediate sample settings.

| Exact r | Minimal period N | Initial radius h | Upper bound on image radius | Power k | Upper bound on ‖(DFⁿ)ᵏ‖∞ |
| --- | ---: | ---: | ---: | ---: | ---: |
| 0.100 | 6 | 10⁻⁴² | 4.27 × 10⁻⁵⁹ | 42 | 0.8533 |
| 0.100 | 18 | 10⁻⁴² | 4.63 × 10⁻⁶⁰ | 20 | 0.4513 |
| 0.09616 | 36 | 10⁻¹⁰⁰ | 3.14 × 10⁻¹⁶⁶ | 33 | 0.9804 |
| 0.0954 | 72 | 10⁻¹³⁰ | 7.53 × 10⁻¹⁹² | 9 | 0.2589 |
| 0.095355 | 144 | 10⁻²¹⁵ | 1.85 × 10⁻³⁰⁷ | 3 | 0.6006 |
| 0.095346 | 6 | 10⁻¹⁰⁰ | 1.25 × 10⁻¹⁴⁶ | 36 | 0.9889 |
| 0.095346 | 288 | 10⁻³⁰⁵ | 2.15 × 10⁻³²⁶ | 12 | 0.9740 |
| 0.0953431326 | 6 | 10⁻¹⁰⁰ | 5.03 × 10⁻¹²⁵ | 36 | 0.98908 |

**How the certificate works.** Let H = Fⁿ − I, where n = N, and let X
be the closed box of radius h around the candidate p. The verifier
evaluates H(p) and encloses DH(X) with directed rounding. It chooses
a rational preconditioner B near the inverse of DH(p) and proves
that ‖I − B DH(X)‖∞ is below 1. In particular B is nonsingular.
For T(x) = x − BH(x), the bound on ‖BH(p)‖∞ plus h times the bound
on ‖DT(X)‖∞ is strictly below h. Thus T maps X into itself and is a
contraction, with a unique fixed point there giving Fⁿ(x) = x.
The verifier encloses each of its n phases in pairwise separated
boxes, establishing minimal period. Finally it bounds the k-th
power of the derivative of the return map below 1 at the fixed point.
By continuity the corresponding iterate is locally contracting, so
the orbit attracts a neighborhood.

All acceptance tests in the [standalone verifier](../research/ikeda-memory/certificate/verify-intervals.js)
use integer comparisons. Polynomial sine and cosine bounds are evaluated
after reducing the midpoint angle by a factor of 32; Taylor remainders
are added before five double-angle steps. The uncertainty of the input
angle is enclosed using the Lipschitz bound 1 for both trigonometric
functions. Multiplication and division round outward to a 10⁻⁶⁵⁰ grid.
Newton's method only proposes centers; the interval inequalities establish
the conclusions independently of its convergence. Run from the repo root:

```sh
node research/ikeda-memory/certificate/verify-intervals.js
```

See also the [reference output](../research/ikeda-memory/certificate/certificate.jsonl).
Its scientific strings are truncated for orientation; the table uses
conservative displayed bounds. This is a fixed-parameter, computer-assisted
proof. The bifurcation locations, long transient, and the geometry or
sizes of the basins are not certified by it.

## Five more numerical doublings to 9,216

Decreasing r further, continuation of the longer branch gives numerical
evidence for five additional period doublings:
**288 → 576 → 1,152 → 2,304 → 4,608 → 9,216**. The brackets below come
from a 48-decimal fixed-point Newton solve of the parent return equation
and opposite signs of the numerical flip indicator
det(I + D Fᴺ) at the two endpoints. This brackets candidate crossings
numerically; it is not an interval proof of the branch or bifurcations.

| Parent period N | Lower r (negative) | Upper r (positive) |
| ---: | ---: | ---: |
| 288 | 0.09534383417331 | 0.09534383417337 |
| 576 | 0.09534328245543 | 0.09534328245549 |
| 1,152 | 0.09534316415954 | 0.09534316415960 |
| 2,304 | 0.09534313880612 | 0.09534313880620 |
| 4,608 | 0.09534313337511 | 0.09534313337518 |

![Log plot of successive gaps between numerical period-doubling estimates, shrinking from 2.60e-6 to 5.43e-9.](assets/ikeda-memory-long-cascade.svg)

The plot uses bracket midpoints and the preceding 144 → 288 crossing
estimate. The last gap ratio is about 4.6683. Five finite steps do not
establish an infinite cascade or a chaotic attractor.

At exact r = **0.0953431326**, the 38- and 65-decimal calculations agree
on 9,216 distinct numerical phases: the closest two are about 1.073 ×
10⁻⁸ apart in sup norm, while the half-period return error is about
1.336 × 10⁻⁶. The full return residual is about 1.11 × 10⁻⁵⁹ at 65
decimal places. The dominant return multiplier is about −0.29805. An
independent 85-decimal check using complex exponentiation and centered
differences reproduces the phase gap and dominant multiplier. This is
strong numerical evidence of a locally attracting 9,216-cycle, **not an
interval certificate**. The six-cycle *is* independently interval-certified
at this same r (see the table above).

Reproduce from the repo root with [Node](../research/ikeda-memory/long-cascade/check.js)
and optionally [Python with mpmath](../research/ikeda-memory/long-cascade/check_mpmath.py):

```sh
node research/ikeda-memory/long-cascade/check.js
python research/ikeda-memory/long-cascade/check_mpmath.py
```
