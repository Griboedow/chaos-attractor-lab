# What attracts the archived orbits?

All three Ikeda memory maps admit a rigorous symbolic coding with
pulses at any spacing of 25 or more steps. At the two delayed recruitment settings, one
attracting continuum meets every ray from a missing fixed point. The other
contains a subsystem with entropy greater than 0.17 nats per update.
Four angular flows have attractors separated from the symmetry axis.
These results concern sets in state space. An individual finite plot need
not sample an entire set or carry its entropy.

[Portraits](../README.md) · [Ikeda memory](#ikeda-memory) · [Recruitment](#recruitment) · [Angular resonance](#angular-resonance) · [Anderson](#anderson) · [Other bounds](#bounded-flows-and-cavities) · [Exact verifier](../research/atlas/extensions.py)

**Definition.** An attracting set is compact, nonempty, invariant with
equality, and attracts a neighborhood uniformly. For a continuous map $`F`$
and compact nonempty $`D`$ with $`F(D)\subset D`$, put

```math
K(D)=\bigcap_{j\ge 0} F^j(D).
```

Nested compactness gives nonemptiness, uniform convergence of the distance
to this set on $`D`$, and connectedness when $`D`$ is connected. To get
$`F(K)=K`$, intersect the nested compact preimages in $`F^j(D)`$ of any given
point of $`K`$. If $`D`$ eventually maps into its interior, continuity also
gives attraction of a neighborhood. Below we sometimes prove neighborhood
entry directly. For a flow use the time-one map on a forward invariant
region. The same intersection over all nonnegative times gives invariance
and attraction for the full flow. A global attractor here attracts every
bounded subset of the specified state space.

## Ikeda memory

Each [intensity-memory portrait](ikeda-intensity-memory.md#finite-time-measurements)
has an attracting set containing a mixing symbolic subsystem with
topological entropy **greater than $`\log(1.1)`$ per step**. This holds
throughout each closed parameter box of radius $`10^{-7}`$ in all four
coefficients. The symbolic subset need not itself attract the pictured
trajectory. Its entropy does not estimate a typical Lyapunov exponent.

| Portrait | Center $`(b,r,\theta,c)`$ | Marker $`y`$ above | Offset | $`q`$ at most | $`\eta/\rho`$ at most |
| --- | --- | ---: | ---: | ---: | ---: |
| Memory Scroll | (0.87, 0.45, 1.2, 16) | 0.30 | 14 | 0.448 | 0.099 |
| Loop and fan | (0.77, 0.67, 2.8, 27) | 0.30 | 15 | 0.499 | 0.212 |
| Braided ring | (0.96, 0.68, 2.7, 27) | 0.38 | 14 | 0.589 | 0.213 |

For $`z=x+iy`$, the step $`F`$ maps $`(x,y,u)`$ to the real and imaginary
parts of $`z'`$ and the new stored intensity $`v`$ given by

```math
v=ru+(1-r)|z|^2,\qquad z'=1+bz\exp\left(i\left[\theta-\frac{c}{1+v}\right]\right).
```

By the [trapping argument](ikeda-intensity-memory.md#exact-trapping-and-volume-contraction),
$`D=\{|z|\le26,\ -1/2\le u\le677\}`$ maps strictly inside itself.
Indeed $`1+26b<26`$, $`-r/2\le v\le 676+r<677`$. The map is injective
there. From $`(z',v)`$ recover $`z`$ by the inverse rotation and scaling,
then $`u`$ from the affine update. Every two-sided orbit staying in $`D`$
belongs to $`K(D)`$.

### What the symbols mean

Read a 1 exactly when $`y`$ exceeds the row's threshold and 0 otherwise.
**Every two-sided binary sequence with successive 1s at least 25 steps
apart** occurs on the certified subset. This includes arbitrary gaps,
one isolated pulse and the all-zero sequence. The map on that subset
is conjugate to the shift with this spacing rule.

To see this, tile the integer time axis with two types of blocks.
For each 1 place a 25-step excursion starting at the time of the 1
minus the indicated offset, counted from zero. Fill each remaining
time with a one-step rest. The spacing rule makes this prescription
unambiguous. The [certificate](../research/atlas/ikeda.json) stores
one vector for the rest and 25 for the excursion, along with two
invertible real matrices $`W,V`$ per case. All its integers are divided by
$`10^{13}`$. These vectors came from following the expanding direction
near a saddle, selecting a close return, and refining the resulting
periodic orbit by shooting. The proof uses the vectors only as centers.

At each time $`j`$ write the unknown state as $`X_j=p_j+W d_j`$, where
$`p_j`$ is its prescribed center and $`\|d_j\|_\infty\le\rho=10^{-4}`$.
Interval evaluation checks that these entire boxes lie in $`D`$. Only the
indicated excursion step lies above the threshold, with strict inequalities
on all boxes. It remains to realize every tiling by an exact orbit.

### A contraction on sequences

For an edge from time $`j`$ to $`j+1`$ put
$`R_j=V(X_{j+1}-F(X_j))`$. For each block collect one square system $`H`$
with three equations per state. It contains all three rows of each
internal edge, the last two rows of the incoming edge, and the first row
of the outgoing edge. Every equation is used exactly once. Each block
therefore depends only on itself and its two neighbors.

For each type choose a fixed square matrix $`C`$ by approximately inverting
the derivative with respect to the block's own variables at its centers.
Let $`J`$ be the derivative of $`H`$ with respect to all its variables,
including the neighboring endpoint vectors. Let $`P`$ project onto the
block's own variables. The [checker](../research/atlas/ikeda.py)
proves, for all eight triples of neighboring block types,

```math
q=\sup\|P-CJ\|_\infty < 0.6,\qquad
\eta=\sup\|C H(0)\|_\infty < 0.25\rho.
```

The matrix norm is maximum absolute row sum. Each edge contributes
$`-V\,DF(X_j)W`$ and $`VW`$. To bound $`q`$, multiply the interval midpoint
by $`C`$ and add the absolute matrix $`|C|`$ times the enclosure radii.
The table reports upper bounds rounded outwards in one replay.
The strict test also implies $`C`$ is invertible. Restricting to the
own-variable columns gives a square product within norm 1 of identity.

Update every block simultaneously by $`P d-C H(d)`$. This map has
Lipschitz constant below 0.6 on the closed ball of radius $`\rho`$ in
the space of bounded sequences with supremum norm, by the finite
row estimates. The image norm is at most $`q\rho+\eta<\rho`$.
Completeness and the contraction principle give a unique fixed point.
Invertibility of $`C`$ and $`V`$ makes it an exact orbit.

The state at time zero varies continuously with the marker sequence.
Each finite number of correction steps from zero uses only finitely
many nearby markers, and the convergence is uniform over all tilings.
The shift corresponds to advancing the orbit by one. Injectivity of
$`F`$ on $`D`$ recovers the full orbit from the state at zero, and hence
every marker. A continuous injection from this compact sequence space
is a homeomorphism onto its image. The resulting invariant subset is
mixing, since any two allowed finite patterns can be joined using
arbitrarily many zeros once the gap is at least 24. Repeating patterns
with such gaps also gives dense periodic points.

Finally let $`a_n`$ count admissible length-$`n`$ words. Splitting by the
last symbol gives $`a_n=a_{n-1}+a_{n-25}`$ for $`n\ge25`$. Hence $`a_n`$
grows at least as a positive constant times $`\lambda^n`$, where
$`\lambda>1`$ satisfies $`\lambda^{-1}+\lambda^{-25}=1`$. We have
$`\lambda>1.1`$ since $`11^{24}<10^{25}`$. Every word extends by zeros and
distinct words have a uniform separation at a marker, proving the bound.

## Recruitment

Use the [delayed recruitment map](../research/shape_search_20261121/delay/README.md#dynamics)
and the two [pictured cases](../README.md#folded-recruitment-bands-and-three-expanding-directions).

```math
F(x,y,z)=(f(x,y,z),x,y),\qquad
f(x,y,z)=sx+(1-s)z\exp(r(1-ax-by-cz)).
```

For both cases let $`m=10^{-8}`$ and $`B=[m,4]^3`$. Each new abundance is
strictly between $`m`$ and 4 on $`B`$. Indeed, the maximum recruitment term
before multiplication by $`1-s`$ is at most $`\exp(r-1)/(rc)<4`$. For the
minimum, use $`x=y=4`$ inside the exponential, discard the nonnegative
survival term, and check $`z=m,4`$. The function
$`z\exp(-rcz)`$ has a unique maximum and no interior minimum. Hence
$`F^3(B)\subset\mathrm{int}B`$. Both recorded starts are inside.
In fact every positive history enters this box. The upper estimate
compared with a scalar affine contraction first puts all values below
4. While $`0<z<m`$, the next abundance exceeds $`2z`$ by the same lower
estimate. Every third value therefore crosses the threshold in finite
time and stays above it. Entry is uniform on compact subsets of the
open positive octant.
The existing entropy proof at growth rates near 4.5 uses a different
parameter rectangle. The two arguments below work at growth rates near
3.03 and 3.32, respectively.

### Case 1008712 · A connected attractor surrounds a hole

Set $`J=[0.95,1.05]`$, $`P=J^3`$, $`p=(1,1,1)`$, and define

```math
E=\{(x,y,z)\in B:x\ge sy,\ y\ge sz,\ \max(x,y,z)\ge 0.09\},
\qquad D=F^2(E)\setminus\mathrm{int}P.
```

Here take $`c=1-a-b`$ in real arithmetic, so $`p`$ is the only positive
fixed point. The geometric proof also applies to the independently rounded
$`c`$, with the center adjustment described below.

**Claim.** $`K(D)`$ is a connected local attracting set disjoint from $`P`$.
It intersects every ray from $`p`$. An open neighborhood of the displayed
initial history $`(0.59,1.12,0.47)`$ is in its basin.

1. For $`0.09\le z\le 0.79`$ and $`0\le x,y\le4`$, the recruitment term alone
   is greater than 1.05. This follows at the two endpoints using $`x=y=4`$
   in the exponential. Also $`0.09/s<0.79`$. Thus $`F(E)\subset E`$. Indeed,
   if $`x,y<0.09`$ in $`E`$, then $`0.09\le z<0.79`$, so the next abundance
   is greater than 1.05. Both survival inequalities hold strictly after two updates.
2. For $`x,y\in J`$, $`f(x,y,0.95)>1.05`$ and $`f(x,y,1.05)<0.95`$.
   The function decreases strictly on $`J`$ in its last argument. Each
   point of $`P`$ therefore has a unique predecessor in $`P`$, whose last
   coordinate belongs to the interior of $`J`$. In particular $`P\subset F^2(E)`$.
   Any other predecessor in $`E`$ must have last coordinate below 0.09,
   by step 1 and monotone decrease for $`z\ge0.79`$.
3. Suppose a state in $`F^2(E)`$ maps into $`P`$ via this small branch.
   The last coordinate of its own predecessor is then below
   $`0.09/s<0.79`$ by survival. The new abundance at that step belongs
   to $`J`$, so step 1 forces that last coordinate below 0.09. Repeating
   once more forces **three consecutive** values below 0.09, contrary
   to membership in $`E`$. Hence for any orbit in $`F^2(E)`$ ending in $`P`$,
   the preceding states in $`F^2(E)`$ must follow the unique branch in $`P`$.
   After three backward steps all three coordinates are interior.
   This proves $`F(D)\subset D`$ and $`F^3(D)\cap P=\varnothing`$.
4. The original start lies in $`\mathrm{int}E`$, and its first
   coordinate is outside $`J`$. After two steps that value is the third
   coordinate, giving entry to $`D`$ for a neighborhood of the start.
   The limit set lies inside $`\mathrm{int}E`$ by strict trapping
   in $`B`$, strict survival and the following backward argument.
   If a state in $`K`$ had all coordinates at most 0.09, then the
   last coordinate of any predecessor in $`K`$ would be below 0.79
   by survival, hence strictly below 0.09 by step 1. Continue for
   three predecessor steps to contradict membership in $`E`$. Since $`F^2(K)=K`$ misses $`P`$, a whole
   neighborhood of $`K`$ enters $`D`$ in two steps.
5. The segment from any point of $`E`$ to $`p`$ stays in $`E`$. Thus $`F^2(E)`$
   is path connected. From any point of $`D`$, stop a path toward $`p`$ in
   $`F^2(E)`$ when it first meets $`\partial P`$. The whole boundary is in
   $`D`$, so $`D`$ and then $`K(D)`$ are connected.

For the assertion about rays, first observe that $`F^2(\partial P)\subset D`$. If the second image were interior to $`P`$, the last coordinate of each
of its first two predecessors comes from $`J`$ in the starting history.
Both predecessors must therefore be interior by step 2. Thus for every
$`n\ge2`$, $`F^n(\partial P)\subset F^{n-2}(D)`$. Also $`p`$ has exactly one
preimage under $`F^n`$ in $`P`$, namely $`p`$. Apply step 3 back to time two
and use the known last coordinates for the first two steps.

The map $`F^n-p`$ normalized to unit length on $`\partial P`$ has nonzero
degree. Shrink the boundary radially to a small sphere about $`p`$ without
crossing another zero. On the small sphere the map is homotopic to
the normalized derivative, which is invertible since $`f_z(p)\ne0`$.
Its degree is therefore $`+1`$ or $`-1`$. A map missing a direction would
factor through a contractible punctured sphere and have degree zero.
Each $`F^n(\partial P)`$ consequently meets every ray. Intersect the
nested compact sets $`F^{n-2}(D)`$ with a fixed closed ray and pass to
the limit. This proves the claim without choosing a camera.

If the archived value of $`c`$ is lifted independently, take
$`p=(1,1,1)/(a+b+c)`$. This point remains in the interior of $`P`$ and
the argument is unchanged. In particular the attracting set cannot be a finite cycle. It leaves its internal recurrence and entropy open.

### Case 1025516 · Twelve routes back to one box

On the connected attracting set $`K(B)`$ the topological entropy per
update is **strictly greater than 0.17**. The proof gives many periodic
points, with no inference about how often the plotted orbit visits them.

Start in $`Q=[0.88,1.12]^3`$. To step backwards from $`(x,y,z)`$, solve for
the last coordinate $`w`$ of the predecessor $`(y,z,w)`$ via

```math
w\exp(-rcw)=\frac{x-sy}{1-s}\exp(r(ay+bz-1)).
```

Use digit 0 for $`w<1/(rc)`$ and 1 for $`w>1/(rc)`$. The verifier's constant
`WORDS` gives twelve binary strings in backward order. Each defines a
continuous inverse branch mapping $`Q`$ into $`Q`$, with every intervening
box contained in $`B`$.

| Length | 1 | 21 | 23 | 24 | 26 |
| --- | ---: | ---: | ---: | ---: | ---: |
| Number of certified words | 1 | 1 | 2 | 3 | 5 |

For each of 174 distinct nonempty prefixes the verifier brackets the
solution on a single strict monotonicity branch. The target increases in
$`x,z`$. To bound its dependence on $`y`$, bound the coefficients first
and then take the endpoints and the clipped maximum of
$`(x-sy)\exp(ra y)`$ at $`y=x/s-1/(ra)`$. Opposite strict endpoint
inequalities yield a unique continuous inverse on that branch. The
finite collection of 0 and 1 boxes stays a positive distance apart in
its new coordinate because they lie strictly on opposite sides of the
same turning point.

Every concatenation of total length $`n`$ gives a continuous self-map of
$`Q`$. Brouwer's theorem supplies a fixed point, hence an $`F^n`$-fixed
point whose whole periodic orbit lies in $`B`$ and therefore in $`K(B)`$.
No word is a prefix of another. Distinct concatenations of equal
length have a different digit at some backward time, so their periodic
points are separated during the first $`n`$ **forward** updates by the
uniform gap just established. A period dividing $`n`$ suffices here.

For lengths $`\ell_i`$ in the table, the verifier checks
$`\sum_i\exp(-0.17\ell_i)>1`$. By continuity the inequality still holds
at some $`h>0.17`$. For concatenations of $`k`$ words the sum of weights
$`\exp(-hn)`$ is then greater than one. At some length between $`k`$ and
$`26k`$ there must be at least $`\exp(hn)/(26k)`$ separated points.
Taking the upper exponential growth rate proves the entropy bound.

## Angular resonance

Use the [saturated angular flows](../results/shape_search_20261121/flows/README.md#angular-resonance)
with complex coordinate $`u`$, $`s=|u|^2`$ and real axial coordinate $`z`$.
All five have a connected global attractor. Four have a second, smaller
attracting continuum separated from the axis, meeting every angular
half-plane and attracting **every** orbit with $`u\ne0`$.

| Case | Transverse real part at the axial equilibrium | Consequence |
| --- | --- | --- |
| 21253 | (1.309, 1.310) | Off-axis attractor |
| 20897 | (0.714, 0.715) | Off-axis attractor |
| 26471 | (2.357, 2.358) | Off-axis attractor |
| 180844 | (0.029, 0.030) | Off-axis attractor |
| 28756 | (−0.223, −0.222) | Axial sink |

The archive's growth bounds give a common trapping cylinder
$`|z|\le 200`$, $`|u|\le16`$. Indeed $`d>0.17`$, the axial forcing has
magnitude below $`1+16(1.65)`$ and, after axial entry,
$`\frac{d}{dt}\log|u|\le1.3+0.58(200)+1.03(8)-s`$. Apply the radial estimate
with the finite pre-entry axial bound as well to exclude forward blowup.
The cylinder absorbs bounded sets. At $`u=0,z=-e/d`$ the axial eigenvalue
is $`-d`$ and the planar pair has real part $`\lambda=\alpha-\beta e/d`$.
Hence Case 28756 has a locally asymptotically stable equilibrium.
Stability of the pictured knot is a separate question.

Off the invariant axis consider the corrected log radius

```math
L=\log|u|+\frac{\beta}{d} z,\qquad
\left|\dot L-\lambda\right|
\le s+|A|(2s)^{(n-2)/2}
+\frac{|\beta|}{d}\left(2|e|s+|f|(2s)^{n/2}\right).
```

The correction cancels the possibly large axial term exactly. For
$`s\le10^{-4}`$ the right side is below 0.002, using $`n\ge4`$ and the same
coefficient bounds. In each positive row, $`L`$ thus increases at speed
greater than 0.027 throughout that thin tube. Inside the cylinder take
$`L\ge\log(0.01)-200|\beta|/d`$. Every off-axis orbit eventually enters
this region since its complement in the cylinder has $`|u|<0.01`$.
The new inner boundary points strictly inward. The resulting connected
solid torus is separated from the axis by a positive distance.

A unit circle in the midplane of this torus keeps its winding number
one throughout forward evolution by uniqueness of solutions. Every
forward image of the torus thus meets every angular half-plane.
Nested compactness gives the same property for the limiting attractor.
This does not determine the number of loops in a sampled orbit.

## Anderson

Both [three-history maps](anderson-memory.md#the-exact-algorithm), Cases
54 and 449, have a connected global attractor and an asymptotically
stable diagonal fixed point. The separate irregular clouds still need
their own local certificates.

With the notation of the linked algorithm write $`M=\max_i |x_i|`$,
$`g_i=c+k\tanh x_i`$, $`D=\|d\|_2`$. Here $`|g_i|<6`$, $`k<4`$,
$`\sqrt{\lambda}>0.02`$ and $`|\mu|\le M+6`$. Since $`\sum d_i=0`$, one may
subtract any constant from all $`g_i`$ in the correction
$`\mu\langle d,g\rangle/(\lambda+D^2)`$.

- If $`D\ge24`$, then $`\|g\|_2<12`$ bounds the correction by $`(M+6)/2`$.
- If $`D<24`$ and $`|\mu|\le36`$, use
  $`D/(\lambda+D^2)\le1/(2\sqrt\lambda)`$ to bound it by 10,800.
- Otherwise $`x_i=g_i-\mu-d_i`$ all have sign opposite to $`\mu`$ and
  modulus above 6. Subtract the common saturation value
  $`c-k\mathrm{sign}(\mu)`$. The remaining norm is below
  $`16\exp(-12)`$, giving a correction below $`(M+6)/2`$.

Thus $`|x_{\rm new}|\le\max(10806,M/2+9)`$. The cube $`M\le11000`$ absorbs
every bounded set by successive three-step blocks, and its third image
is strictly interior.

The [scalar root argument](anderson-memory.md#one-scalar-root-two-algorithmic-outcomes)
gives uniqueness. The new checker also brackets the positive maximizer
of $`k\tanh t-t`$ between 1.26 and 1.27 or between 1.05 and 1.06, respectively,
by checking the two derivative signs. In both cases $`k\tanh(t_{\mathrm{right}})-t_{\mathrm{left}}<|c|`$,
so both extrema of $`g(x)-x`$ have the same strict sign.
The root lies beyond 3 in the direction of the sign
of $`c`$, since $`\tanh 3>0.99`$ and $`|c|+0.99k>3`$. Its derivative
$`g'<16\exp(-6)<1`$. At the diagonal root the correction has zero first
derivative since $`\mu=d=0`$. The linearized update shifts two coordinates
and appends $`g'`$ times the mean. Three steps have sup operator norm at
most $`g'`$, proving local attraction.

## Bounded flows and cavities

The [archived flow estimates](../results/shape_search_20261121/flows/README.md#equations)
and [cavity estimates](../results/wow_search_20261122/orbit/README.md#the-cavity-map)
also yield connected global attractors of zero three-dimensional volume.
The following bounds make that consequence explicit.

| Model | Cases | Strict absorbing region |
| --- | --- | --- |
| Cyclic harmonic | 132, 306, 967, 2160, 2479 | Cube of half-width 50 |
| Forced precession | 52506, 51256 | Ball of radius 10 |
| Pulsed optical cavity | 45941, 86780 | Field modulus at most 64 and absolute detuning at most 20 |

The harmonic forcing on axis $`i`$ has magnitude below $`50d_i`$.
The precession radius has upper derivative at most
$`\|t\|-\min_i D_{ii}\|v\|`$ away from zero, with
$`\|t\|<10\min_i D_{ii}`$. For the cavity,
$`|E^+|\le |P|+a|E|`$ and $`|T^+|\le(1-h)|T|+h|g|`$, with
$`|P|<64(1-a)`$ and $`|g|<20`$. Scalar comparison gives strict absorption
in each row. The two flows have constant negative divergence, and the
cavity diffeomorphism has constant determinant $`a^2(1-h)<1`$.
Applying volume contraction to the invariant set proves the zero-volume
claim. Internal basins and sampled components require separate arguments.

## Reproduction

Run both commands from the repository root with Python 3.10 or later.

```text
python research/atlas/ikeda.py
python research/atlas/extensions.py
```

The Ikeda checker uses integer intervals at scale $`10^{22}`$. It
evaluates sine and cosine after dividing by 32, with Taylor order 20,
remainder below $`10^{-19}`$ and five double-angle steps. Floating-point
elimination proposes a matrix whose quantized entries are rigorously
rechecked. No assumption on the accuracy of this proposal is needed.

For the other systems, the second command checks the coefficient bounds.
Only the standard library and the [equation records](../records/portrait-equations.json)
are needed. The checker uses rational inequalities, including explicit
Taylor bounds for the exponential after division of its argument by 16,
a geometric tail and four outward-rounded squarings. Floating-point
bisection only proposes inverse boxes. Both faces are rechecked with
rationals. Numerical inputs are enclosed to either side by
$`10^{-12}`$, including the binary64 lifts. Angular orders stay integral.
This is a computer-assisted mathematical proof with an executable
arithmetic certificate, without a proof-assistant formalization.
