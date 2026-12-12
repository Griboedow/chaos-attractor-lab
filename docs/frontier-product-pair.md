# Two exchanged components and a golden-mean shift

[Lab](../README.md) · [Rotor family](frontier-rotor.md) · [Verifier](../research/frontier/product_pair.py)

For every $`6.935\le B\le6.945`$ the rotor has a **local attractor with
exactly two connected components**. One step exchanges them. On a
hyperbolic subset of either component the second iterate is conjugate
to the two-sided golden-mean shift, in which the symbol L cannot follow
itself. The local attractor has all positive even least periods, no odd
periods, and topological entropy at least

```math
\frac12\log\frac{1+\sqrt5}{2}>0.2406
```

in nats per step. At the same parameters a larger **connected global
attractor** contains both components. Its complement of the pair
contains a [full three-shift](#a-full-three-shift-on-the-basin-boundary)
on the boundary of their basin. This is a locally maximal hyperbolic
set with one expanding direction. The global entropy is at least
$`\log 3`$.

For $`6.940\le B\le6.945`$ the entire closed cube of max-norm radius
$`10^{-6}`$ about $`(0.1,0.2,0.3)`$ enters the local trapping region
at step eight. In particular this covers $`B=6.94`$, including the
binary64 starting coordinates. Entry certifies attraction to the local
core. A single orbit need not be dense in it.

## Coordinates and verification

Take $`r=1/4`$ and $`a=-\arcsin(1/4)`$. Use the analytic diffeomorphism

```math
 F(x,y,z)=\left(z/4,\ \mathrm{Re}\,W,\ \mathrm{Im}\,W\right),
 \qquad W=e^{i(a+Bz)}(3+x+i y)/4.
```

The translation, scaling, rotation and permutation construction is the
one in the [rotor study](frontier-rotor.md). Only its ball argument is
needed here. None of the large-twist asymptotics is used.

Run `python research/frontier/product_pair.py` from the repository root
with Python 3.11 or later and `python-flint==0.9.0`. All tests are strict
interval inequalities in Arb at 128 bits. The endpoints below are exact
decimals. The formulas and subdivisions suffice to replay the proof.

Write $`S=x^2+y^2+z^2`$ and use a chart with coordinates
$`(\theta,\beta,S)`$ given by

```math
 x=\frac{\theta-a-\beta-2\pi}{4B},\qquad
 y+i z=\sqrt{S-x^2}\,e^{i\theta}.
```

In the boxes below, $`0\lt\theta\lt\pi`$ and the square root is
positive. Hence these formulas give a smooth embedding of a neighborhood
of each box, with inverse obtained by reading the polar angle, the norm
and the displayed linear relation. Use the same letters for boxes and
their images in physical space.

The two steps of the return are evaluated in order with $`k=-1,1`$
using

```math
\begin{aligned}
 \beta'&=\arctan\frac{y}{3+x},&
 \theta'&=a+Bz+\beta'+2\pi k,\\
 x'&=z/4,&
 S'&=(9+6x+S)/16.
\end{aligned}
```

The tested inequalities $`3+x>0`$ and $`-\pi\lt\theta'\lt0`$
at the middle step justify the angle convention. The second step restores
the initial chart. Keeping $`x'`$ directly reduces interval overestimation.

## Strict one-step trapping

| Box | $`\theta`$ | $`\beta`$ | $`S`$ |
| --- | --- | --- | --- |
| E | [0.99, 2.2] | [−0.16, 0.135] | [0.655, 0.6728] |
| Q | [1, 2.198] | [−0.155, 0.1345] | [0.6555, 0.6726] |

Bisect the twist interval. On each half, subdivide E into
$`512\times3\times2`$ equal closed cells in the indicated coordinate
order. On all 6,144 cells the verifier proves

```math
 E\subset\{z>0.64\},\qquad F(E)\subset\{z\lt-0.57\},\qquad
 F^2(E)\subset\mathrm{int}\,Q.
```

As $`Q\subset\mathrm{int}\,E`$ and $`F`$ is a diffeomorphism, the
compact neighborhood $`N=Q\cup F(E)`$ satisfies
$`F(N)\subset\mathrm{int}\,N`$. Its core
$`K=\bigcap_{n\ge0}F^n(N)`$ is invariant with equality and attracts
$`N`$ uniformly by nested compactness.

In the even iterates of $`N`$ the two pieces remain on opposite sides
of the plane $`z=0`$. Each piece is a decreasing sequence of nonempty
compact connected sets, so each intersection is connected and nonempty.
They are separated and fill $`K`$. The one-step inclusions force $`F`$
to exchange them.

For the entry check, subdivide $`[6.940,6.945]`$ into 256 equal closed
intervals. On each one, propagate the whole initial cube for seven
steps in physical coordinates, also carrying $`S`$ by its recurrence.
At step eight the update with $`k=1`$ gives all three coordinates
strictly inside Q.

For comparison, $`\|F(p)\|\le3/4+\|p\|/4`$ puts the closed ball of
radius two strictly inside itself and absorbs every bounded set.
Intersecting its forward images gives a connected global attractor.
This ball contains $`N`$ by the bounds on $`S`$ and the same radial
inequality, so its core contains $`K`$. The inclusion is strict by
connectedness. In particular the global core must contain points of
$`z=0`$ excluded from the local one.

## Two return branches

Set $`G=F^2`$ and work inside Q. Use two boxes with common transverse
rectangle $`D=[0.012,0.134]\times[0.665,0.6724]`$ in $`(\beta,S)`$.
Their angular intervals are

```math
 I_L=[1.24,1.416],\qquad I_R=[1.636,1.918].
```

Write $`G=(g,h)`$ in this chart, where $`g`$ is the returned angle.
For each twist half and each box, subdivide the angular coordinate
into 64 closed intervals. On all 256 subboxes the verifier checks
$`h\in\mathrm{int}\,D`$ and the derivative inequalities below.
On the four full angular faces it verifies

```math
\begin{aligned}
1.416&\lt g(1.24,D)\lt1.636,& g(1.416,D)&>1.918,\\
g(1.636,D)&>1.918,& g(1.918,D)&\lt1.24.
\end{aligned}
```

Each comparison holds for every point of the indicated face.
For $`H=DG`$, $`w=(1,0.55,0.032)`$, $`\lambda=0.98`$ and signs
$`\sigma_L=1,\ \sigma_R=-1`$, the derivative checks are

```math
 1+\sum_{j=2}^3w_j|H_{1j}|\lt\lambda\sigma_i H_{11},\qquad
 \sum_{j=1}^3w_j|H_{kj}|\lt\lambda w_k\quad(k=2,3).
```

The code differentiates the two physical-coordinate updates and the
angle and squared-norm formulas by the chain rule. In particular
$`d\beta'=((3+x)\,dy-y\,dx)/((3+x)^2+y^2)`$.

## Exact symbolic dynamics

The angle is strictly increasing on L and decreasing on R for each
fixed transverse input $`v\in D`$. By the face tests, for each allowed
edge $`L\to R,\ R\to L,\ R\to R`$ and each angle $`u`$ in the target
interval there is a unique source angle $`b_i(u,v)`$ in the interior
of the source interval with $`g(b_i(u,v),v)=u`$. There is no
$`L\to L`$ transition.

Fix any allowed bi-infinite word $`i_n`$. On sequences with
$`\theta_n\in I_{i_n}`$ and $`v_n\in D`$ use the simultaneous update

```math
 \widetilde\theta_n=b_{i_n}(\theta_{n+1},v_n),\qquad
 \widetilde v_{n+1}=h(\theta_n,v_n).
```

In the norm $`\sup_{n,j}|p_{n,j}|/w_j`$ for differences, both rows are
Lipschitz with constant at most $`\lambda`$. For the inverse angle this
follows by implicit differentiation, dividing the first row bound by
$`|H_{11}|`$. The domains are rectangles, so the derivative bounds
apply along segments. Completeness gives a unique fixed sequence,
a genuine full $`G`$-orbit in Q. Its entire $`F`$-orbit lies in $`N`$
and thus in $`K`$.

The state at time zero depends continuously on the word. Indeed a
convergent sequence of words admits subsequential limits of its orbit
sequences by product compactness, and every such limit is the unique
orbit of the limiting word. Distinct words give different states by
disjointness of the boxes and invertibility of $`G`$. This yields
a topological conjugacy on the compact invariant subset.

The number of allowed length-$`n`$ words is the Fibonacci number
$`F_{n+2}`$ with $`F_1=F_2=1`$. The resulting entropy for $`G`$ is
$`\log((1+\sqrt5)/2)`$, giving the stated bound per step of $`F`$.
The constant R word realizes least $`G`$-period one. For each
$`n\ge2`$ the repeating block $`LR^{n-1}`$ has least period $`n`$.
Every least period doubles for $`F`$ because the two components are exchanged.

## Uniform hyperbolicity

Use the weighted max norm above in each tangent space, and write
$`(u,v)`$ for angular and transverse increments with
$`|v|_w=\max(|v_1|/w_2,|v_2|/w_3)`$. The first row estimate sends
the cone $`|u|\ge|v|_w`$ strictly inside itself and increases the norm by
at least $`1/\lambda`$. The transverse rows imply that the inverse
derivative sends $`|u|\le|v|_w`$ strictly inside itself and expands by
at least the same factor. These strict statements concern nonzero vectors.

At any orbit point, pull back the transverse planes from time $`n`$
by $`DG^n`$ and take a convergent subsequence in the Grassmannian.
Vectors in the limit plane contract forward by at least the factor
$`\lambda`$ per step, since every finite segment obeys the inverse
cone bound. The subspace of forward-bounded vectors contains this
plane and has dimension at most two because it excludes the angular
axis. Hence the limit plane is unique. The analogous forward transport
of angular lines from time $`-n`$ gives the unique backward-bounded
line. The strict cone inclusions make the two spaces complementary.
They are invariant by their boundedness characterizations and continuous
by the same compactness and uniqueness argument along converging base
points. This proves uniform hyperbolicity on the coded subset. The
other component carries its image under the diffeomorphism $`F`$.

## A full three-shift on the basin boundary

The connected global attractor also contains a subsystem conjugate to
the **full two-sided shift on three symbols** disjoint from the local
pair. Its entropy is $`\log 3`$ per step of $`F`$ and it contributes
exactly $`3^n`$ points fixed by the $`n`$th iterate within this subsystem.
In particular it has all least periods, including period three.
The construction below also shows that every point of this subsystem
belongs to the boundary of the local basin.

Let $`m_j\in\{-1,0,1\}`$ be arbitrary for $`j\in\mathbb Z`$.
For sequences $`|z_j|\le L=0.64`$ define

```math
\begin{aligned}
 S_j&=0.6+\frac{3}{32}\sum_{k\ge0}16^{-k}z_{j-2-k},
 &R_j^2&=S_j-z_{j-1}^2/16,\\
 x_j&=z_{j-1}/4,
 &y_j&=(-1)^{m_{j-1}}\sqrt{R_j^2-z_j^2},\\
 \beta_j&=\arctan\frac{y_j}{3+x_j},
 &\eta_j&=(-1)^{m_{j-1}}\arcsin(z_j/R_j).
\end{aligned}
```

The initial term and sum give the bounded solution of the squared-norm
recurrence. Now $`m_j\pi+\eta_{j+1}`$ is an argument of
$`y_{j+1}+i z_{j+1}`$ by the prescribed sign. Hence a fixed sequence of

```math
 T_j(z)=\frac{m_j\pi-a-\beta_j+\eta_{j+1}}{B}
```

yields a genuine two-sided orbit. The recurrence gives the required
moduli and the fixed-point equation gives the angles.

First clip each output to $`[-L,L]`$. This produces a contraction
on the complete space of bounded sequences in this range. Here are the
bounds used by `verify_external` in the [same verifier](../research/frontier/product_pair.py).
Put $`s_\pm=0.6\pm L/10`$, $`A=s_{-}-L^2/16`$, $`D=A-L^2=0.1008`$.
Then $`s_-\le S_j\le s_+`$, $`R_j^2\ge A`$ and $`|y_j|\ge\sqrt D`$.
In the sequence sup norm, bounds on the Lipschitz constants of
$`R_j^2,y_j,\beta_j,\eta_j`$ respectively are

```math
\begin{aligned}
 P&=1/10+L/8,& Y&=(P+2L)/(2\sqrt D),\\
 C&=\frac{Y+\sqrt{s_+}/(4(3-L/4))}{3-L/4},
 &J&=\frac{1+LP/(2A)}{\sqrt D}.
\end{aligned}
```

For the last estimate differentiate the arcsine, obtaining up to sign
$`(dz_j-z_j\,d(R_j^2)/(2R_j^2))/|y_j|`$.
The bound $`(C+J)/B\lt0.63`$ survives clipping.

### Why clipping is inactive

At the unique clipped fixed point, the bounds
$`|\beta_j|\le\arctan(\sqrt{s_+}/(3-L/4))`$ and
$`|\eta_j|\le\arcsin(L/\sqrt A)`$ already give

| Symbol | Interval containing the **unclipped** $`T_j`$ |
| ---: | --- |
| −1 | $`(-0.64,-0.20)`$ |
| 0 | $`(-0.17,0.25)`$ |
| 1 | $`(0.27,\infty)`$ |

The only possible contact is $`m_j=1,\ z_j=L`$.
Suppose this occurs. Then $`y_{j+1}\lt0`$ and the squared radius
two steps later is unusually large. More precisely,

```math
\begin{aligned}
 |\beta_j|&\le b_0=\arctan\frac{\sqrt{s_+-L^2}}{3-L/4},\\
 \beta_{j+1}&\le-b_1=-\arctan\frac{\sqrt D}{3+L/4},\\
 R_{j+2}^2&\ge A_2=9/16+3L/32+s_-/16-L^2/16.
\end{aligned}
```

Consequently $`z_{j+1}\ge-v`$ even after clipping, where

```math
 v=\frac{\pi+a-b_1+\arcsin(L/\sqrt{A_2})}{B},\qquad 0\lt v\lt L.
```

The negative sign of $`y_{j+1}`$ now gives
$`\eta_{j+1}\le\arcsin(v/\sqrt A)`$. Substitution yields

```math
 T_j\le\frac{\pi-a+b_0+\arcsin(v/\sqrt A)}{B}\lt0.638\lt L,
```

a contradiction. This proves existence and uniqueness without clipping.
The three disjoint coordinate ranges identify every symbol. Invertibility
then identifies the entire word from a single state. Coordinatewise
compactness and the uniformly convergent series for $`S_j`$ show
continuity in the word, as in the two-branch construction above.
This proves the conjugacy. All these points are in the global attractor
by boundedness of their two-sided orbits. They stay outside the local
attractor because they never enter $`z>0.64`$, whereas every point
of the local core visits that half-space at least every other iterate.

### The entire invariant set in a slab

The external shift is exactly the maximal invariant set in

```math
 H=\{(x,y,z):x^2+y^2+z^2\le1,\quad |z|\le0.64\}.
```

Indeed any full orbit staying in H has the bounded squared-norm
solution above, so $`|y_j|\ge\sqrt D`$ throughout. Choose the integer
$`m_j`$ for which $`a+Bz_j+\beta_j=m_j\pi+\eta_{j+1}`$ with parity
determined by the sign of $`y_{j+1}`$. The verifier gives

```math
 |m_j|\pi\le BL-a+\arctan\frac{\sqrt{s_+}}{3-L/4}
                  +\arcsin\frac{L}{\sqrt A}\lt 2\pi.
```

Thus only the three stated symbols are possible, and uniqueness for
that word identifies the orbit. Conversely every coded orbit lies
strictly in the interior of H by the clipping proof and $`S_j\le0.664`$.
This proves local maximality.

### One expanding direction throughout the external shift

There is no nonzero tangent solution
$`v_{j+1}=DF(p_j)v_j`$ bounded for all integer times along any coded
orbit $`p_j`$. Write $`\delta x_j,\delta y_j,\delta z_j`$ for the
components of $`v_j`$. The linearized squared-norm recurrence
has a unique bounded solution $`\delta S_j`$ given by the same series
with constant term removed and $`z`$ replaced by $`\delta z`$. Also
$`\delta x_j=\delta z_{j-1}/4`$. Since all signs are locally constant
at each step, differentiating the angle equation along the orbit
gives the linearization of the unclipped fixed-point identity.
The row estimates above imply

```math
 \|\delta z\|_\infty\le\frac{C+J}{B}\|\delta z\|_\infty.
```

Hence $`\delta z=0`$, which forces $`\delta x=\delta S=\delta y=0`$.

Compactness of the unit tangent bundle over this set gives an integer
$`M\ge1`$ such that every unit vector grows in norm past two at some
time $`|k|\le M`$. Otherwise a convergent subsequence would yield a
nonzero bounded solution. For a forward-bounded vector put
$`U_j=\sup_{i\ge j}\|v_i\|`$. For each $`i\ge j+M`$ its norm is
at most $`U_j/2`$ by the growth property based at time $`i`$.
Thus $`U_{j+M}\le U_j/2`$, and $`U_0`$ is bounded by the maximum norm
over the first M iterates including time zero. Compactness bounds this
maximum by a uniform constant times $`\|v_0\|`$. The same exponential
estimate holds in reverse for backward-bounded vectors.

At periodic points no multiplier can have modulus one, since a
corresponding eigenvector would give a nonzero bounded real solution
by taking real or imaginary parts. The forward- and backward-bounded
subspaces there are complementary. Periodic words are dense, so at
any point we may take limits of such pairs in the Grassmannians,
passing to a subsequence of fixed dimensions. The uniform estimates
pass to the limits. Their intersection is trivial by the bounded
solution argument, and their dimensions add to three. They therefore
equal the entire forward- and backward-bounded subspaces. Uniqueness
implies continuity of the splitting by the same limit argument,
and boundedness makes it invariant. This proves uniform hyperbolicity.

The expanding dimension is constant because a full shift has a dense
orbit, for instance one concatenating all finite words. At the all-zero
fixed point $`(0,\sqrt{3/5},0)`$ put $`b=B\sqrt{3/5}`$. Direct
differentiation gives the characteristic polynomial

```math
 t^3-(b+1/16)t^2+(b/16+1/64)t-1/64.
```

The verifier brackets both the trace and a real root in $`(5,5.5)`$.
The remaining two roots have sum of modulus below $`1/2`$ and product
of modulus below $`1/320`$. Either root of modulus at least one would
force the other to have modulus below $`1/320`$, contradicting the sum
bound. The expanding subspace is therefore one-dimensional.

## Arcs entering the local basin

Take any external coded orbit. Retain its symbols through $`j=-3`$,
put $`m_{-2}=m_{-1}=0`$ and prescribe any $`z_0\in[0.61,0.62]`$.
Solve the same sequence equations on negative indices only. The
contraction proof is unchanged. The last two symbols preclude an
upper contact there, and any earlier putative contact has both
subsequent indices available for the argument above.

This constructs a continuous arc of states at time zero. Indeed
uniqueness and compactness give continuity in the prescribed terminal
coordinate, which itself distinguishes the states. For the two zero
symbols, both $`z_{-1},z_{-2}`$ lie in $`[-0.17,0.25]`$ and
$`y_0>0`$. Enclose the terminal states using

```math
 S_0=9/16+3z_{-2}/32+S_{-1}/16,\qquad
 S_{-1}\in[0.536,0.664],\qquad
 x_0=z_{-1}/4,\quad y_0=\sqrt{S_0-x_0^2-z_0^2}.
```

Propagation of this whole enclosure for two steps puts the arc
strictly in Q at time two, uniformly in the twists under consideration.
The arc therefore has a bounded full orbit in the global attractor
and belongs to the local basin.

In backward time every such orbit approaches the given coded orbit.
If two pasts agree in symbols through index $`j`$, the sup difference
of their $`z`$ coordinates up to $`j`$ is at most 0.63 times the
sup difference up to $`j+1`$. This follows from the same contraction
estimate since only one future coordinate is used. Iteration gives
exponential agreement into the past, also in $`x,y`$ by their
Lipschitz formulas. For the all-zero word the reference point is
the fixed point $`(0,\sqrt{3/5},0)`$.

Finally, apply the construction to the coded orbit shifted forward
$`n`$ steps, then go back $`n`$ steps from its terminal arc.
The resulting points still enter the local basin and tend to the
original coded state as $`n\to\infty`$ by the uniform estimate.
The external shift is compact, invariant and disjoint from the local
core, so none of its points belongs to that basin. It lies on the
basin boundary both in ambient space and relative to the global attractor.
