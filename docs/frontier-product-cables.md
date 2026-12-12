# One hyperchaotic system, arbitrarily many components in a section

The full attractor is connected and has two positive Lyapunov exponents.
A three-dimensional section can have **one, nine or twenty-seven connected
components**, even when the full dynamics are topologically conjugate. In
fact every power of three occurs. The sections are not invariant under the
map and so are not themselves attractors of this iteration.

| Winding $`a`$ | [Sampler](../research/frontier/product_cables.py) name | First layer in the section | Number of components at successive depths |
| ---: | --- | --- | --- |
| 5 | `knot` | One $`T(6,-5)`$ torus knot | 1, 1, 1, … |
| 9 | `split` | Three trefoils | 3, 9, 9, … |
| 27 | `rosette` | Three $`T(2,-9)`$ torus knots | 3, 9, 27, 27, … |

The knots in the table are centerlines of finite-stage tubes. Each limiting
component of the section is a solenoid, an inverse limit of circles.

## Map and trap

Put $`\mathbb T=\mathbb R/\mathbb Z`$ and $`e(t)=\exp(2\pi i t)`$.
For any odd integer $`a`$ define on $`\mathbb T^2\times\mathbb C`$

```math
F_a(u,v,z)=\left(2u,\;a u+3v,\;
       r e(v)+\lambda e(u-v)z\right),\qquad
r=\frac78,\quad \lambda=\frac1{10}.
```

The first two coordinates are taken modulo one. Let $`B_a`$ be that base
map and $`N=\mathbb T^2\times\{|z|\le1\}`$. Since
$`r+\lambda=39/40\lt1`$, the compact tube maps strictly inside itself.
Its forward images are nested, compact and connected. Their intersection
$`K_a`$ is nonempty, connected and uniformly attracts the tube by compactness.
Every point in the intersection has a predecessor there, by taking a
convergent subsequence of predecessors in successively deeper images.
Thus $`F_a(K_a)=K_a`$.

In fact the attraction is global. The base is onto, so every base point has
at least one lift in $`K_a`$ by nestedness. Two points above the same base
approach one another by the exact factor $`\lambda`$ on every forward step.
The distance from $`F_a^n(u,v,z)`$ to $`K_a`$ is at most
$`\lambda^n(|z|+1)`$, uniformly on bounded sets.

## The six separated branches

For a target $`(u,v)`$ the base predecessors are

```math
s=(u+i)/2,\qquad t=(v-a s+j)/3\pmod1,\qquad
i\in\{0,1\},\quad j\in\{0,1,2\}.
```

The residues $`2j-a i`$ give every class modulo six once, because $`a`$ is
odd. The six centers $`r e(t)`$ form a regular hexagon with nearest-center
distance $`r`$. The target disks have radius $`\lambda`$ and are disjoint
since $`2\lambda\lt r`$. This proves injectivity on $`N`$ and uniquely
identifies the past of each point of $`K_a`$.

Conversely, for any infinite base history $`(u_{-k},v_{-k})_{k\ge0}`$
with compatible predecessors, the nested fiber disks converge to the point

```math
z=\sum_{k\ge1}r\lambda^{k-1}e\left(
 v_{-k}+\sum_{j=1}^{k-1}(u_{-j}-v_{-j})\right).
```

This is continuous in the history by uniform convergence. The resulting
continuous bijection from a compact space to $`K_a`$ is a homeomorphism
and intertwines the history shift with $`F_a`$. The coordinate change
$`(u,v)\mapsto(u,w)=(u,v+a u)`$ turns the base into
$`(u,w)\mapsto(2u,3w)`$. Applying the same change to the whole history
identifies each $`K_a`$ with the product of the dyadic and triadic solenoids.
This proves the conjugacy for all the windings in the table.

## Entropy, measure and periodic orbits

Encode a two-sided sequence of pairs
$`(i_t,j_t)\in\{0,1\}\times\{0,1,2\}`$ by

```math
u_t=\sum_{k\ge0}\frac{i_{t+k}}{2^{k+1}},\qquad
w_t=\sum_{k\ge0}\frac{j_{t+k}}{3^{k+1}}\pmod1 .
```

These coordinates give compatible histories. This is a continuous factor
of the full six-symbol shift onto $`K_a`$. Surjectivity follows by taking
the binary and ternary leading digits from representatives in $`[0,1)`$
at each time. Hence the dynamics are topologically mixing, with dense
periodic points and topological entropy at most $`\log 6`$.

Put independent uniform weights on the six symbols. The resulting invariant
probability on $`K_a`$ projects to Haar area on the base, is mixing and
has full support. The digit coding is one-to-one almost everywhere since
the ambiguous expansions at any of countably many times have zero measure.
The resulting metric entropy is $`\log 6`$, giving the matching lower
bound for topological entropy.

This probability is physical. Almost every point of $`K_a`$ for that
measure is generic by the ergodic theorem, applied to a countable dense
family of continuous observables. Disintegrating over the base gives a
generic lift for Haar-almost every base point. Every other point above
such a base has the same limiting averages by exponential approach and
uniform continuity on the compact part of its orbit. Thus the basin has
full product volume on $`\mathbb T^2\times\mathbb C`$.

There are exactly $`(2^n-1)(3^n-1)`$ points fixed by $`F_a^n`$.
Those are the counts for the two base factors, and over each fixed base
point the $`n`$-step fiber map is a strict affine contraction with one fixed
point. Its periodic orbit lies in $`K_a`$. Every least period occurs, as
seen already from the doubling coordinate $`1/(2^n-1)`$ modulo one with
$`w=0`$.

## Exact Lyapunov spectrum

Write $`A=\left(\begin{smallmatrix}2&0\\a&3\end{smallmatrix}\right)`$.
For a point on the attractor the derivative has the factorization

```math
DF_a^n=
\begin{pmatrix}I&0\\ C_nA^{-n}&I\end{pmatrix}
\begin{pmatrix}A^n&0\\0&\lambda^n Q_n\end{pmatrix},
```

where $`Q_n`$ is a planar rotation. The one-step derivative of the fiber
coordinate in the base directions is bounded on $`N`$ by some $`M`$.
The chain rule gives

```math
\|C_nA^{-n}\|\le M\sum_{j=0}^{n-1}\lambda^j\|A^{-j-1}\|.
```

The sum is uniformly bounded because $`A`$ is conjugate by a fixed matrix
to $`\mathrm{diag}(2,3)`$. The first factor and its inverse are uniformly
bounded. The singular values of the product therefore differ from those of
the diagonal model by bounded factors. At **every** point of $`K_a`$ the
logarithmic singular-value rates are

```math
\log 3,\qquad\log 2,\qquad-\log 10,\qquad-\log 10.
```

In particular both expanding directions occur for the physical measure,
whose support is the full attractor.

## The section and its connected components

Set $`v=0`$ and embed the remaining coordinates into three-space by

```math
(u,z)\longmapsto
\left((R+\mathrm{Re}\,z)\cos(2\pi u),
      (R+\mathrm{Re}\,z)\sin(2\pi u),\mathrm{Im}\,z\right),
\qquad R=11/8.
```

This is an embedding of the solid torus because $`R>1`$. On the first
layer the centers satisfy $`z=r e(t)`$ and $`6t+a u=0`$
modulo one. Thus they form the torus link $`T(6,-a)`$. A section point
typically leaves the section immediately, since the next second coordinate
is $`a u`$.

To count components at depth $`k`$, work in the diagonal coordinates
$`(u,w)`$. At time zero the section imposes $`w=a u`$. At time $`-k`$
the possible base points form

```math
H_k=\{(s,t)\in\mathbb T^2:3^k t-a\,2^k s=0\pmod1\}.
```

There are exactly $`g_k=\gcd(3^k,a\,2^k)=3^{\min(k,\nu_3(a))}`$
disjoint circles. Indeed divide both integer coefficients by their gcd.
The resulting primitive integer linear form is a torus coordinate by
Bézout's identity, and its value is one of $`g_k`$ equally spaced choices.
At this stage each circle carries a disk of radius $`\lambda^k`$ in each
fiber, with disjoint tubes by injectivity. The centerline parameter
identifies each tube with its circle times a disk.

The bonding map from $`H_{k+1}`$ to $`H_k`$ is $`(s,t)\mapsto(2s,3t)`$.
It is an onto six-sheeted covering and sends each component onto a component.
For $`k\ge\nu_3(a)`$ the component counts agree, so the component map is a
bijection and each restriction is a degree-six covering in compatible
orientations. Explicitly, the primitive tangent vector
$`(3^{k+1},a2^{k+1})/g_{k+1}`$ maps to six times the one at level $`k`$.
The inverse limit of each resulting chain is the connected six-adic
solenoid. By the history homeomorphism this inverse limit is exactly the
section. Its component count is $`3^{\nu_3(a)}`$. Choosing $`a=3^j`$
realizes arbitrarily many components.

## Dimensions

Over a small base chart, label successive inverse choices continuously.
For equal base points two histories agreeing on exactly the first $`k`$
choices have fiber distance between $`(r-2\lambda)\lambda^k`$ and
$`2\lambda^k`$ by the separated disks. For a fixed label sequence the
fiber coordinate is uniformly Lipschitz in the base. Indeed the derivative
of the $`j`$-th inverse base branch is $`A^{-j}`$ and these norms are
summable. Thus the argument in each term of the fiber series has a uniform
Lipschitz bound, and the geometric sum converges.

Use the distance $`\lambda^k`$ on label sequences with common prefix of
length $`k`$. The preceding bounds make the chart map from base and labels
to the attractor bi-Lipschitz. For the lower bound first compare labels at
one base point, then use the Lipschitz estimate for moving that point and
the fact that base distance is itself controlled by total distance.
A label ball of scale $`\lambda^k`$ has uniform Bernoulli mass $`6^{-k}`$.
Taking products with one- or two-dimensional chart volume gives matching
upper and lower power bounds on ball mass. Consequently the Hausdorff
dimensions are

```math
\dim_H K_a=2+\frac{\log6}{\log10},\qquad
\dim_H(K_a\cap\{v=0\})=1+\frac{\log6}{\log10}.
```

## Kernel-checked results

The [Lean proof](../research/frontier/product_cables.lean) works in
the exact model coordinates, representing each angle by a unit complex
number. The main formal statements are as follows.

| Theorems in the Cable namespace | Scope |
| --- | --- |
| `cable_result`, `connected` | Strict trapping, global exponential approach, connected core, mixing and density of periodic points |
| `disk_gap`, `embedding` | Separation by at least $`27/40`$ and injectivity on the tube for odd winding |
| `entropy` | Exact Mathlib cover entropy of the core, $`\log 6`$ |
| `fixed_count`, `least_period` | Exact fixed-point counts for every positive iterate and realization of every least period |
| `product_conjugacy` | Dynamical homeomorphism onto the product of the dyadic and triadic solenoids |
| `section_components`, `all_components` | Exact component count for every odd winding, including all ten displayed choices |
| `component_solenoid`, `noninvariant` | Every section component is homeomorphic to the six-adic solenoid. The section fails forward invariance. |

For the entropy equality, the formal proof uses separated grids in the
two base coordinates and a matching upper bound by covers. Contraction
permits a single fixed finite mesh in each complex disk for all orbit
lengths. The measure, spectrum, dimension, finite-stage knot type and
rendering statements use the written arguments.

## Reproduction

Run `python research/frontier/product_cables.py` for consistency checks.
The [sampler](../research/frontier/product_cables.py) accepts the variant
names in the table or an odd integer. It stratifies $`u`$ into equal bins
using their midpoints, sets $`v=0`$ and draws twelve inverse digits with
NumPy PCG64 seed 20261212. Truncating the series introduces less than
$`10^{-12}`$ spatial error per point in exact arithmetic. Binary64 rounding
is separate. These section samples use independent choices of past.

```python
from research.frontier.product_cables import sample

knot = sample("knot", 250_000)
rosette = sample("rosette", 250_000)
```

The optional `atlas=True` applies the same rigid rotation to every variant,
aligning a 70° elevation at −45° azimuth with the atlas camera at 27°
elevation and −45° azimuth. Distances and the history choices are unchanged.


### Lean replay

Use the [atlas preparation](atlas-models.md#reproduction) with Lean 4.24.0
and the pinned Mathlib checkout. From the repository root run

```sh
(
  set -eu
  work=$(mktemp -d)
  trap 'rm -rf "$work"' EXIT
  cp research/atlas/formal/*.lean research/frontier/product_cables.lean "$work/"
  cd "${MATHLIB:-../mathlib4}"
  lake env bash -eu -c '
    cd "$1"
    export LEAN_PATH="$1:$LEAN_PATH"
    for m in Attraction Models ModelDynamics ModelEntropy
    do
      lean -DwarningAsError=true -o "$m.olean" "$m.lean"
    done
    lean -DwarningAsError=true product_cables.lean
  ' bash "$work"
)
```

All eleven dependency reports contain only `propext`, `Classical.choice`
and `Quot.sound`.
