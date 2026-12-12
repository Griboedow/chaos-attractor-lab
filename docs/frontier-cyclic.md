# Cyclic trapping and entropy from strip crossings

[Lab](../README.md) · [Cascade](frontier-cascade.md) · [Islands](frontier-islands.md) · [Lean sources](../research/frontier/formal/) · [Checker](../research/frontier/formal/cyclic_check.py)

A certified return box gives a way to count connected components. Crossings of two or more strips inside it give a **full shift factor on a compact invariant subset of one component**. The resulting entropy bound concerns the actual attracting set, including when the initial strip test was carried out on a much larger finite box.

The Lean proofs apply to continuous maps of metric spaces. They do not require invertibility, differentiability or contraction in the transverse variables. The [cascade](frontier-cascade.md) and [island](frontier-islands.md) computations supply the hypotheses separately by interval arithmetic. The distinction between these checks matters. The kernel proves the implications for all admissible inputs. The Arb programs check the enclosures for the particular parameters.

## Counting the components

Let $`F`$ be continuous, $`k\ge 1`$ and $`N`$ a compact, nonempty, connected set. The two tests are

```math
F^k(N)\subset\mathrm{int}\,N,\qquad
N\cap F^j(N)=\varnothing\quad(1\le j\lt k).
```

Write $`R=F^k`$. Define

```math
C=\bigcap_{m\ge0}R^m(N),\qquad C_i=F^i(C),\qquad
A=\bigcup_{0\le i\lt k}C_i.
```

The [trapping theorem](atlas-formal.md) gives compactness, nonemptiness, equality $`R(C)=C`$ and uniform attraction of $`N`$ along returns. The sets $`R^m(N)`$ are connected. If $`C`$ split into two nonempty disjoint closed parts, disjoint open neighborhoods of the parts would cover all sufficiently late stages. Each such stage would meet both neighborhoods, contradicting connectedness.

Each $`C_i`$ is compact and connected. Suppose $`0\le i\lt j\lt k`$ and the two phases meet. Applying $`F^{k-j}`$ to a common point gives a point of $`C`$ in $`F^{k-j+i}(N)`$, contradicting the second test. This forward argument also handles noninjective maps. The finitely many disjoint compact phases are exactly the components of $`A`$. The map takes each phase onto the next, including the last onto the first.

An explicit open attracting neighborhood is

```math
U=\bigcup_{j=0}^k F^{-j}(\mathrm{int}\,N).
```

For an open $`V`$ containing $`A`$, the intersection of its first $`k`$ preimages, starting at time zero, contains $`C`$. All sufficiently late return images of $`N`$ lie there. Every point in $`U`$ enters $`N`$ in at most $`k`$ steps. Splitting the remaining time into full returns and a remainder proves uniform attraction throughout $`U`$.

[**CyclicCore.lean**](../research/frontier/formal/CyclicCore.lean) proves this argument. The exact count in `Cyclic.Block.component_count` is the cardinality of the image of the mathematical connected-component map on $`A`$.

## From face inequalities to a full shift

Let $`p`$ be a continuous real coordinate. An interval $`[l,r]`$ specifies the strip of all points in $`N`$ with $`l\le p\le r`$. Choose an integer stride $`s\ge1`$ and put $`H=R^s`$. A link from one strip to $`[u,v]`$ means that the two starting faces $`p=l,r`$ map to opposite sides of the target under $`p\circ H`$. Either orientation is allowed. The inequalities must hold for all points of each face.

Choose $`b\ge2`$ starting strips separated by positive gaps. For each, certify a chain of $`d\ge1`$ links ending in the same interval containing all the starting intervals. The intermediate strips and orientations may vary with the letter. Require one continuous path in the box crossing the common interval. A straight coordinate line supplies this path in any [homeomorphic box chart](../research/frontier/formal/CyclicCharts.lean).

Take any path crossing the common interval. Restrict it to a subarc between a last hit at one chosen starting face and a first hit at the other. The intermediate value theorem keeps the whole subarc inside the chosen strip. Applying $`H`$ produces a crossing of the next interval. Repeating the restriction through the chain gives another crossing of the common interval. The parameter intervals are nested and the first letter remains fixed throughout. This is the [subarc argument](../research/frontier/formal/CyclicCrossings.lean).

Set $`G=H^d=F^{ksd}`$. For any infinite word $`w`$ consider

```math
E_m(w)=R^m(N)\cap
\bigcap_{i=0}^{m-1}G^{-i}(\text{strip }w_i).
```

These are decreasing compact sets. They are nonempty because the crossing construction first produces a crossing in $`R^m(N)`$ after $`m`$ arbitrary chains, then follows the first $`m`$ prescribed letters. Compactness yields an orbit in $`C`$ with the entire prescribed itinerary. See [CyclicWords.lean](../research/frontier/formal/CyclicWords.lean).

Let $`Y`$ consist of all points of $`C`$ staying in the union of the starting strips at every nonnegative $`G`$-time. It is compact and forward invariant. The itinerary map $`q`$ on it is continuous because distinct letters are separated by a positive distance. It maps onto the full one-sided shift and satisfies $`qG=\sigma q`$. Since the shift is onto, every word occurs on every $`G^n(Y)`$. Intersecting these decreasing sets with the closed fiber of that word shows the word occurs on

```math
K=\bigcap_{n\ge0}G^n(Y),\qquad G(K)=K,\qquad q(K)=\{1,\ldots,b\}^{\mathbb N}.
```

This [full shift factor](../research/frontier/formal/CyclicShift.lean) allows multiple points per word. In particular a periodic symbolic word alone does not force its chosen lift to be periodic.

## Entropy in units of one update

For every $`m`$ there are $`b^m`$ initial states whose $`ksdm`$-step orbit segments are separated at one fixed positive resolution. Choose one lift per word. Two different words disagree at some position $`i\lt m`$ and therefore land in separated strips at time $`ksdi`$. The separation in phase space follows from uniform continuity of $`p`$ on the compact block.

The initial states may even be taken in any prescribed component $`C_j`$. For $`j>0`$, lift each state in $`C`$ through $`F^{k-j}:C_j\to C`$. The delay $`k-j`$ is shorter than one full chain. For $`j=0`$ take delay zero. The same length and separation bound still work. Mathlib's dynamical net characterization of entropy then gives

```math
h_{\mathrm{top}}(F|_A)\ge\frac{\log b}{ksd}>0.
```

[**CyclicEntropy.lean**](../research/frontier/formal/CyclicEntropy.lean) proves the bound for $`A`$ and also for orbit segments starting in each component. A single component need not be invariant under one update.

## Two specializations

### Island chains

For the [island certificates](frontier-islands.md), $`s=1`$ and the chain length $`d`$ is the number of interval pairs in a row's list of successive links. [CyclicIslands.lean](../research/frontier/formal/CyclicIslands.lean) converts the entire finite list of face conditions into the general theorem. The target interval must be common to all chains and contain every starting interval. The strict return, early exclusion and face tests are premises of `Cyclic.Islands.Window.certified`.

The inverse coordinate transformation first undoes the centered frame and then subtracts the two shear functions at the recovered first coordinate. [CyclicTwist.lean](../research/frontier/formal/CyclicTwist.lean) constructs the chart from a supplied frame homeomorphism and any two continuous shear functions. This covers the polynomial and affine cases. The matrix enclosures and the verification of their invertibility remain in [islands.py](../research/frontier/islands.py).

### Cascade windows

The theorem `Cyclic.Twist.certified` uses the concrete real twist map and the chart inverse to

```math
(w,t_1,t_2)\longmapsto P_0+h w(u,v,1)+h^2(t_1,t_2,0),\qquad h>0.
```

For $`r=1/4`$ and $`a=-\arcsin(1/4)`$, the map is

```math
F(x,y,z)=(rz,\mathrm{Re}\,W,\mathrm{Im}\,W),\qquad
W=e^{i(a+Bz)}(1-r+rx+i r y).
```

In this chart take the closed box

```math
[-0.949,2.850]\times[-0.075,0.375]\times[-8.75,0.65].
```

Apart from positivity of $`k`$ and $`h`$, the theorem assumes just three tests on the box.

1. At all times $`1,\ldots,k-1`$ the longitudinal coordinate is outside its original interval.
2. At time $`k`$ both transverse coordinates are strictly inside their original intervals.
3. At time $`k`$ the new longitudinal coordinate equals $`w(w-1.91)+e`$ with $`-0.032\le e\le0.125`$.

[**CyclicCascade.lean**](../research/frontier/formal/CyclicCascade.lean) proves the remaining strict return and crossing inequalities in exact rational arithmetic. The vertex and endpoint bounds put the new longitudinal coordinate in the interior. Use $`s=2`$, $`d=1`$ and the two starting intervals

```math
[-0.125,0.920],\qquad[0.990,2.035].
```

At their inner endpoints the first return is at most $`-0.7858`$, forcing the second above $`2.035`$. At their outer endpoints the first return differs from $`0.955`$ by at most $`0.732625`$, forcing the second below $`-0.125`$. Thus the conditional theorem yields exactly $`k`$ components, entropy at least $`(\log 2)/(2k)`$, and a compact invariant subset carrying a full binary shift factor under $`F^{2k}`$.

## Independent checks on the Taylor enclosure

[**CyclicTaylor.lean**](../research/frontier/formal/CyclicTaylor.lean) proves the global error bounds

```math
|\sin x-x|\le |x|^3/6,\qquad
|\cos x-(1-x^2/2)|\le |x|^4/24.
```

The proof sharpens a coarse bound by the double-angle identities. If $`E(x)=|\sin x-x|`$, then $`E(2x)\le2E(x)+|x|^3`$. The crude estimate $`E(x)\le |x|^3/6+2|x|^4`$ therefore improves by a factor of eight on the final term at each halving. Taking the limit gives the first sharp bound. The identity $`\cos(2x)=1-2\sin^2 x`$ and $`|\sin x|\le |x|`$ give the second.

[**CyclicFrame.lean**](../research/frontier/formal/CyclicFrame.lean) checks four local algebraic steps of the [moving-frame calculation](frontier-cascade.md#how-to-follow-a-box-thinner-than-the-displayed-decimals). They are the exact rotated update, the factored nonlinear remainder after removing the pure quadratic part, the moving direction correction, and the final coordinate readout at the distinct scales $`h`$ and $`h^2`$. In particular the sine and cosine remainders after division by $`h^2`$ have the radii $`h|L|^3/6`$ and $`h^2|L|^4/24`$ used by the verifier.

These lemmas and the dynamical theorems are separate kernel checks. The code implementing real-ball arithmetic, the propagation of interval inclusions over the actual parameter files, and the translation of those inclusions into the formal hypotheses are outside Lean. The additional periodic point lower bounds in the written reports use the [projected Brouwer argument](frontier-twins.md#two-choices-every-two-returns).

## Reproduction

Use the [pinned Lean 4.24.0 and Mathlib checkout](atlas-formal.md#reproduction) and Python 3.10 or later. Run from the lab root.

```sh
(cd ../mathlib4 && lake exe cache get \
  Mathlib/Analysis/SpecificLimits/Basic.lean \
  Mathlib/Topology/MetricSpace/Basic.lean \
  Mathlib/Topology/Connected/Clopen.lean \
  Mathlib/Dynamics/TopologicalEntropy/NetEntropy.lean \
  Mathlib/Analysis/SpecialFunctions/Trigonometric/Inverse.lean \
  Mathlib/Tactic/NormNum.lean Mathlib/Tactic/Linarith.lean \
  Mathlib/Tactic/FieldSimp.lean Mathlib/Tactic/Ring.lean)
python research/frontier/formal/cyclic_check.py ../mathlib4
```

The [checker](../research/frontier/formal/cyclic_check.py) rebuilds the shared trapping lemma and 11 cyclic modules in a clean temporary directory. Warnings are errors. All 30 named axiom reports are required and only `propext`, `Classical.choice` and `Quot.sound` are allowed.

For the interval side install `python-flint` and run the two independent checks.

```sh
python research/frontier/cascade.py
python research/frontier/islands.py
```
