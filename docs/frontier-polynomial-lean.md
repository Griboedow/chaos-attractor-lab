# Simultaneous Hénon windows in Lean

[Polynomial family](frontier-polynomial.md) · [Cyclic trapping](frontier-cyclic.md) · [Final theorem](../research/frontier/formal/PolynomialHermite.lean) · [Checker](../research/frontier/formal/polynomial_check.py)

**The theorem `PolynomialWindow.Hermite.universal` produces a common open parameter window for every finite list of positive component counts.** The inputs are a finite index set, real centers $`c_i`$ at pairwise distances at least one, and positive integers $`k_i`$. There are no assumed scalar windows, trapping inequalities or interval enclosures.

Write $`s=1/t`$ and let $`d`$ be the vector of scalar parameters. The theorem supplies $`d^*\in(0,2)^m`$ and a neighborhood of $`(0,d^*)`$. For every $`(s,d)`$ in the neighborhood with $`s\ne0`$, one map

```math
F_{s,d}(x,y)=\left(y,\frac{\prod_j(y-c_j)^2}{s}+H_{s,d}(y)-s^3x\right)
```

has pairwise disjoint compact attracting sets $`A_i`$ inside $`|y-c_i|<1/2`$. Each set is invariant with equality and attracts an open neighborhood uniformly. It has exactly $`k_i`$ connected components. Its entropy per update is at least $`(\log 2)/(2k_i)`$. Some compact subset is invariant with equality under $`F^{2k_i}`$ and factors continuously onto the full one-sided binary shift.

The [one-parameter theorem](frontier-polynomial.md#why-integer-parameters-suffice) follows for the basic entropy bound by visiting this neighborhood with $`s=1/t`$ and $`d_i=1+\cos(t\theta_i)`$. That last step uses the written equidistribution proof. Lean here covers the multivariable neighborhood theorem. The degree, invertibility, area, stronger entropy estimates using more strips, periodic-point claims and integer certificates are also separate from this check.

## A first zero without differentiation

For $`k\ge2`$ set $`r=k-2`$ and $`G_j(x)=g_d^j(x)`$ with $`g_d(x)=\sqrt{d+x}`$. Vary $`h`$ from zero to $`0.85`$ for $`r=0`$ and to $`1/2`$ otherwise. [PolynomialBranch.lean](../research/frontier/formal/PolynomialBranch.lean) selects $`d=D(h)`$ solving $`d^2-d=G_r(h)`$ and proves the selection is 1-Lipschitz. The comparison uses the lower bound one on positive inverse iterates of a nonnegative argument. If the change in $`d`$ exceeded the change in $`h`$ in magnitude, the left side would change more than the right.

The endpoint difference vanishes trivially at zero. To remove that root [PolynomialGap.lean](../research/frontier/formal/PolynomialGap.lean) uses

```math
\begin{aligned}
S&=\prod_{j=1}^r\big(G_j(h)+G_j(-h)\big),\\
S\big(Q_d^2(h)-G_r(-h)\big)&=h\big(2-h(2d-h^2)S\big).
\end{aligned}
```

Each factor in $`S`$ is positive. The expression in the final parentheses is continuous, starts at two and ends negative. Its first zero gives the limiting full return. [PolynomialItinerary.lean](../research/frontier/formal/PolynomialItinerary.lean) proves the endpoint identities and the strict trap slightly before this zero. Intermediate images avoid the starting interval even after a small enlargement.

At the zero, $`R=Q_d^k`$ satisfies $`R(0)=h`$ and $`R(h)=-h`$. Choose $`0<b<h`$ with $`R(b)=0`$. Then $`R^2(b)=h`$ and $`R^2(0)=-h`$. A sufficiently small $`a>0`$ gives the two crossing strips $`[-b,-a]`$ and $`[a,b]`$. Continuity preserves both crossings into the strict window. For $`k=1`$ [PolynomialWindow.lean](../research/frontier/formal/PolynomialWindow.lean) uses the explicit values $`d=1.94`$, box radius $`1.95`$, $`a=0.1`$ and $`b=1.4`$, with the opposite orientation.

## One polynomial at all centers

Let $`D_i=\prod_{j\ne i}(c_i-c_j)^2`$, $`\delta_i=s/D_i`$ and define

```math
\begin{aligned}
W_i(y)&=\prod_{j\ne i}(y-c_j)^2/D_i,\qquad
u_i=\sum_{j\ne i}(c_i-c_j)^{-1},\\
H_{s,d}(y)&=\sum_i(c_i-\delta_i d_i)(1-2u_i(y-c_i))W_i(y).
\end{aligned}
```

[PolynomialHermite.lean](../research/frontier/formal/PolynomialHermite.lean) expands the finite products by induction and proves at every center that

```math
H_{s,d}(y)=c_i-\delta_i d_i+(y-c_i)^2 E_i(s,d,y)
```

with $`E_i`$ jointly continuous. This identity holds at the center too. It avoids dividing by a vanishing displacement to define a remainder.

[PolynomialHenon.lean](../research/frontier/formal/PolynomialHenon.lean) verifies the homeomorphism $`(x,y)\mapsto(x,X)`$, $`X=(y-c_i)/\delta_i`$ for nonzero scale. The conjugated update extends continuously across $`s=0`$. Its limit is $`(c_i,X^2-d_i)`$.

[PolynomialRobust.lean](../research/frontier/formal/PolynomialRobust.lean) uses compactness to preserve the strict tests simultaneously throughout a box and on all strip faces. [PolynomialTransfer.lean](../research/frontier/formal/PolynomialTransfer.lean) applies the cyclic theorems directly to the original map in the plane. [PolynomialSimultaneous.lean](../research/frontier/formal/PolynomialSimultaneous.lean) proves that each center uses exactly the same map. It intersects the finitely many parameter neighborhoods and proves pairwise disjointness by keeping all phases in the corresponding open vertical bands.

## Reproduction

Use Python 3.10 or later and the [pinned Lean 4.24.0 and Mathlib checkout](atlas-formal.md#reproduction). From the lab root run

```sh
(cd ../mathlib4 && lake exe cache get \
  Mathlib/Analysis/SpecificLimits/Basic.lean \
  Mathlib/Topology/MetricSpace/Basic.lean \
  Mathlib/Topology/Connected/Clopen.lean \
  Mathlib/Dynamics/TopologicalEntropy/NetEntropy.lean \
  Mathlib/Analysis/SpecialFunctions/Trigonometric/Basic.lean \
  Mathlib/Tactic/NormNum.lean Mathlib/Tactic/Linarith.lean \
  Mathlib/Tactic/Positivity.lean Mathlib/Tactic/FieldSimp.lean Mathlib/Tactic/Ring.lean)
python research/frontier/formal/polynomial_check.py ../mathlib4
```

The checker builds nine polynomial modules and six shared dependencies in a clean temporary directory. It treats warnings as errors and checks 35 named axiom reports. The only permitted axioms are `propext`, `Classical.choice` and `Quot.sound`.
