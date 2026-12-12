# A solid torus appears only in the limit

[Lab](../README.md) · [Proof of the limit](#a-uniform-shadow-of-every-controlled-history) · [Entropy](#independent-turns) · [Search code](../research/frontier/rotor_search.cpp)

A family of analytic diffeomorphisms of ordinary three-space has a global attractor inside a ball that avoids a whole axis. No loop on the attractor winds around the axis. Yet these sets approach a **solid torus of positive volume** at an explicit rate. At finite resolution an apparent tunnel can persist over an arbitrarily large range of scales.

## The map and the result

Take $`r=1/4`$, $`c=1-r`$, a phase $`a\in\mathbb R`$ and a twist $`B\ge32`$. Define

```math
 F_B(x,y,z)=\left(rz,\ \mathrm{Re}\,W,\ \mathrm{Im}\,W\right),
 \qquad W=e^{i(a+Bz)}(c+rx+i r y).
```

Write $`A_B`$ for the global attractor and $`L`$ for the limit below. The conclusions are uniform in the phase, even when it depends on $`B`$.

1. $`A_B`$ is the intersection of nested topological balls, has zero volume and attracts every bounded set uniformly. The Jacobian determinant is $`1/64`$ everywhere.
2. $`A_B\subset L`$ and $`L`$ is homeomorphic to a closed solid torus with volume at least $`\pi/40`$. In Euclidean Hausdorff distance,

```math
 \frac{2}{3B}\le d_H(A_B,L)\le \frac{8}{B}.
```

3. Let $`b_B`$ be the infimum of radii for which the closed neighborhood of $`A_B`$ contains a loop winding nontrivially around the $`x`$-axis. Then $`2/(3B)\le b_B\le8/B`$. At every radius from $`8/B`$ to $`\sqrt7/4`$ (upper endpoint excluded) the **same circle** witnesses that winding.
4. The entropy on $`A_B`$ is $`\log B+O(1)`$. In particular the map contains full two-sided shifts on arbitrarily large alphabets as the twist increases. This says nothing about a specific numerical start being dense in the full attracting set.

## A ball that avoids the axis

The map is a translation and scaling followed by a rotation depending on the unchanged coordinate and a cyclic permutation. Reverse the permutation, read off $`z`$ from $`x'/r`$, undo the rotation, then undo the affine map. This gives a global analytic inverse and the determinant above. The construction is also a special case of the [three-axis twist](twist-geometry.md) with angles $`\pi/2+a+Bz,0,\pi/2`$ in the three rotations, where $`z`$ is the original third coordinate.

The inequality $`\|F_B(p)\|\le c+r\|p\|`$ makes the closed ball of radius two a strict absorbing block. The intersection of its images is compact, connected, invariant with equality and attracts bounded sets by nesting. It consists exactly of states on bounded two-sided trajectories. Every such trajectory stays in the closed unit ball by starting the estimate arbitrarily far back. The trapping images have volumes decaying by a factor $`1/64`$ at each step. Already the first image is a topological ball avoiding the axis, since the radial distance from the axis is at least $`c-2r=1/4`$. Any loop on the attractor therefore contracts in the complement of the axis.

There is also a strict dimension bound. On the radius-two ball, the inverse is Lipschitz with constant $`L_*=4+32B`$. Undoing the rotation contributes at most $`2\cdot4B`$ to the derivative norm before the final factor four. Every point within $`L_*^{-n}`$ of the attractor stays within distance one of it for the first $`n`$ inverse steps, by induction. Its entire inverse segment therefore stays in the radius-two ball. This neighborhood has volume at most $`64^{-n}`$ times that of the ball. Interpolating between consecutive geometric scales in the definition by neighborhood volumes gives

```math
 \overline{\dim}_{\rm B}A_B\le 3-\frac{\log64}{\log(4+32B)}<3.
```

## The controlled limit is convex in two coordinates

Allow the argument of $`W`$ to be chosen freely at each step while keeping its modulus. This defines a relation. Let $`L`$ be the set of states on its bounded two-sided trajectories. In particular $`A_B\subset L`$. For any such trajectory denote squared norm by $`S_j`$. From $`x_j=r z_{j-1}`$ we obtain

```math
 S_j=c^2+2cr^2 z_{j-2}+r^2 S_{j-1}
 =\frac35+2cr^2\sum_{k\ge0} r^{2k}z_{j-2-k}.
```

View this expression as a functional $`S_j(z)`$ of a doubly infinite sequence with $`|z_i|\le1`$. Its linear part has coefficient sum $`1/10`$. Define

```math
 D_j(z)= S_j(z)-r^2 z_{j-1}^2-z_j^2.
```

The feasible histories are **exactly** the sequences with $`D_j\ge0`$ at every time. Necessity follows from $`D_j=y_j^2`$. Conversely lift a feasible sequence by choosing either sign of $`\sqrt{D_j}`$ at each time and putting $`x_j=r z_{j-1}`$. The recurrence for $`S_j`$ gives the correct outgoing modulus at every step. This also proves compactness in the product topology, since the series converge uniformly. Concavity of $`D_j`$ makes the set of feasible sequences convex.

Its affine image $`C=\{(r z_{-1},S_0(z))\}`$ is a compact convex planar set containing the rectangle $`[-1/8,1/8]\times[11/20,13/20]`$. To realize $`(x,S)`$ in the rectangle, set $`z_{-1}=4x`$, set every earlier entry to $`10(S-3/5)`$ and all later entries to zero. Every absolute entry is at most $`1/2`$, so all constraints hold. For fixed $`(x,S)`$ one may replace $`z_0`$ by any value with $`z_0^2\le S-x^2`$, taking every later entry zero. The constraint at time one follows from $`S_1\ge1/2`$ and $`r^2 z_0^2\le1/16`$, and the subsequent constraints are automatic. Thus

```math
 L=\left\{(x,\sqrt{S-x^2}\cos\theta,\sqrt{S-x^2}\sin\theta):
          (x,S)\in C,\quad \theta\in\mathbb R/2\pi\mathbb Z\right\}.
```

The radius is at least $`\sqrt{1/2-1/16}=\sqrt7/4`$. A compact convex planar set with interior is a disk by radial projection from an interior point. This parametrization gives a homeomorphism from a disk times a circle, with volume element $`dx\,dS\,d\theta/2`$. The rectangle alone contributes $`\pi/40`$.

## A uniform shadow of every controlled history

Fix any target in $`L`$ with argument $`\theta_0`$. We need only realize its past. Matching the **last outgoing angle** exactly avoids losing a square root at points with $`y_0=0`$.

Take the target's past $`z=(z_j)_{j\le-1}`$ and the signs $`\sigma_j`$ of its second coordinates, choosing either at zeros. Shrink the past to $`t=(1-20/B)z`$. On the closed sup-norm box $`\|u-t\|_\infty\le21/(4B)`$ all entries have modulus at most one. For negative indices, concavity and the sup-norm Lipschitz bound give

```math
 D_j(t)\ge\frac{20}{B}D_j(0)=\frac{12}{B},\qquad
 \mathrm{Lip}(D_j)\le\frac1{10}+\frac18+2=\frac{89}{40},\qquad
 D_j(u)\ge\frac{51}{160 B}.
```

Define $`y_j(u)=\sigma_j\sqrt{D_j(u)}`$, and introduce the incoming and outgoing angles

```math
 \begin{aligned}
 \beta_j(u)&=\arg(c+r^2u_{j-1}+i r y_j(u)),\\
 \theta_j(u)&=\gamma_j+\arctan(u_j/y_j(u)),\qquad
 \gamma_j=\begin{cases}0&\sigma_j=1,\\\pi&\sigma_j=-1.\end{cases}
 \end{aligned}
```

Here $`\beta_j`$ uses the right half-plane, so $`|\beta_j|<0.4`$. At index zero $`\theta_0`$ is the prescribed constant and we put $`\gamma_0=\theta_0`$. For each $`j\le-1`$, choose the integer $`k_j`$ nearest to $`(Bt_j+a-\gamma_{j+1})/(2\pi)`$. Apply the sequence operator

```math
 (\mathcal Q u)_j=\frac{\theta_{j+1}(u)-a-\beta_j(u)+2\pi k_j}{B}.
```

It maps the box into itself since $`\pi+\pi/2+0.4<21/4`$. It is a uniform contraction. In detail the Lipschitz constant of $`y_j`$ is at most $`Y=(89/40)\sqrt B/(2\sqrt{51/160})`$. Differentiate the two angles along segments **in sequence space**. The norms of their arguments are bounded below by $`\sqrt7/4`$ and $`c-r^2=11/16`$ respectively. Hence

```math
 \mathrm{Lip}(\mathcal Q)\le
 \frac{(1+Y)4/\sqrt7+(1/16+Y/4)16/11}{B}<1
 \qquad(B\ge32).
```

The fixed sequence is a genuine past for the original deterministic map. The norms match by the recurrence for $`S_j`$, and the angles match modulo $`2\pi`$ by the fixed point equation. Extend it forward starting with the output at time zero. All resulting states are bounded, so the state at time zero belongs to $`A_B`$.

We changed the past by at most $`25.25/B`$. This changes $`x_0`$ by at most $`6.3125/B`$, and its squared radial distance $`S_0-r^2 u_{-1}^2`$ by at most $`(1/10+1/8)25.25/B`$. Dividing by the sum of the radii bounds the radial error by $`4.3/B`$. Since the output angles agree, the Euclidean error is below $`8/B`$.

## The scale at which a tunnel appears

For $`p=(x,y,z)\in A_B`$ the argument of

```math
 e^{-i(4Bx+a)}\frac{y+i z}{|y+i z|}
```

has modulus below $`0.4`$, because it equals the preceding $`\beta`$. Moving $`p`$ by at most $`2/(3B)`$ changes the linear phase by at most $`8/3`$ radians. The geometric angle changes by at most $`(2/(3B))/(\sqrt7/4-2/(3B))<0.033`$ by integration on the segment. The displayed circle-valued function therefore misses $`-1`$ throughout that neighborhood. Its principal angle plus $`4Bx+a`$ is a continuous real lift of the geometric angle. Every loop there has winding number zero.

In contrast the circle $`x=0,\ S=3/5`$ belongs to $`L`$ and winds once. This gives the lower distance bound and the lower bound for $`b_B`$. By the upper distance bound, that entire circle lies within $`8/B`$ of $`A_B`$. The axis stays outside every neighborhood of radius less than $`\sqrt7/4`$. The loop remains noncontractible in those neighborhoods once present. This argument concerns a specified winding, without classifying every possible hole.

## Independent turns

Use all integers $`m`$ with $`|m\pi-a|\le B/3-1`$, and let $`M`$ be their number. Given an arbitrary doubly infinite word in these integers, fix $`\sigma_j=(-1)^{m_{j-1}}`$. In the sup-norm ball $`\|u\|_\infty\le1/3`$ solve simultaneously

```math
 u_j=B^{-1}\left(m_j\pi-a+\arctan(u_{j+1}/y_{j+1}(u))-\beta_j(u)\right).
```

Here $`D_j\ge1/2-17/144>0.38`$, so the arctangent correction and $`\beta_j`$ have combined modulus less than one. The same Lipschitz calculation with $`Y=(89/40)/(2\sqrt{0.38})`$ gives a contraction. This realizes each word on a bounded full orbit. Different symbols at time zero give disjoint closed intervals in $`z_0`$ because $`\pi>2`$. Invertibility separates histories with different pasts. Compactness in the product topology and uniqueness of the solution give continuity by subsequences. Thus the coded subset is conjugate to the full two-sided shift on $`M`$ symbols.

Conversely, inside any ball of radius $`\epsilon`$ split the part of $`A_B`$ present into at most $`\lceil8B\rceil`$ pieces by intervals in $`z`$ of width $`\epsilon/(4B)`$. On each, scaling contributes at most $`\epsilon/2`$ to the outgoing diameter and rotation contributes at most $`\epsilon/4`$, since the modulus is at most one. Cover each image by one new ball and repeat. Starting with a finite cover of $`A_B`$, this bounds the exponential growth of distinguishable itineraries. Therefore

```math
 \log M\le h_{\rm top}(F_B|_{A_B})\le\log\lceil8B\rceil,\qquad
 M=\frac{2B}{3\pi}+O(1).
```

The uncontrolled numerical search varies the contraction as well. The explicit estimates above are for $`r=1/4`$ and the stated range of $`B`$.

## Reproduction

Run `python research/frontier/rotor.py` to check the uniform inequalities with Arb. The terms in the contraction bound decrease as powers of the twist, so checking the lower endpoint suffices. The two static pictures show double-precision orbits with phase zero and twists 32 and 256, from `(0.1, 0.2, 0.3)` after 2,000 discarded steps. They illustrate the winding. The distance, entropy and dimension bounds apply to the entire attracting set independently of how these orbits sample it.

At other contractions and phases the same three-parameter formula admits [two prescribed component counts](frontier-twins.md) and [many small parameter windows](frontier-cascade.md).
