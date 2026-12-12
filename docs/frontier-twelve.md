# Twelve position readings recover five coordinates

[Five-dimensional attractors](frontier-five.md) · [Three-dimensional flows](frontier-three.md) · [Exact schedule checker](../research/frontier/twelve.py)

Imagine a particle moving at unit speed along a geodesic in a closed three-dimensional world. At every instant a sensor returns a single number depending only on **position**. For a typical smooth scalar field, any twelve distinct, sufficiently close, time-stamped readings recover the particle's position and direction. The same field works at every state and for every such schedule. [Even an unknown constant speed](#recovering-an-unknown-constant-speed) can be recovered when it lies in a fixed compact positive interval.

There is a sharp effect of timing. Eleven equally spaced readings can fail on a whole open set of fields. Move the last reading by even a small amount and a generic field succeeds for this prescribed schedule. The symmetry responsible for this difference is reversal of the direction of travel.

In the [covered systems](frontier-five.md), the field is pulled back from a common space. Twelve measurements recover the full state downstairs, hence every local coordinate upstairs. **Even the full signal in both directions of time leaves every sheet possible.** This is an exact-data result. With equally spaced measurements the worst inverse sensitivity can grow as the eleventh power of the sampling frequency.

## What the schedule guarantees

Let $`M`$ be a closed connected smooth Riemannian manifold of dimension $`n\ge2`$. Its unit tangent bundle $`SM`$ has dimension $`d=2n-1`$. Let $`\gamma_v`$ be the geodesic with initial unit tangent $`v`$. Denote geodesic flow by $`\phi_t`$ and direction reversal by $`R`$. For a smooth field $`f:M\to\mathbb R`$ and a set of distinct tick labels $`T=\{t_1,\ldots,t_L\}`$, take the ordered vector

```math
 F_{f,h}(v)=\big(f(\gamma_v(ht_i))\big)_{i=1}^{L}.
```

Assume the physical window $`h(\max T-\min T)`$ is strictly less than the injectivity radius of $`M`$. We use either one prescribed $`h>0`$ (write $`q=0`$) or every $`h`$ in a prescribed compact positive interval with nonempty interior (write $`q=1`$). In both cases the observer knows $`h`$. In the second case we require a single field for which each map is an embedding. We do not compare two states at different sampling scales.

Count the largest number of unordered pairs of ticks with the same sum, allowing a repeated tick.

```math
 r(T)=\max_c\#\{(i,j):1\le i\le j\le L,\quad t_i+t_j=c\}.
```

**Theorem 1.** The fields giving smooth embeddings for every required scale form an open dense set in $`C^\infty(M)`$ exactly when

```math
 L>2d+q,\qquad L-r(T)>d+q .
```

When a bound fails there is a nonempty open set of fields with an exact collision at some required scale. A particular exceptional field may still give an embedding. For a particle moving in three dimensions the criterion gives the following table.

| Ticks | Minimum rank under reversal | Prescribed step | Whole prescribed interval |
| --- | ---: | --- | --- |
| 0 through 10 | 5 | Can fail stably | Can fail stably |
| 0 through 9, then 11 | 6 | Generic embedding | Can fail stably |
| 0 through 11 | 6 | Generic embedding | Can fail stably |
| 0 through 12 | 6 | Generic embedding | Can fail stably |
| 0 through 9, then 11 and 13 | 7 | Generic embedding | Generic embedding |
| 0 through 13 | 7 | Generic embedding | Generic embedding |

For $`2d+1`$ ticks at one fixed scale the only extra obstruction is central symmetry of the tick set. Indeed $`r(T)`$ can reach $`d+1`$ only by pairing off all ticks around a central tick. For equal spacing the minimum passing count is $`2d+2`$ at one scale, and $`2d+4`$ on a prescribed interval.

**One lost sample.** For $`n=3`$, take the twelve ticks 0 through 9, then 11 and 13. At every prescribed scale as in the table a generic field still works for every possible single deletion, with the missing index known. Deletion leaves $`r\le5`$, and there are only twelve open dense conditions to intersect. Run `python research/frontier/twelve.py` to check this rule, the entries of the table and all 1,365 choices of eleven ticks from 0 through 14. The checker compares the rank by graph elimination with the unordered-pair formula. It also checks the node polynomial examples and leading terms in [Theorem 4](#how-much-information-eleven-readings-can-lose).

## A finite-dimensional parameter argument

Embed $`M`$ smoothly in Euclidean space and perturb any given field by restrictions of polynomials. For fixed $`L`$ degree $`2L-1`$ suffices for the generic assertions below. It allows arbitrary values at up to $`2L`$ distinct points by univariate interpolation in a separating linear coordinate. At up to $`L`$ points it also allows arbitrary first derivatives and values. For each point multiply an affine polynomial by the square of a Lagrange basis polynomial and choose the affine coefficients for the desired first-order data there. Tangential differentials extend to ambient ones.

The following elementary dimension argument will be used repeatedly. Suppose the equations for a bad event depend smoothly on a configuration of dimension $`a`$ and affinely on $`p`$ polynomial coefficients. If the coefficient rank exceeds $`a`$ at each configuration, the exceptional parameters have Lebesgue measure zero. Locally use a nonzero minor of size $`a+1`$ to solve for that many coefficients. Projecting the resulting graph to parameter space gives an image of dimension at most $`p-1`$, of measure zero by local Lipschitz continuity. Countably many charts suffice. This argument also works on a subset of a smooth parameter manifold when the equations extend smoothly to its charts.

Thus successful parameters exist in every coefficient ball. For compact source manifolds embeddings are open under small $`C^1`$ changes. Uniform openness over a compact interval follows by continuity and compactness. This proves the claimed meaning of genericity once the ranks are verified. It also gives a finite polynomial perturbation family in which almost every choice works about any background field. On a real analytic manifold we can take a [real analytic embedding](https://www.mat.univie.ac.at/~michor/apbookh-ams.pdf#page=449) and choose an analytic field by starting at zero.

## Proof of the schedule criterion

### Immersion

Write $`P_i(v,h)=\gamma_v(ht_i)`$. The points at the sample times are distinct. If a tangent vector to $`SM`$ has zero image under two different position differentials at fixed scale, the associated Jacobi field vanishes twice. The short segment between those times has no conjugate points by the injectivity radius assumption. The field vanishes identically and the initial tangent vector is zero.

For every unit tangent direction to $`SM`$ at least $`L-1`$ of the position derivatives are therefore nonzero. Varying the gradients of $`f`$ there gives coefficient rank at least $`L-1`$ for failure of immersion in that direction. The configuration has dimension $`2d-1+q`$, strictly smaller under the first inequality.

### Collisions

For $`v\ne w`$ use a vertex for each distinct sampled position and an edge from $`P_i(v,h)`$ to $`P_i(w,h)`$. Collision means equality of the field values at both ends of each edge. The rank is the number of vertices minus the number of connected components, since arbitrary vertex values can be prescribed and the kernel consists of constants on components.

If the two samples share no position, or one position with different time indices, the edges form a forest and the rank is $`L`$. If they share exactly one position at the same index, one edge is a loop and the rank is $`L-1`$. In this case the configuration dimension is at most $`2d-n+q`$ because the two position maps are submersions in their separate state variables. Both ranks exceed their respective dimensions.

If at least two positions coincide across the two lists, the short geodesic segment between these points is uniquely minimizing. The two geodesics therefore agree up to a time shift or a time shift and reversal. The union of the aligned windows has length less than twice the injectivity radius, since the windows overlap. A unit-speed geodesic is injective on such an interval. Otherwise the two paths from a repeated point to the midpoint of the return would contradict uniqueness of short minimizing paths, with opposite velocities there.

For a nonzero translation the comparison edges are constant nonzero shifts on this interval, giving a forest. For reversal,

```math
 w=R\phi_{hc}v,\qquad \gamma_w(ht_i)=\gamma_v(h(c-t_i)).
```

Here $`c`$ is one of finitely many sums of two ticks. The configuration dimension is $`d+q`$. An unordered pair of different ticks summing to $`c`$ gives the same equality twice. A central tick gives a loop. The other edges impose independent conditions because reflection is an involution. Hence the rank is $`L`$ minus the number of these unordered pairs including central ticks. The second inequality makes it greater than $`d+q`$. This exhausts the possibilities. An injective immersion of the compact source is an embedding.

### Stable collisions below either threshold

We give details to distinguish a sharp generic bound from a sufficient dimension estimate.

**Independent rows.** For any list of up to $`d+q`$ distinct tick labels, consider the row subspaces obtained by pulling position covectors back to the $`d+q`$ state and scale variables. Every subspace is nonzero and any two span the entire cotangent space. For fixed scale this follows from the Jacobi field argument. For variable scale use the two sample endpoints. Locally their distance divided by the tick separation recovers $`h`$. The unique short geodesic between them, extended back to tick zero, then recovers $`v`$ smoothly.

One can choose one covector per row so the selected rows are independent. Indeed any subcollection spans dimension at least its cardinality. To see sufficiency of this condition, induct on the number of subspaces. If a nonempty proper subcollection spans exactly its cardinality, choose independent representatives there, quotient out its span and apply induction to the rest. The quotient inequalities follow by adjoining the first subcollection. Otherwise all proper nonempty inequalities have slack, so one can choose any nonzero representative in the first subspace and pass to the quotient by its line.

If $`L\le2d+q`$, choose two disjoint short sample segments, at an interior scale in the interval case. For instance place them end to end on one geodesic with a small intervening gap keeping total length below twice the injectivity radius. Prescribe equal values across all pairs. On up to $`d+q`$ rows choose independent gradients on the first segment and zero on the second. Use the other at most $`d`$ rows on the second segment alone, independent in its state variables at fixed scale. These give full row rank jointly by first testing the second state variables.

If $`L-r(T)\le d+q`$, choose a maximizing reflection and a reversal pair as above. The states are distinct. At the middle time of reflection a coincidence of the states would require a unit velocity equal to its negative. Set all sampled values equal and keep one equation per nonloop pair of distinct positions. These pairs are mutually disjoint. Choose an independent gradient row at one original tick of each pair and zero gradient at its partner. This realizes full row rank in the $`d+q`$ variables of the reversal family. If there are no such rows, the collision is automatic.

In either construction finite smooth bumps realize the prescribed first-order data. Full row rank makes the collision persist under small perturbations by the implicit function theorem, with scale allowed to vary only in the interval case. This proves necessity for density.

## One field for every sufficiently short schedule

**Theorem 2.** An open dense class of smooth fields $`f`$ has a number $`\epsilon_f>0`$ such that every $`m=2d+2=4n`$ distinct times in a window of width less than $`\epsilon_f`$ give an embedding. The number of readings is sharp for this generic assertion. The window size here is chosen **after** the field. In Theorem 1 the whole scale range is prescribed **before** the field.

### Recovering the state from the derivatives

Put $`a_j(v)=(d/dt)^j f(\gamma_v(t))|_{t=0}`$ for $`0\le j\lt m`$. Consider the map of these $`m`$ derivatives, including the value at order zero. We prove that it is generically an embedding. The same parameter argument applies. At two distinct base points one can prescribe all derivatives through order $`m-1`$ independently. Use a linear factor vanishing at the other point to power $`m`$, times a Taylor polynomial of degree at most $`m-1`$ chosen by division near the desired point. At one base point degree $`m`$ suffices for arbitrary derivatives through order $`m`$. Ambient derivatives realize the desired intrinsic data by extending in local coordinates and taking the Taylor polynomial.

At distinct base points the collision rank is $`m>2d`$. At the same point with two nonparallel directions $`u,v`$, geodesic normal coordinates give the coefficients at order $`j\ge1`$ as the difference of the two evaluations of the symmetric derivative tensor on $`u^j`$ and $`v^j`$. Each is a nonzero functional, independent across orders. The rank $`m-1`$ exceeds the configuration dimension $`3n-2`$. For opposite velocities exactly the odd orders remain. Their number $`d+1`$ exceeds the dimension $`d`$ of this family.

For immersion, take a nonzero unit variation of $`v`$ with base displacement $`b`$. If $`b\ne0`$, the variation of $`a_j`$ has highest derivative term

```math
 D^{j+1}f(b,v,\ldots,v)
```

in local coordinates. This is a nonzero linear functional of the derivative tensor. Terms involving lower derivatives leave the rows independent by triangularity. If $`b=0`$, the vertical displacement $`u`$ is nonzero and the highest derivative term is $`jD^j f(u,v,\ldots,v)`$ for $`j\ge1`$. In either case rank at least $`m-1`$ exceeds the unit variation space dimension $`2d-1`$. This proves the embedding claim.

### From derivatives to irregularly spaced values

Translate the sampling window to start at zero by flowing the initial state for a known time. With any distinct nodes $`0=s_0\lt s_1\lt\cdots\lt s_{m-1}`$, replace the raw values by the Newton divided differences on successive initial lists of nodes. This is an invertible linear transformation depending only on the nodes. Its order-$`j`$ coordinate tends uniformly in $`C^1(SM)`$ to $`a_j/j!`$ as the window shrinks, independently of the relative gaps. Indeed the divided difference of a smooth scalar function equals the order-$`j`$ derivative somewhere in the window divided by $`j!`$, by repeated Rolle's theorem. For state derivatives, apply the same bound after differentiating in local charts, since the nodes are fixed. Compactness gives uniformity. Openness of embeddings now gives the assertion for all sufficiently short schedules at once.

### What accuracy costs

Equip $`SM`$ with a fixed smooth Riemannian distance. For a field with the derivative embedding and equally spaced samples at $`0,h,\ldots,(m-1)h`$ there is $`c_f>0`$ such that for every sufficiently small positive $`h`$,

```math
 \|F_{f,h}(v)-F_{f,h}(w)\|_\infty
 \ge c_f h^{m-1}\,\mathrm{dist}(v,w).
```

The divided-difference maps have a uniform lower Lipschitz bound because they converge in $`C^1`$ to a compact smooth embedding. Locally project onto the image tangent plane at a chart center and integrate the derivative, kept close to its invertible central value on a small convex chart. Compactness and positive separation handle distant pairs. On an equally spaced grid the transformation to divided differences has row norms $`2^j/(j!h^j)`$. This yields the stated raw bound.

The exponent is sharp on a nonempty open set of fields. Consider the first $`d`$ odd derivatives $`a_1,a_3,\ldots,a_{2d-1}`$. At a chosen $`v`$ we can make them all zero with their joint state differential invertible. Use normal coordinates there with $`v=e_1`$. At each odd order $`j`$ set the pure directional derivative to zero. The order-$`j`$ partials with one transverse index and $`j-1`$ first indices independently set the vertical differential, with factor $`j`$. The order-$`j+1`$ partials with $`j`$ first indices and one arbitrary index set the base differential after subtracting known lower-order terms. These choices do not affect earlier rows. This constructs a nonsingular zero, persisting for nearby fields. Intersect this open set with the open dense derivative embeddings.

At such a zero the signals of the opposite directions differ by at most $`C h^{2d+1}`$ on the first $`m`$ equally spaced samples, by Taylor expansion and cancellation of even orders. The initial states are a fixed positive distance apart. Since $`2d+1=m-1`$, this matches the lower bound in power. For $`n=3`$, halving the step can therefore reduce separation at order $`2^{-11}`$.

The same open obstruction establishes sharpness in sample count. Consider the $`2d+1`$ symmetric times $`-dh,\ldots,0,\ldots,dh`$ and ask for equality of the two reversed signals. For $`i=1,\ldots,d`$ divide the difference at $`ih,-ih`$ by $`2ih`$. The resulting quantities are samples at $`(ih)^2`$ of the smooth one-sided function

```math
 s\longmapsto
 \frac{f(\gamma_v(\sqrt{s}))-f(\gamma_v(-\sqrt{s}))}{2\sqrt{s}}.
```

Smoothness at zero follows by Taylor expansion to arbitrarily high order of the even smooth quotient in $`\sqrt{s}`$. Its divided differences in $`s`$ converge in $`C^1`$ in the state to the first $`d`$ odd derivatives divided by the corresponding factorials. The nonsingular zero persists for every sufficiently small step by stability of regular zeros. Hence some reversed pair gives *identical* measurements on this grid for each such step. The pair can depend on the step. Shifting the start time makes the grid forward, and taking subsets also excludes a generic uniform guarantee for fewer readings.

## Eleven irregular readings at all sufficiently small scales

**Theorem 3.** A single open dense class of fields works for every fixed asymmetric pattern of $`N=2d+1`$ distinct ticks at all sufficiently small positive steps. How small the step must be may depend on the pattern and the field. Thus for $`n=3`$, moving the last of eleven equally spaced ticks a little can improve the generic threshold even with the field chosen first.

Here is the extra argument needed when there are only $`d`$ odd derivatives in the limiting record. Set $`A_j=a_j/j!`$. Use rows $`0,\ldots,N-1`$ for the limiting record and call its even and odd parts $`E,O`$. The derivative argument in Theorem 2 gives a generic immersion whose only possible collisions are pairs $`v,Rv`$ with $`O(v)=0`$. Indeed the earlier ranks for distinct positions, nonparallel directions and immersion still exceed their respective configuration dimensions.

At every such zero we impose two additional conditions. First, $`DO(v)`$ is invertible. Second, for each odd $`s=3,5,\ldots,N`$ the following $`(d+1)`$-component column is outside the image of $`DE(v)`$, and the augmented matrix has rank $`d+1`$.

```math
 (B_s(v))_j=
 \begin{cases}
 0&j+s\lt N,\\
 A_{j+s}(v)&j+s\ge N
 \end{cases}
 \qquad (j=0,2,\ldots,N-1).
```

Both conditions hold generically. At fixed $`v`$ the $`d`$ vanishing odd derivatives are independent linear conditions on the field. In the remaining Taylor data each determinant is a nonzero polynomial. For $`DO`$ this follows from the construction of a nonsingular zero above. To check the second determinant, take $`A_N=1`$ and all higher odd coefficients through $`2N-1`$ zero. Now $`B_s`$ selects just row $`N-s`$. The flow column of $`DE`$ is nonzero only in the last row, by differentiating $`A_j`$ along the flow. In the remaining even rows other than $`N-s`$ one has to arrange a square matrix on the $`2n-2`$ transverse base and velocity directions. Row zero, if present, can take any transverse base covector and has zero velocity part. Choose one nonzero entry there. Each positive even row $`j`$ can be assigned arbitrarily in those transverse directions in increasing order of $`j`$. Use derivatives with one transverse index at orders $`j`$ and $`j+1`$, exactly as for odd rows above. These assignments leave the pure directional derivatives unchanged. This gives the required nonzero determinant.

For clarity, use polynomial parameters of degree at most $`2N-1`$ on the ambient embedding. After solving the $`d`$ conditions $`O=0`$ in a local coefficient chart, the remaining coefficients together with $`v`$ have the original parameter dimension. Each zero determinant has measure zero in this product by the polynomial test at fixed $`v`$ and Fubini's theorem. Locally Lipschitz projection to the original coefficients preserves the null set. These conditions are open by compactness, and the zeros of $`O`$ are finite. The immersion and separation away from these zeros can also be taken on an open set. Near an ordered collision $`(v,Rv)`$, the differential of the record difference in the two state variables has full column rank $`2d`$, by invertibility of $`DO`$ and full rank of $`DE`$. This permits at most one nearby zero after perturbation, and the persisting zero of $`O`$ supplies it. The diagonal is controlled by immersion and the remaining compact set by separation.

Translate the ticks to have mean zero, which just changes the initial state by a known flow time. Write

```math
 \prod_{t\in T}(x-t)=x^N+\sum_{j=1}^N c_j x^{N-j}.
```

Here $`c_1=0`$. Since $`N`$ is odd, asymmetry is exactly the existence of a first odd $`s\ge3`$ with $`c_s\ne0`$. Interpolate the samples at $`ht`$ by a polynomial of degree below $`N`$ and call the vector of its ordinary power coefficients $`I_h(v)`$. It extends smoothly to the derivative record at $`h=0`$, for example by Taylor expansion of the fixed Vandermonde inverse with row factors $`h^{-j}`$. At a reversed pair,

```math
 (I_h(v)-I_h(Rv))_{\mathrm{even}}
  =-2c_s h^s B_s(v)+O(h^{s+1}).
```

Indeed only odd powers of time occur in the difference of the two signals. For each odd power $`x^l`$ with $`l\ge N`$, polynomial division at the scaled nodes replaces it by $`-\sum_j c_j h^j x^{l-j}`$, repeating as necessary. To reach an even power requires an odd drop. The earliest possible total drop is $`s`$, attained only by the single drop $`s`$ to a row below $`N`$. Taylor expansion through order $`N+s-1`$ suffices for the stated remainder.

Any sequence of collisions as $`h\to0`$ has a subsequence near a limiting reversed pair. The diagonal is excluded by convergence in $`C^1`$ to an immersion. Write the two states as $`v,Rw`$ near $`v_0,Rv_0`$. First pick $`v_h`$ close to $`v_0`$ making the odd rows of $`I_h(v_h)-I_h(Rv_h)`$ vanish by the implicit function theorem, using $`2DO(v_0)`$. The full difference at this pair is $`O(h^s)`$. Its differential in the independent variables $`v,w`$ at the limit is

```math
 (u,z)\longmapsto
 \big(DE(v_0)(u-z),\,DO(v_0)(u+z)\big).
```

This map is injective. By projecting onto its image, a nearby exact zero must lie within $`O(h^s)`$ of $`(v_h,v_h)`$ in these coordinates. Subtract the two differences, divide by $`h^s`$ and pass to a subsequence. The displayed differential would have $`(2c_s B_s(v_0),0)`$ in its image, contrary to the augmented determinant condition. This proves Theorem 3.

## How much information eleven readings can lose

The distinction between fixed and variable patterns has a quantitative form. For $`n=3`$, eleven asymmetric ticks can give any one of the five sharp powers **11, 13, 15, 17, 19** for worst-case separation. For example, ticks 0 through 9 followed by 11 give power 11. The ticks

```math
 0,1,2,4,5,9,11,12,13,14,17
```

give power 13. After centering at 8 the sum of their cubes vanishes and the sum of their fifth powers is 12,600, giving $`c_3=0`$ and $`c_5=-2520`$.

**Theorem 4.** Use the open dense class in Theorem 3 and fix an asymmetric pattern. In the notation above let $`J=N-3`$. For all sufficiently small $`h>0`$,

```math
 \inf_{v\ne w}\frac{\|F_{f,h}(v)-F_{f,h}(w)\|_\infty}{\mathrm{dist}(v,w)}
 \ \ge\ c(f,T)\,h^{J+s},\qquad c(f,T)>0.
```

If the odd record $`O`$ has a zero, there is also a matching upper bound with a possibly different positive constant. This case occurs on a nonempty open set of fields by the regular zero construction above. All allowed odd indices $`3\le s\le N`$ occur. Indeed for any such $`s`$ perturb the centered polynomial

```math
 x\prod_{i=1}^{d}(x^2-i^2)+\delta x^{N-s}
```

with sufficiently small nonzero real $`\delta`$. The roots remain real and distinct by simplicity at zero perturbation. Centering the ticks preserves the power in the bound, since the accompanying flow time tends to zero and the changes of state are uniformly bi-Lipschitz.

### Proof using one omitted equation

Near an ordered limiting collision write $`D_h(v,w)=I_h(v)-I_h(Rw)`$, so $`v,w`$ are both near the same zero $`v_0`$ of $`O`$. Take the row covector $`\lambda`$ annihilating the image of $`DE(v_0)`$. It vanishes on the top even coordinate $`N-1`$, since the flow column lies on this axis and is nonzero by full rank. It is nonzero on coordinate $`J`$, since $`\lambda B_3(v_0)\ne0`$ and $`B_3`$ is supported on just these two rows. Normalize by $`\lambda_J=1`$.

Omitting row $`J`$ from $`D_h`$ now gives local coordinates $`y`$ on pairs of states, by the displayed differential in Theorem 3. Write the omitted value as $`\Psi_h(y)`$, a smooth function of $`h,y`$. The derivative of $`\Psi_0`$ at zero is minus the remaining entries of $`\lambda`$ on even rows, and zero on odd rows. Also $`\Psi_h-\Psi_0=O(h^2)`$ in $`C^1`$ because $`I_h-I_0=O(h^2)`$ smoothly by $`c_1=0`$. Applying Taylor's formula at $`y=0`$ to the residual at $`(v_h,v_h)`$ from Theorem 3 gives

```math
 \Psi_h(0)=-2c_s h^s\lambda B_s(v_0)+O(h^{s+1}).
```

Indeed the full residual has size $`O(h^s)`$ and its odd part is zero. Subtracting the linear term in the retained rows from its omitted entry applies exactly $`\lambda`$ to the even part. The leading coefficient is nonzero. At the pair with $`y=0`$ the interpolating difference polynomial is just $`\Psi_h(0)x^J`$. Evaluating at the nodes $`ht`$ proves the upper bound since the two actual states tend to distinct points.

For the converse, suppose the quotient in the theorem is $`o(h^{J+s})`$ along a sequence. The fixed Vandermonde inverse gives a bound $`o(h^{J+s-j})`$ times state distance on each interpolated difference of order $`j`$. All these powers are positive. As before, uniform local injectivity with a lower Lipschitz bound rules out the diagonal, so a subsequence tends to a reversed collision. Thus in the coordinates above every retained row through $`J-1`$ is $`o(h^s)`$. The rows $`J+1,J+2`$ are respectively $`o(h^{s-1}),o(h^{s-2})`$.

The linear part of $`\Psi_0`$ vanishes on both of these last rows. Its pure quadratic term in the last row vanishes as well. Swapping $`v,w`$ at scale zero negates all even differences, including the omitted one, and leaves the odd differences fixed. Consequently $`\Psi_0`$ is odd in the group of even coordinates. In Taylor's formula the remaining quadratic terms are $`o(h^{2s-3})`$ or smaller, the cubic remainder is $`o(h^{3s-6})`$, and the change in the increment due to $`\Psi_h-\Psi_0`$ is $`O(h^2\|y\|)=o(h^s)`$. Since $`s\ge3`$, this gives $`\Psi_h(y)=\Psi_h(0)+o(h^s)`$. The omitted row would have to be $`o(h^s)`$ by the Vandermonde estimate, contradicting the nonzero leading coefficient.

### Moving the pattern can restore exact ambiguity

Even staying a positive distance from symmetric patterns does not give a common window for eleven tick designs. Take a field as above with a regular odd-record zero. Start with the perturbed polynomial above for $`s=5`$, and add $`b x^{N-3}`$. At small $`b`$ the roots give a smoothly varying centered pattern with $`c_3=b`$ and $`c_5=\delta\ne0`$. The construction of $`\Psi_h`$ depends smoothly on those roots. For $`b=h^2 z`$ with $`z`$ bounded, the same polynomial division gives

```math
 \Psi_{h,b}(0)=-2h^5\lambda\big(z B_3(v_0)+\delta B_5(v_0)\big)+O(h^6).
```

The single drops of size three and five contribute at order five. Any additional drop costs at least two more powers of $`h`$. Division by $`h^5`$ gives a smooth function of $`h,z`$ through zero by Taylor's formula. Its limit has a simple zero in $`z`$ because $`\lambda B_3(v_0)\ne0`$. The implicit function theorem supplies a bounded $`z(h)`$ giving an exact collision for each small positive $`h`$. These designs converge to an asymmetric pattern. This proves that the dependence of the window on the pattern in Theorem 3 is essential, even locally near some asymmetric designs.

## Recovering an unknown constant speed

**Theorem 5.** Suppose the tick labels are known but the multiplier $`h`$ is unknown in a prescribed compact interval $`[a,b]`$ with $`0\lt a\lt b`$. This is equivalently an unknown constant speed of travel. There are two different answers depending on who sets the window first.

* For a given schedule satisfying the injectivity radius bound throughout the interval, the joint map $`(v,h)\mapsto F_{f,h}(v)`$ is generically an embedding exactly when $`L>2d+2`$ and $`L-r(T)>d+1`$. In three dimensions the thirteen ticks 0 through 11 followed by 13 suffice, as do fourteen equally spaced ticks.
* For an open dense set of fields, **any** $`2d+2`$ distinct tick labels sufficiently close together recover both the state and the multiplier, with full differential rank. This is still only twelve readings in three dimensions. There is a nonempty open set of fields for which **every** sufficiently short schedule of $`2d+1`$ ticks fails when the multiplier is unknown.

### A prescribed schedule

The source now has dimension $`d+1`$. The two-position argument in the proof of Theorem 1 works with variable speed, so immersion follows from $`L-1>2(d+1)-1`$. The equal-speed comparisons are covered by Theorem 1 with $`q=1`$. For different speeds and at least two shared positions, the aligned windows now have edges from $`x`$ to $`\alpha+\beta x`$ on a common geodesic, where $`|\beta|\ne1`$ is the ratio of speeds. Each vertex has at most one incoming and one outgoing edge. The only possible cycle is a loop at the unique fixed point of this affine map. Hence the rank is $`L`$ or, with a same-index coincidence, $`L-1`$. These ranks suffice in dimensions $`2(d+1)`$ and $`2(d+1)-n`$, respectively. The same counts apply with fewer than two shared positions. Necessity follows from the same stable collisions as in Theorem 1, now using up to $`d+1`$ independent rows on **each** of the two disjoint segments. For the reversal obstruction take the same speed on both.

### A window chosen after the field

The derivative record on the annulus of velocities $`hv`$ has entries $`h^j A_j(v)`$ for $`0\le j\lt 2d+2`$. In comparing two records, divide each row by the first speed to power $`j`$. Only the ratio of speeds remains. Thus at distinct positions the effective configuration dimension is $`2d+1`$, strictly below the rank $`2d+2`$. At equal positions and distinct velocities that are not opposites, every positive order gives an independent condition, even for collinear velocities of different lengths. The rank $`2d+1`$ exceeds the dimension $`3n-1`$. At opposite velocities of equal length the common speed drops out and Theorem 2 applies.

For a variation with nonzero base displacement all $`2d+2`$ derivative rows are independent as functionals of the field, against dimension $`2d+1`$ for a unit variation on the annulus. For pure velocity variations there are $`2d+1`$ independent rows against dimension $`3n-1`$. This proves generic embedding of the derivative record. Divided differences give the assertion on all sufficiently short schedules, since translating the ticks by $`t`$ reparametrizes the source by the diffeomorphism $`(v,h)\mapsto(\phi_{ht}v,h)`$.

### Why eleven can fail for every pattern

Take distinct base points with initial directions $`v,w`$. Fix the first speed at an interior value and take the ratio of the second to the first to be $`\rho`$, initially one. For $`N=2d+1`$ consider the $`N`$ equations

```math
 A_j(v)-\rho^j A_j(w)=0,\qquad 0\le j\lt N .
```

Prescribe $`A_1=1`$ at both states and all other entries through order $`N-1`$ zero. Set $`A_N(v)=1`$ and $`A_N(w)=0`$. The two flow directions and the ratio column in the differential then span exactly the coordinate axes in rows $`0,1,N-1`$.

It remains to fill rows $`2,\ldots,N-2`$. Along each geodesic use a parallel orthonormal transverse frame. Each of the $`2(n-1)=d-1`$ transverse axes across the two states gives two columns, for horizontal displacement and velocity variation. Assign a different even integer $`i=2,4,\ldots,2d-2`$ to each axis and prescribe the corresponding transverse gradient component along its geodesic to be $`(t/\epsilon)^i`$, with $`\epsilon>0`$ small. The field values and transverse gradients are freely prescribable along short disjoint arcs by using coordinates normal to the arcs and smooth cutoffs.

In parallel frames the horizontal and vertical Jacobi fields start as $`e+O(t^2)`$ and $`te+O(t^3)`$, respectively, for their assigned axis $`e`$. Both stay perpendicular to the geodesic velocity. Their pairings with the prescribed gradients give the two columns by taking Taylor coefficients. Multiply row $`j`$ by $`\epsilon^j`$ and each velocity column by $`\epsilon^{-1}`$. As $`\epsilon`$ tends to zero these columns become, up to sign, the unit columns for rows $`i,i+1`$. Indeed a gradient of order $`i`$ contributes only from row $`i`$ onward for a horizontal column and from row $`i+1`$ onward for a velocity column, with all higher terms vanishing in this scaling. This proves invertibility for small fixed $`\epsilon`$.

The transverse collision persists on an open set of fields. For each of them, divided differences for every sufficiently short schedule are uniformly close in $`C^1`$ to the derivative records. A regular zero of their difference persists under all such perturbations, with the ratio still allowed by the speed interval. This proves the claimed obstruction.

## Seven readings for a nonsingular flow in three dimensions

The following variant allows a scalar field of all state coordinates. Let $`K`$ be a compact invariant set in a smooth $`p`$-dimensional manifold with smooth flow and no zeros of its generator on $`K`$. Boundary points are allowed if the field and the generator have local smooth extensions. A generic smooth scalar field gives a record of $`2p+1`$ derivatives that separates $`K`$ with full ambient differential rank there. Consequently any $`2p+1`$ distinct, sufficiently close times work for that field. In particular **seven readings suffice when $`p=3`$**, even for a fractal invariant set. This count is a sufficient bound.

Indeed in flow-box coordinates the record is the list of ordinary derivatives along the first coordinate, from order zero to $`2p`$. At two distinct points prescribing these independently gives collision rank $`2p+1>2p`$. For any nonzero tangent variation the successive differentials have independent highest-order terms as in the immersion argument above. Use the same polynomial perturbation argument on the regular part of a neighborhood. Compactness of $`K`$ and the divided-difference argument give the simultaneous short-window assertion. If the flow has a common smooth base near the observed invariant set, pull this field back along the local coverings. This retains the complete sheet ambiguity while recovering the base state. The argument requires nonsingularity and makes no assertion at equilibria.

## What survives on a cover

For a Riemannian covering $`p:\widehat M\to M`$, pull the sensor back as $`f\circ p`$. Each vector of readings factors through the induced unit tangent covering $`Sp`$ because local isometries carry geodesics to geodesics. On any successful schedule,

```math
 \widehat F_{f\circ p,h}(\hat v)=\widehat F_{f\circ p,h}(\hat w)
 \quad\Longleftrightarrow\quad Sp(\hat v)=Sp(\hat w).
```

The right side already gives equality of the entire scalar signals for all real times. The reading map on the cover has full differential rank and its fibers are exactly the sheets. Since the embedded state downstairs is recovered, the joint path tests and the stationary prediction bounds in the [five-dimensional construction](frontier-five.md) apply to this scalar record too. The generic fields live on the **common position manifold**. A perturbation chosen independently upstairs can break the equality between sheets. The five coordinates refer to states on the attracting manifold and do not include transverse displacements.

## Context and scope

[Dirk Aeyels](https://doi.org/10.1137/0319037) and [Floris Takens](https://doi.org/10.1007/BFb0091924) developed generic observability and delay embedding results. [Sauer, Yorke and Casdagli](https://math.gmu.edu/~tsauer/pre/embedology.pdf) use polynomial perturbations and dimension estimates for delay maps. [Padoan and Astolfi](https://doi.org/10.1109/TAC.2015.2478128) discuss delay coordinates and local invertibility. [Eftekhari, Yap, Wakin and Rozell](https://doi.org/10.1103/PhysRevE.97.022222) study stability of delay embeddings. [Ng and Kutz](https://arxiv.org/abs/2608.14001) consider nonuniform sampling for linear systems, with results conditional on a Vandermonde rank conjecture.

The geodesic observation here is restricted to a function of position, constant on each unit tangent sphere above a point. The freely chosen full-state observable in classical generic arguments does not impose that constraint. The proofs above account explicitly for reversal collisions, the quantifier over sampling scales, and the difference between exact identifiability and conditioning. The literature search found no matching schedule criterion or short-window powers in the works above. This is a limited comparison and establishes no priority.
