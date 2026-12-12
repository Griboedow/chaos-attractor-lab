# Smooth mixing attractors from punctured pseudo-Anosov maps

[Arbitrary thin families](frontier-thin.md) · [A concrete torus model](frontier-plykin.md) · [The solid construction](frontier-smooth.md) · [Results guide](frontier-hidden.md)

The open mapping torus used to distinguish the spaces can be retained while its flow is changed to have a thin hyperbolic attractor of any prescribed dimension strictly between two and three. The same change works on a finite collection of connected lifts. This section proves the realization used in the [family theorem](frontier-thin.md).

## Input and output

Start with the affine pseudo-Anosov map $`f`$ of a marked sphere as in the [periodic orbit lemma](frontier-thin.md#2-choosing-primitive-orbits-in-a-prescribed-finite-class). The finite invariant set $`E`$ of marked points contains all singularities and may contain ordinary periodic points. Let $`\lambda>1`$ be the expansion factor and $`\mu=1/\lambda`$. Use connected finite covers of the punctured sphere to which the map lifts, with the particular lifts specified in the construction. The topology of each open mapping torus and all projections are retained up to homeomorphism.

We will construct a smooth return on the punctured sphere and smooth flows on these mapping tori. Each will have a transitive, locally maximal hyperbolic attractor. The suspended sets have topological dimension two. Their common Hausdorff and box dimension $`d\in(2,3)`$ and the topological entropy $`h>0`$ per time unit can be prescribed independently. A smooth scalar field gives a five-sample embedding of a compact trapping region downstairs. A time change makes all these flows mixing, including the flow on the regular cover used in the stationary comparison.

This is a derived-from-pseudo-Anosov construction. Related sources include [Carrand's explicit perturbation](https://jerome-carrand.github.io/pdf/Smooth_generalized_interval_exchange_transformations_with_wandering_intervals_from_explicit_derived_from_pseudo-Anosov_maps.pdf) and [Barge and Martensen on surface attractors](https://arxiv.org/abs/1002.1485). Below we need control of every marked end, including regular or one-prong ends, and of the stable derivative on the entire invariant set.

## Flat coordinates and a uniform gap bound

Off $`E`$ the coordinates $`(s,u)`$ are stable and unstable flat coordinates. Changes of coordinates are translations with a possible simultaneous reversal of signs. In adapted charts $`f`$ acts with linear part $`\mathrm{diag}(\mu,\lambda)`$ up to this same sign. At an $`l`$-prong mark the flat completion has total angle $`l\pi`$, with $`l=2`$ at an ordinary mark. Use polar angle modulo $`l\pi`$ and the smooth coordinate $`r^{2/l}e^{2i\theta/l}`$ for the filled disk. Locally the map can also permute prongs, by a rotation through an integral multiple of $`\pi`$ in the cone coordinates. All the formulas below respect this convention. The lifts have the same charts away from the deleted points and the angles at the added points are multiplied by the local degrees.

There are no saddle connections in either invariant direction, even counting ordinary marks as possible endpoints. Such a segment would give arbitrarily short segments joining marks by forward or backward iteration. But disjoint embedded cone disks give a positive lower bound, including for a segment that returns to the same mark. There are also no closed regular straight leaves, by the same shrinking argument in a finite cover by disks and cone charts. In a cone chart a regular periodic straight trajectory would have to develop to a straight segment returning with the same oriented tangent, hence with identity rotational holonomy and zero displacement.

On the orientation double cover of the direction field, completed by points, the structure is translational. If the directions are already orientable, use the original translation surface. Absence of saddle connections persists. By [Yoccoz, Corollary 5.5](https://www.claymath.org/library/proceedings/cmip010c.pdf#page=28), every infinite half-leaf is dense. This projects to the same conclusion downstairs. In particular segments of stable lines avoiding the open disks of any given small radius about $`E`$ have uniformly bounded length. Otherwise compactness of the directed starting data away from those disks and continuous dependence of the straight flow would give an infinite half-leaf avoiding them. Finite half-leaves end at a mark.

## Replacing the singularities with smooth sources

Write $`D_r`$ for the union of open flat disks of radius $`r`$ about $`E`$. Choose $`0\lt \eta\lt 1`$ and $`1/\lambda\lt \alpha\lt 1`$. Take a nonnegative smooth cutoff $`\chi`$, equal to one on $`[0,\alpha^2]`$, at most one everywhere, and zero near and above one. Take a smooth even compactly supported weight $`w`$ equal to one on $`[-1,1]`$, nonincreasing on the positive axis after one, with

```math
 0\le w\le1,\qquad
 |w'|\lt \frac{\eta\mu}{\lambda-\mu}.
```

A sufficiently long taper gives such a weight. Put

```math
 P(s,u)=w(s)\int_0^s\chi(t^2+u^2)\,dt .
```

This is odd in $`s`$, even in $`u`$, equal to $`s`$ on the disk of radius $`\alpha`$, and compactly supported. Its stable derivative is nonpositive outside the unit disk, since there the integrand at the endpoint vanishes. Everywhere $`P_s>-\eta\mu/(\lambda-\mu)`$, since the integral has absolute value at most one.

Choose $`\epsilon>0`$ so small that all the following modifications and their images fit into disjoint cone charts. In those charts replace $`f`$, keeping the given prong permutations, by

```math
 F(s,u)=
 \big(\mu s+(\lambda-\mu)\epsilon P(s/\epsilon,u/\epsilon),\ \lambda u\big).
```

The formula lifts in the angular coordinate, with the same branch as the original map. Indeed on a developed half-plane the unstable sign is preserved and the stable coordinate is strictly increasing with a unique zero at $`s=0`$. On neighboring sectors the simultaneous sign convention gives the same formula. The interpolation multiplying the correction by a factor from zero to one gives local homeomorphisms, including at the center where the two coordinates have positive linear factors. All these maps have degree one, hence are homeomorphisms. Off the marks they are smooth diffeomorphisms. The final map is dilation by $`\lambda`$ and a prong rotation on the inner disk of radius $`\alpha\epsilon`$. In the filled smooth coordinate it is a rotation times dilation by $`\lambda^{2/l}`$. Thus $`F`$ is smooth everywhere with a source cycle at every cycle of marks.

Let $`K`$ be the complement of $`D_\epsilon`$. Choose $`1\lt \beta\lt \alpha\lambda`$. Then

```math
 F(K)\subset U=\mathbb S^2\setminus D_{\beta\epsilon},
 \qquad
 (1-\eta)\mu\lt a(x)\le\mu\quad(x\in K),
```

where $`a`$ is the stable derivative in adapted signs. The first claim uses $`F^{-1}(D_{\beta\epsilon})=D_{\beta\epsilon/\lambda}`$ and the second uses the sign of $`P_s`$. This radial cutoff works even if $`\lambda`$ is close to one.

## Adjustable stable contraction without changing the open manifold

Choose $`1\lt \gamma\lt \beta`$. On each stable line leave points of $`D_{\gamma\epsilon}`$ fixed and collapse each component of its complement to the midpoint along that line. Apply the same rule on rays ending at a mark. All these intervals have bounded length by the gap bound. The resulting map $`J`$ is nondecreasing along each line. Its signed displacement $`v`$ in a local stable orientation is bounded and Borel. Outside the open disks it is half the difference of the distances to first entry on both sides. Those distances are infima over rational times of entry into an open set. At a reversal of local orientation the displacement changes sign.

Here is how to smooth this displacement even on the singular flat surface. Choose a buffer radius strictly between $`\epsilon`$ and $`\gamma\epsilon`$. Outside the buffer disks use convolution of the signed displacement in flat coordinates with a smooth radial probability kernel of sufficiently small support. A common support radius exists by the positive chart radius on that compact region. The definitions agree because chart changes are translations and simultaneous sign changes and the kernel is radial. Use zero inside the buffer disks, with agreement in a neighborhood of their boundaries since the kernel only sees zero displacement there. Denote the smoothed displacement by $`\bar v`$.

The derivative $`1+\partial_s\bar v`$ is nonnegative. It is the derivative of a local average of translated nondecreasing maps in the stable coordinate. This comparison uses displacement along the line and does not require the endpoints of the displacements to lie in the same chart. On $`U`$ it is zero. Indeed every shifted short stable segment there stays outside $`D_{\gamma\epsilon}`$ for all shifts in the support, hence is collapsed to a single midpoint. These conclusions hold by taking the support radius smaller than the two strict radial margins.

For $`0\lt \tau\le1`$ move each point along its stable line by $`(1-\tau)\bar v`$, obtaining $`G_\tau`$. It is the identity near the closed source disks of radius $`\epsilon`$. The developed stable coordinate is strictly increasing with derivative at least $`\tau`$, equal to $`\tau`$ on $`U`$. In particular no motion on a ray crosses a mark, since the displacement is zero near the end and the coordinate is strictly increasing. At every regular point the finite segment of motion lies in the regular part, so by continuation along it the map is smooth with unchanged transverse coordinate in compatible charts. Increasing $`\tau`$ to one gives an isotopy through diffeomorphisms, by the positive derivative and degree one. In particular $`G_\tau(K)=K`$.

Now set $`F_\tau=F G_\tau`$ and $`\Lambda_\tau=\bigcap_{j\ge0}F_\tau^j K`$. We have $`F_\tau(K)=F(K)\subset\mathrm{int}(K)`$. Thus the intersection is invariant, connected and attracts $`K`$ uniformly by nested compactness. Its complement consists exactly of the points tending backwards to a source cycle, since $`F_\tau^{-1}`$ contracts the removed disks. On $`\Lambda_\tau`$ the derivative in flat frames has the triangular form, up to simultaneous sign,

```math
 \begin{pmatrix}a_\tau(x)&b_\tau(x)\\0&\lambda\end{pmatrix},
 \qquad
 (1-\eta)\tau\mu\lt a_\tau(x)=\tau a(G_\tau x)\le\tau\mu .
```

This gives uniform hyperbolicity. The stable line is fixed in the charts and the slope of the unstable line relative to the second axis obeys $`z(F_\tau x)=(a_\tau(x)z(x)+b_\tau(x))/\lambda`$. This contracts the space of continuous slopes under forward transport. The fixed slope is bounded and the second coordinate expands by $`\lambda`$. No uniform bound on the derivative on the whole of $`K`$ is needed for this step.

## A bounded collapse to the affine system

We justify transitivity and entropy, in particular on the connected regular cover. First work on the filled sphere. Regard a stable singular leaf as its star of rays including the central mark. Regular leaves missing the marks are lines. No different marks can share a stable or unstable leaf by absence of saddle connections.

The maps $`F_\tau`$ and $`f`$ send every stable leaf to the same target leaf, preserving the same assignments of rays. They differ there by a uniformly bounded distance **along** that leaf. Indeed the correction for $`F`$ is a bounded stable segment in a cone chart, and $`G_\tau`$ moves by bounded length along a stable line. Consequently

```math
 H_n=f^n F_\tau^{-n}
```

moves each leaf onto itself, preserving order and fixing each ray setwise. The intrinsic distance from $`H_{n+1}x`$ to $`H_n x`$ is at most $`C\mu^n`$ by contraction under $`f^n`$. Thus the maps converge uniformly to a continuous map $`H`$ with $`HF_\tau=fH`$. The leafwise limit exists in each complete line or star, has bounded displacement and is nondecreasing. Hence it maps each line and ray onto itself. Fibers are compact intervals there, or a finite star over a mark.

On the source disks $`H`$ is projection onto the unstable rays along stable segments. In fact the inverse iterates there are scalar contractions with the inverse prong rotations. Applying the affine forward iterates cancels these rotations, fixes the unstable coordinate and multiplies the stable coordinate by $`(\mu/\lambda)^n`$. Hence any point outside $`\Lambda_\tau`$ lies in the relative interior of a collapsed interval along its stable line, with the whole small star collapsed at a center. Its value belongs to an unstable leaf of a mark.

The following points ensure a uniform finite bound on the fibers after restriction to $`\Lambda_\tau`$.

1. No nondegenerate interval contained in a fiber can lie wholly in $`\Lambda_\tau`$. Its backward iterates in the set would grow at least as $`\mu^{-j}`$ in stable length while remaining in fibers of uniformly bounded diameter.
2. Within any fiber the points in the backward source basins form a connected set. For two of them, apply the same sufficiently large negative iterate. Both now lie in source disks with the same projected value under $`H`$, so they are in the same disk. In a cone disk the points projecting to a given point of a noncentral unstable ray lie along a single stable segment. Over the center they lie in the stable star. In either case the unique connecting arc in the stable leaf stays in that disk, and returning forward proves the assertion.
3. This basin part is relatively open and dense in every nondegenerate fiber by the preceding argument. It cannot include an outer endpoint, since points in the open basin collapse on a neighborhood along the leaf. The remaining points are therefore the outer endpoints. Singleton fibers away from the centers survive as well.

It follows that $`H|_{\Lambda_\tau}`$ is onto, with fibers bounded by the maximum of two and the finitely many prong counts. Singleton fibers are dense in $`\Lambda_\tau`$. At an endpoint of a nontrivial fiber, approach from the outside along its line or ray. Along any such line the exceptional values on the finitely many unstable singular leaves form a countable set by transversality. Choose nearby values in the image of the approaching interval avoiding this countable set. They have singleton preimages in that interval.

Every relatively open nonempty part of $`\Lambda_\tau`$ therefore contains the whole inverse image of a nonempty open set of the sphere, by compactness at a singleton fiber. Mixing of flat area for $`f`$ now gives topological mixing on $`\Lambda_\tau`$. Regular periodic points of $`f`$ are dense by the rectangle proof in the [orbit lemma](frontier-thin.md#2-choosing-primitive-orbits-in-a-prescribed-finite-class). They cannot be on unstable rays of marks, since these rays contract in reverse time. Their single preimages are periodic and dense in the attractor. Bounded finite fibers give entropy $`\log\lambda`$ on the attractor by the [block cover argument](frontier-plykin.md#dense-periodic-points-and-transitivity).

All the connected lifted pages have the same proof. The isotopy lifts from the specified affine maps. The corrections along stable segments lift along those segments, preserve the assigned prongs and have the same displacement bounds. At the added points radial dilation with prong rotation is again smooth in the filled coordinate for the new prong count. The lifted map on the punctured page and the projection are smooth. Flat mixing on the corresponding affine page was proved in the orbit lemma. Regular periodic points there are dense since they lift from dense periodic points downstairs and have finite fibers. In particular each lifted invariant set is the full inverse image of the base set and has the asserted dynamical properties.

## Choosing the dimension

There are no intervals along stable lines in $`\Lambda_\tau`$. The backward images of such an interval would have unbounded length and avoid all removed disks, contradicting the uniform gap bound. Local product structure of a hyperbolic attractor therefore gives zero-dimensional stable slices times unstable intervals. This gives topological dimension one and empty interior on the section.

By the [surface dimension formula, Theorem 1.1 and Remark 1.2 in Díaz, Gelfert, Gröger and Jäger](https://users.fmi.uni-jena.de/~tjaeger/preprints/HyperbolicGraphs.pdf#page=3), the Hausdorff and box dimensions coincide and are $`1+d_s`$ where the stable dimension solves $`P(d_s\log a_\tau)=0`$ for topological pressure on this basic set. The flat metric can be extended smoothly across the omitted disks away from a neighborhood of the attractor. The derivative bounds and the entropy give

```math
 \frac{\log\lambda}{\log(\lambda/((1-\eta)\tau))}
 \ \le d_s\le\
 \frac{\log\lambda}{\log(\lambda/\tau)} .
```

For the fixed cutoff the dimension is continuous in $`\tau>0`$ by the same surface result, since the hyperbolic continuations are the maximal invariant sets in the common isolating region $`K`$. Given $`2\lt d\lt 3`$, first choose $`\eta`$ small enough that the lower bound at one exceeds $`d-2`$. The upper bound tends to zero as $`\tau`$ decreases to zero. Hence some positive parameter gives $`d_s=d-2`$. All finite lifts have that dimension by smooth covering charts on the compact trapped set. Suspension adds one to the topological, Hausdorff and box dimensions by the local product with an interval. For Hausdorff dimension the lower bound follows by slicing a product cover at each time and integrating, and the upper bound follows from the box count.

## Trapping and embedding the suspensions

Suspend with constant return time one first. The mapping torus of the punctured return is homeomorphic to that of the original affine return by the isotopy, including on the prescribed covers. For the intermediate covers in the [family construction](frontier-thin.md), each such mapping torus is therefore homeomorphic to an open link exterior in $`S^3`$. By [uniqueness of smoothing in dimension three](https://web.dm.unipi.it/martelli/didattica/matematica/2023/Manifolds.pdf#page=102) it is diffeomorphic to this exterior. Removing a point of the link from the surrounding sphere puts the entire open exterior in $`\mathbb R^3`$. The regular cover is only auxiliary and needs no embedding.

In the filled suspension remove small open tubes around the suspended source cycles. In flat coordinates choose their radius at phase $`t\in[0,1]`$ proportional to $`\lambda^{-t}`$ with the same proportionality constant on all pages. The local dilation makes the tube boundaries smooth across the seam, and positive flow points strictly out of the removed tubes. Their compact exterior $`W`$ is forward invariant and contains the suspended set in its interior. Every other point tends backward to a source cycle, so the suspended set is the intersection of the forward images of $`W`$ and attracts it uniformly. Removing smaller tubes gives a collar and does not change the homotopy type. This works by pullback on each cover.

## The clock and the sensor

For the constant clock use the [five-reading additive construction](frontier-solid.md#six-angle-readings-or-five-scalar-readings) on the base. Choose smooth planar coordinates $`x=(x_1,x_2)`$ on the open sphere page into the unit disk, deleting at least one mark to allow the embedding. With phase $`t`$ in turns, sample at $`0,1/4,1/2,3/4,1`$ the function

```math
 \cos(2\pi t)+\delta w_0(t)
 \left(x_1\cos(2\pi(t-1/8))+x_2\sin(2\pi(t-1/8))\right).
```

Here $`0\lt \delta\le10^{-4}`$ and $`w_0`$ is the cutoff of the cited construction, one on $`[1/8,5/8]`$ and supported in $`[1/10,13/20]`$. That proof only uses bounded page coordinates and the invertibility of the return. In particular the active pair of samples is inside one chart between successive seams and has orthogonal projection directions. The weight vanishes near each seam. The same proof gives a smooth embedding of the compact trapping region $`W`$, with full differential rank even on its boundary.

Make a smooth positive change of speed arbitrarily close to one, supported in a small flow box at one of two different base periodic orbits and disjoint from the other. The period of the first changes strictly under a nonzero nonnegative bump in the time density, so their ratio can be made irrational. Use the same change by projection on all the covers. All lifted periods of these orbits are integral multiples of the corresponding base periods, so each model still has two incommensurable periods. The five-sample embedding on the compact base persists by openness in $`C^1`$ and smooth dependence of the flow on the change. The trapping property and the sets themselves persist.

For clarity the return time now varies, but the section and its return map are unchanged. Hyperbolicity survives. If $`r`$ is the positive smooth return time, the derivative over a section point, split into the section and flow direction, transports $`(v,z)`$ to $`(DF_\tau v,z-Dr\,v)`$ at the fixed time equal to the return time of the reference point. On the stable bundle the graph of $`z=\sum_{j\ge0}D(r\circ F_\tau^j)v`$ is therefore invariant and contracts exponentially by the tail estimate. On the unstable bundle use $`z=-\sum_{j\lt 0}D(r\circ F_\tau^j)v`$ and backward time. Uniform bounds above and below on $`r`$ and bounded transport between sections give the flow splitting.

Transitivity and density of periodic points persist under the time change. By [Fisher and Hasselblatt, Theorem 6.2.12 and Proposition 6.2.19](https://www.ms.u-tokyo.ac.jp/publication/docs/lecturenotes16-hasselblatt.pdf#page=309), incommensurable periods on these basic sets imply topological mixing. The flows also satisfy the dense strong unstable condition used in [Bowen and Ruelle, Remark 3.5 and Theorem 5.1](https://www.ihes.fr/~ruelle/PUBLICATIONS/%5B42%5D.pdf). Indeed fix an arbitrary point $`x`$ and an open target. By mixing, for all large $`t`$ there is a point close to $`\Phi_{-t}x`$ reaching a smaller target at time $`t`$. This works uniformly in the starting point by taking a finite cover by small relative open sets. By local product structure its weak stable plaque meets the strong unstable plaque through $`\Phi_{-t}x`$, with arbitrarily small time adjustment when the cover is sufficiently fine. After time $`t`$ the intersection point therefore reaches the original target by stable contraction and is in the strong unstable leaf of $`x`$. This proves density. The physical probability on each hyperbolic attractor has full support, is mixing and has a basin of full volume in a trapping neighborhood. In particular on the regular cover it is invariant under every deck transformation by uniqueness and preservation of volume null sets. Its projections are the corresponding physical probabilities by the same null-set argument in smooth covering charts.

Finally the time-changed entropy is finite and positive. Finiteness follows from smoothness on a compact neighborhood, and positivity from the [suspension entropy formula](https://arxiv.org/pdf/1209.6542#page=11) applied to a positive-entropy return probability with the bounded positive roof. The topological entropy is common to all levels by the bounded finite-fiber argument for time one. A global constant time rescaling then sets it to any desired $`h>0`$. Divide the sampling step by the same speed multiplier so all delay-map statements remain true. This prescribes the entropy without changing the dimension or topology of any attracting set.
