# Smooth suspensions of punctured sphere maps and their finite covers

[Many covers](frontier-many.md) · [A four-puncture example](frontier-solid.md) · [Planar embedding](frontier-plykin.md#embedding-the-suspensions)

One smooth return map suffices for an entire family of covers. The delicate points are the one-prong ends, compatibility with deck transformations and ergodicity on the largest connected cover. Transitivity downstairs alone would give no such conclusion upstairs.

## Statement

Let $`P`$ be a sphere with $`b\ge 4`$ open disks removed. Suppose an orientation-preserving return class on $`P`$ preserves each boundary component and gives a pseudo-Anosov class of stretch factor $`\lambda>1`$ after the boundary circles are collapsed to marked points. Allow one-prong singularities there. Use isotopies preserving boundary circles setwise. Write $`P^\circ`$ for the open page.

There is a $`C^\infty`$ representative on the compact page, with the following simultaneous properties.

* Any specified lift of the original class to a connected finite cover of the open page transports through the isotopy to a lift of the representative. Completing each covered end by a circle gives a smooth covering of compact pages. Any commutation with the deck group and any permutation of ends are retained.
* The compact pages and their lifts admit compatible exterior attracting collars. Their roof-one suspensions are compact neighborhood attractors in the enlarged suspensions. For every planar page with an invariant outer end the enlarged suspension embeds smoothly in $`\mathbb R^3`$ and the flow extends to a smooth autonomous vector field there.
* On every such attractor the periodic points are dense. The flow has topological entropy $`\log\lambda`$ per unit time, and an ergodic full-support invariant probability of positive metric entropy giving the boundary zero mass. The page probabilities are compatible under covering projections and invariant under the deck transformations of the respective page covers. Typical forward orbits are dense. Ergodicity here concerns the full flow.

For any **prescribed finite family** of page covers one can also choose the construction so that compatible positive-entropy ergodic laws are physical in every embedded domain. Their basins have full volume in the interiors. Uniform attraction from the added exterior collar concerns the compact sets. The collar has different limiting statistics.

An original lift fixing all labels at an outer rim of covering degree one on each component still fixes those components. The smooth representative can rotate a boundary circle. The statement does not prescribe a pointwise boundary condition or a choice of framing.

## Removing one-prong singularities upstairs

Use the affine pseudo-Anosov representative $`f`$ on the marked sphere. In singular flat coordinates its linear part is $`\mathrm{diag}(\lambda,\lambda^{-1})`$ up to simultaneous changes of sign. A point with $`p`$ prongs has total flat angle $`p\pi`$, with $`p=2`$ at a regular marked point.

Take the connected regular cover of $`P^\circ`$ given by the kernel of

```math
 \pi_1(P^\circ)\longrightarrow H_1(P^\circ,\mathbb F_3)
 = E \simeq (\mathbb F_3)^{b-1}.
```

Every peripheral generator has order three in $`E`$. The first $`b-1`$ classes form a basis, and the last is minus their sum. In particular the cyclic subgroups they span are pairwise distinct. Complete the cover by points. This gives a closed orientable surface $`S`$ with

```math
 \chi(S)=|E|\left(2-\frac{2b}{3}\right)<0.
```

Indeed the open page contributes $`|E|(2-b)`$ and we add $`b|E|/3`$ points. The stabilizer of each added point is exactly its peripheral subgroup, and the deck action elsewhere is free. The local covering degree three multiplies $`p`$ by three, so each marked point lifts to genuine singularities of angle at least $`3\pi`$.

The cover is characteristic. Purity and orientation imply that $`f`$ acts trivially on $`E`$, since it preserves every peripheral homology class. Any lift $`F`$ therefore commutes with the deck group. It extends over the added points and is pseudo-Anosov on $`S`$ with the same stretch factor, by pulling back the two measured foliations. In particular the closed surface has no angle below $`2\pi`$.

## Equivariant smoothing and descent

Apply [Gerber and Katok, *Smooth models of Thurston's pseudo-Anosov maps*](https://www.numdam.org/item/ASENS_1982_4_15_1_173_0/), Sections 2–4 and 7. Their closed orientable surface theorem supplies a smooth model $`G`$ and a conjugacy $`J`$ isotopic to the identity such that $`JF=GJ`$. We need the particular construction, since existence of an unspecified smooth representative would give no control of the ends.

Here are the choices in [their formulas, pp. 180–184](https://www.numdam.org/item/10.24033/asens.1424.pdf#page=9). Use the same radii and the same slowdown function for all singularities with the same prong count $`l`$. In a flat sector with coordinates $`(u,v)`$ and $`r^2=u^2+v^2`$, replace the linear step near the center by time one of

```math
 \dot u=(\log\lambda)\psi_l(r^2)u,\qquad
 \dot v=-(\log\lambda)\psi_l(r^2)v,\qquad
 \psi_l(r^2)=c_l r^{2(l-2)/l}\quad\text{near zero},
```

where $`c_l>0`$ and $`\psi_l`$ equals one outside the small slowdown disk. The target sector is the one prescribed by $`F`$. As specified in [Section 2.2, pp. 175–176](https://www.numdam.org/item/10.24033/asens.1424.pdf#page=4), their formulas suppress permutations of singularities and prongs. In flat angular coordinates modulo $`l\pi`$ one follows the slow step by the sector identification, a shift through an integral multiple of $`\pi`$ to the corresponding target cone. This commutes with the local equation. In the smooth prong chart $`w=u+iv=(2/l)z^{l/2}`$ the shift is a rotation through an integral multiple of $`2\pi/l`$. The slowed vector field in $`z`$ has a polynomial Hamiltonian proportional to $`\mathrm{Im}(z^l)`$ near zero, as in their Section 4.

Deck transformations are isometries of the pulled-back flat metric and preserve the two foliations separately. In these cone charts they too identify sectors by shifts through integral multiples of $`\pi`$. The radii, equation and sector identifications are thus deck compatible, using $`DF=FD`$ for each $`D\in E`$. Consequently $`DG=GD`$. Interpolating $`\psi_l`$ with the constant one gives a deck-equivariant isotopy of homeomorphisms from $`F`$ to $`G`$. Indeed the interpolated fields have unique flows fixing the cone tips, pass through the same sector identifications and match the original step near the outer seams of the charts. The radii can be taken as in the construction since all intermediate speeds are bounded by the linear speed along the same local trajectories. The isotopy descends relative to every marked point.

### Why the conjugacy also descends

For $`D\in E`$, the map $`DJD^{-1}`$ is another conjugacy isotopic to the identity. Thus $`K=J^{-1}DJD^{-1}`$ commutes with $`F`$ and is isotopic to the identity. We show $`K=1`$.

Lift $`K`$ through its isotopy from the identity to the universal cover of $`S`$. The lift commutes with all universal deck transformations. This property determines the lift uniquely, since the fundamental group of a closed orientable surface of genus at least two has trivial center. Conjugation by any lift of $`F`$ preserves that property. Hence the two lifts commute. Displacement of the lifted $`K`$ is uniformly bounded in the lifted flat metric by deck invariance and compactness of $`S`$.

The universal cover with this metric is CAT(0) by the Euclidean cone angle criterion and Cartan–Hadamard. A geodesic through a cone point has angle at least $`\pi`$ on both sides. This condition is preserved by $`F`$ and its inverse, since on the angular line the induced increasing map satisfies $`a(t+\pi)=a(t)+\pi`$. Regular straight pieces stay straight. Thus each lifted iterate takes geodesics to geodesics, using the local-to-global property in CAT(0). For background on these flat geodesics see [*Towards the boundary of the fine curve graph*](https://doi.org/10.1112/topo.70074).

A nonconstant geodesic contains a regular straight subsegment. Its length under iteration grows without bound in forward time if its expanding component is nonzero and in backward time otherwise. Hence no two distinct points in the universal cover can remain at bounded distance under all iterates of the lifted $`F`$. Apply this to a point and its image by the lifted $`K`$. Commutation and bounded displacement give equality at every point, proving the assertion.

It follows that $`J`$ commutes with every $`D`$. Stabilizers are preserved exactly, and the distinct peripheral subgroups distinguish the marked points. Thus $`J`$ descends to a homeomorphism $`j`$ fixing each marked point. If $`g`$ denotes the descent of $`G`$ then $`jf=gj`$. On the open page $`g`$ is smooth, since the deck action is smooth and free there. This includes any unmarked interior singularities.

## Smooth boundary circles and exterior attraction

Near a marked point of $`p`$ prongs downstairs use its original flat angle $`\alpha`$ modulo $`p\pi`$ and flat radius $`r`$. The angular quotient changes no radii. Here the slowing exponent is $`\beta=2(3p-2)/(3p)>0`$ because the smoothing was performed upstairs. In the collar coordinate $`r=\exp(-1/R)`$, for sufficiently small $`R>0`$ the map rotates by an integral multiple of $`\pi`$ after the time-one step of

```math
 \dot R=c_{3p}(\log\lambda)R^2 e^{-\beta/R}\cos(2\alpha),
 \qquad
 \dot\alpha=-c_{3p}(\log\lambda)e^{-\beta/R}\sin(2\alpha).
```

Both right sides extend smoothly by zero for $`R\le0`$. Thus adding $`R=0`$ makes the map smooth with boundary value a rotation and every derivative of the deviation from that rotation zero. The radial reparametrization defines a smooth collar structure, with smooth changes of coordinates on the open overlap. An annular end of covering degree $`e`$ uses the same $`R`$ and angle modulo $`ep\pi`$. Its lifted step differs only by a sector shift and possibly a permutation of ends of equal degree. This gives a local diffeomorphism of pages under the covering projection including at the boundary, and smooth lifted return maps.

### Transport of compact mapping tori

Choose the compact page identification in the prescribed marking. A change of collar parameter does not change this marking, and the smooth compact surfaces can be identified in it by the [surface smoothing theorem](https://pi.math.cornell.edu/~Hatcher/Papers/TorusTrick.pdf). For compact planar pages the mapping class with freely moving points on each boundary circle is determined by the punctured-sphere class. Indeed first adjust the boundary parametrizations by collar isotopies. Iterating the capping sequence of Farb and Margalit, *A Primer on Mapping Class Groups*, Proposition 3.19, shows that the kernel for pointwise fixed boundary is generated by boundary twists. Those twists are isotopic to the identity once the individual boundary circles can rotate.

Thus one may take an isotopy on the **compact** base page from the initial return to the smoothed representative. Transport every chosen lift through this same isotopy by covering homotopy. The induced permutation on ends is constant, and any initial commutation with a deck map persists by uniqueness of lifting. The final lifts are smooth by the local covering charts. No extension of $`j`$ to boundary circles is used.

The compact mapping tori of the old and new lifts are homeomorphic, compatibly with the bundle projections. For a path of returns $`h_s`$, send $`(x,t)`$ in the mapping torus of $`h_0`$ to $`(h_t^{-1}h_0x,t)`$ in that of $`h_1`$. This respects the seams and the same formula works on all covers. In particular every compact exterior from the [drilling construction](frontier-drill.md) retains its smooth embeddability, even if its covered page has positive genus. Here one uses [uniqueness of smooth structures on three-manifolds](https://pi.math.cornell.edu/~hatcher/Papers/3Msurvey.pdf#page=1) for the individual domains. The flow and covering projections are already smooth in the new suspension coordinates, so the diffeomorphisms chosen for embedding need no compatibility with the original projections.

### Uniform attraction

Attach an exterior collar $`-\eta\le R\le0`$ to every end. Keep the angular shift there and use the time-one radial map of

```math
 \dot R=\exp\left(-\frac1{R^2}-\frac1{(R+\eta)^2}\right)
 \qquad(-\eta\lt R\lt0)
```

with zero endpoint values. Smooth gluing follows from flatness. This is compatible with every lifted covering. Under iteration each closed strip $`[-a,0]`$ for $`0<a<\eta`$ contracts uniformly to $`R=0`$, since its left endpoint increases to zero. The compact inner page is invariant with equality and is exactly the intersection of forward images of the page enlarged by this strip. Suspending with roof one gives a smooth vector field and the same uniform attraction, by uniform continuity for the bounded times between returns.

Adding the collar does not affect embeddability, since it is an ordinary boundary collar on the suspension. If a page is planar with an invariant outer end, the [disk isotopy embedding](frontier-plykin.md#embedding-the-suspensions) places its enlarged suspension in a solid torus in three-space. Push the vector field forward and use a smooth cutoff supported inside the enlarged suspension and equal to one on a neighborhood of the inner suspension. This gives a complete smooth autonomous field on $`\mathbb R^3`$. A connected regular cover used only for the probability argument may have positive genus. Its three-dimensional suspension exists intrinsically and requires no Euclidean embedding.

## Ergodicity on every connected finite lift

It is enough that $`j`$ is a conjugacy on the open page. Given any finite connected cover $`q:Y\to P^\circ`$ carrying a lift $`g_Y`$, pull it back along $`j`$. The resulting connected cover is

```math
 Y'=\{(x,y):j(x)=q(y)\},\qquad (x,y)\longmapsto(f(x),g_Y(y)).
```

Projection to $`y`$ is a homeomorphism conjugating this lift of $`f`$ to $`g_Y`$. This avoids any assumption that $`j`$ preserves the subgroup defining $`Y`$.

Use normalized pullback of flat area on $`Y'`$. The lifted affine map preserves it because its local area multiplier is one. Completing the ends by cone points makes a compact metric space. The regular locus obtained by deleting the finitely many singular or marked points is connected. In a regular flat rectangle, for any continuous function on the completion, the forward and backward Birkhoff averages exist and agree almost everywhere. Along a contracting segment the forward images have lengths tending to zero, so forward averages agree wherever defined on that segment. The segment stays in the regular locus under iteration because the exceptional set is invariant. Along expanding segments the backward argument applies. Fubini gives a single almost-everywhere value on the rectangle. A countable cover by rectangles with positive-area overlaps along chains propagates it to the whole regular locus. Applying this to a countable dense family of continuous functions proves ergodicity.

Transport the law by projection to $`Y`$ and give every boundary circle zero mass. The resulting probability has full support on the compact page. It is the uniform lift of the same downstairs probability at every degree, since normalized flat area has that property before transport. In particular it is deck invariant. Suspension with uniform time gives ergodicity under the full flow by restricting a flow-invariant function, constant along time fibers almost everywhere, to the return dynamics. A countable open basis and the ergodic theorem give dense forward tails almost surely. This argument makes no assertion of absolute continuity of the transported law in the smooth coordinates.

## Periodic points and entropy

The affine pseudo-Anosov map $`F`$ on the closed surface has entropy $`\log\lambda`$ and dense periodic points. One can use the [Markov rectangles summarized by Gerber and Katok, pp. 176–177](https://www.numdam.org/item/10.24033/asens.1424.pdf#page=5). The transition matrix has spectral radius $`\lambda`$. Its mixing Markov process gives connecting words between any two rectangles of positive area. A finite admissible word around a regular orbit avoiding all rectangle edges can therefore be closed to a periodic word. Nested past and future rectangles shrink to a point as their two widths contract by powers of $`\lambda^{-1}`$. These regular edge-avoiding orbits have full area, giving density.

Periodic points project to a dense set on the marked sphere. Discard the finitely many marked points, use $`j`$, then lift through $`q`$. A return permutes each finite fiber bijectively, so every lift of a periodic point is periodic. Density extends to the boundary by closure and survives suspension.

For entropy use the [compact fiber covering argument](frontier-solid.md#dynamics-on-the-solids). The quotient from $`S`$ to the marked sphere is uniformly finite-to-one, and $`j`$ preserves entropy on that sphere. Each compact covered page maps to the sphere by collapsing the end circles after projection. Its fibers are uniformly finite except at the marks. Those exceptional fibers are finite unions of circles acted on by angular isometries, so a fixed number of sufficiently short arcs suffices for every orbit length at a given resolution. Thus neither step changes topological entropy. The time-one map of a roof-one suspension has the same entropy as its return map by the finite-to-one product comparison in that argument.

### Metric entropy under finite projections

The normalized flat probability for $`F`$ has entropy $`\log\lambda`$. In the Markov rectangles, a specified run of $`n`$ rectangles confines the starting point to an expanding width at most $`C\lambda^{1-n}`$. Indeed the allowed transitions cross just once by [property (v), p. 176](https://www.numdam.org/item/10.24033/asens.1424.pdf#page=5), and the coordinate expands by $`\lambda`$ per step. The contracting width is bounded, so the mass of each such name is at most $`C'\lambda^{-n}`$. Rectangle boundaries and their translates have zero area. The entropy of the length-$`n`$ names is therefore at least $`n\log\lambda-\log C'`$, and the reverse rate bound follows from topological entropy.

Here is a finite-fiber comparison for both laws in this article. Suppose $`T`$ projects to $`U`$, with the projected probability, and there are at most $`d`$ points in almost every fiber. For a finite measurable partition upstairs and fixed $`n`$, partition the base by the **set** of possible length-$`n`$ names in the fiber. This is a finite measurable partition, using Borel representatives and local sections on the open pages. Exceptional boundary fibers are null and can be discarded. For a block of $`a`$ consecutive visits under $`U^n`$ to that partition, at most $`d^a`$ upstairs names of length $`an`$ are possible. The Shannon chain rule bounds the upstairs entropy rate of the original partition by

```math
 \frac{h(U^n)+\log d}{n}=h(U)+\frac{\log d}{n}.
```

Let $`n`$ grow and take the supremum over partitions. The reverse bound follows by pulling partitions back, giving equality. Thus the closed affine model, its sphere quotient, the conjugate systems and their finite page lifts all have metric entropy $`\log\lambda`$ for the transported flat laws. Time one in the suspension is measurably a product of the return with the identity on the half-open unit interval with Lebesgue measure. Its metric entropy is unchanged.

## Physical laws for a prescribed finite family

For the [many-domain construction](frontier-many.md) we can choose a second law, with a stronger relation to volume. Fix all desired covers, including the regular one used for prediction, **before** choosing the slowdown. Let $`d`$ be the largest degree and replace the mod-three kernel by its intersection with **all** subgroups of $`\pi_1(P^\circ)`$ of index at most $`d`$. This is a finite-index characteristic subgroup. There are finitely many such subgroups because the group is finitely generated and each subgroup of index $`a`$ comes from a transitive permutation action on $`a`$ letters with a distinguished letter.

Write $`W`$ for the new finite deck group. This regular cover maps to every specified cover and to the mod-three one. The local ramification degree $`e_i`$ over mark $`i`$ is a multiple of three. The new closed surface has genus at least two by the Euler characteristic computation with $`|W|/e_i`$ added points over each mark. The image of any stabilizer over mark $`i`$ under $`W\to E`$ is exactly the corresponding peripheral subgroup of $`E`$.

Repeat the construction on this closed surface, again calling the affine lift $`F`$, its smooth model $`G`$ and the conjugacy $`J`$. Three details account for the larger group.

1. Conjugation by $`F`$ can induce a nontrivial automorphism $`\sigma`$ of $`W`$. The same local equivariance gives $`GD=\sigma(D)G`$ for every $`D\in W`$, throughout the slowdown isotopy with the same $`\sigma`$. In fact $`D`$ identifies the source sectors and $`\sigma(D)`$ identifies their target sectors. The exponent in the boundary equation at mark $`i`$ now uses $`l=e_i p`$ in place of $`3p`$, and remains positive.
2. Take $`a`$ equal to the order of $`\sigma`$. Both $`F^a`$ and $`G^a`$ commute with $`W`$. Apply the bounded-displacement proof above to $`J^{-1}DJD^{-1}`$ commuting with $`F^a`$. It follows that $`J`$ itself commutes with $`W`$. The images of stabilizers in $`E`$ distinguish the marks as before. This power is used solely in the proof. The return still represents the original class.
3. By the [Gerber–Katok theorem, pp. 174 and 180](https://www.numdam.org/item/10.24033/asens.1424.pdf#page=9), this $`G`$ is Bernoulli for a smooth everywhere positive probability density $`\nu`$ on the closed surface. Every positive power is ergodic. For each deck map $`D`$, the measure $`D_*\nu`$ is $`G^a`$-invariant and equivalent to $`\nu`$, since the deck maps are smooth, including the rotations at the cone points in the smooth prong charts. Ergodicity gives $`D_*\nu=\nu`$. Moreover $`(DG)^a=D'G^a`$ for some $`D'\in W`$. Raising both sides to the order of $`D'`$ gives a common positive power of $`DG`$ and $`G`$. Thus every $`DG`$ preserves $`\nu`$, is ergodic and has the same positive metric entropy as $`G`$. Positivity follows because a nonatomic Bernoulli system has a nontrivial independent coordinate partition. Finiteness follows from topological entropy.

Any specified final lift on a covered open page is a factor of one of these $`DG`$. Indeed choose one point in the largest cover and choose $`D`$ so its image under $`DG`$ projects to the prescribed image on that page. Uniqueness of lifting on the connected open surface gives equality everywhere. This argument works for nonregular intermediate pages as well.

Project $`\nu`$ to every selected open page, assigning the added boundary zero mass. The probabilities are compatible uniform lifts because $`\nu`$ is deck invariant. They are ergodic and have the same strictly positive metric entropy by the finite-fiber comparison. Their densities are smooth and positive on the interiors by finite smooth local projection. Suspension preserves these properties, with ergodicity understood for the full flow. In each smoothly embedded compact domain, ordinary three-dimensional volume on the interior is therefore equivalent to the suspended law. By the continuous-time ergodic theorem applied to a countable dense family of continuous functions, almost every interior point for volume has this law as its empirical limit. This proves physicality.

This last law may differ from the transported flat law of entropy $`\log\lambda`$. The assertion of a full-volume basin applies to the interior. In the exterior collar the radial coordinate tends to zero and the angular motion follows the boundary rotations, hence trajectories there instead approach boundary cycles.
