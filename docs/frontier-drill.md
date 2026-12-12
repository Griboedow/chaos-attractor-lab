# One braid puts every prescribed cover in three-space

[General construction](frontier-many.md) · [Flows in three-space](frontier-three.md)

A punctured disk can have finite covers of positive genus. Even if the original page times a circle embeds in three-space, the product of a covering page with a circle may fail to embed. We can remove one link downstairs so that **all the prescribed lifted exteriors embed**, while keeping the circle as a common clock.

## Simultaneous drilling lemma

Let $`P`$ be a closed disk with the interiors of $`r`$ pairwise disjoint smaller disks removed. Let $`p_i:F_i\to P`$ be finitely many connected unbranched covers of degrees $`d_i`$. Fix a closed disk $`B`$ in the interior of $`P`$.

There is a pure closed braid $`L\subset (\mathrm{int}\,P\setminus B)\times S^1`$ of

```math
 b=\sum_i\big(1+d_i(r-1)\big)
```

strands such that the following holds for every $`i`$. Put $`L_i=(p_i\times\mathrm{id})^{-1}L`$. The compact exterior

```math
 X_i=(F_i\times S^1)\setminus\mathrm{int}\,\nu L_i
```

admits a smooth embedding into $`S^3`$ and hence into $`\mathbb R^3`$. Here $`\nu`$ denotes a sufficiently small closed tubular neighborhood. Each strand of $`L`$ is the graph of a smooth map from the time circle to the page. A lifted component can run around the clock more than once. The proof uses a distinguished sublink of $`L_i`$ whose components each run around once.

The disk $`B`$ is available for further strands. More generally, drilling any additional disjoint link in the interior preserves the conclusion by restriction of each embedding. This includes moving those extra strands around the original strands, provided forgetting them recovers the original link up to isotopy.

## One moving strand at a time

Cut $`P`$ into a disk along $`r`$ disjoint proper arcs missing $`B`$. For instance connect each inner boundary to the outer one by a separate arc. The lifted pieces in $`F_i`$ are $`d_i`$ disks. The graph recording which sides are joined has $`d_i`$ vertices and $`rd_i`$ edges, counting loops and parallel edges. It is connected. Glue first along a spanning tree. Each such gluing joins two disks across an interval, so the result is still a disk. This leaves

```math
 h_i=rd_i-(d_i-1)=1+d_i(r-1)
```

pairs of sides. Equivalently, cutting $`F_i`$ along the corresponding $`h_i`$ remaining arcs gives one disk. Denote the arcs by $`a_{ij}`$ for $`1\le j\le h_i`$.

Choose $`b`$ distinct interior starting positions downstairs, off the original arcs and outside $`B`$, one for each pair $`(i,j)`$. Lift its position to a point of $`F_i`$. Draw a smooth closed walk from this point crossing $`a_{ij}`$ transversely once and missing all other remaining arcs on this page. In the cut disk, connect the starting point to the two copies of a common interior point of the chosen arc, arranging a smooth crossing after regluing. The paths can avoid the lifted disks over $`B`$ and every lift of every other stationary position. Deleting finitely many disjoint interior disks and finitely many points leaves the cut disk path connected.

Give each walk its own time interval, with the intervals pairwise disjoint even across different pages. Parametrize each walk by a smooth change of speed, stationary near both ends of its interval and throughout the rest of the clock. Use positive speed at the crossing. Project these walks to $`P`$ and take their graphs against the time coordinate. At any time at most one position moves and that position avoids all the others. This proves that the resulting $`L`$ is a smooth pure closed braid. Its full inverse image in $`F_i\times S^1`$ contains the original $`h_i`$ time graphs on that page, a sublink $`K_i`$.

## Filling along the distinguished sublink

Fix one page, suppress the index $`i`$ and round the corners of $`F\times D^2`$. Its boundary is the closed three-manifold

```math
 U=(F\times S^1)\cup_{\partial F\times S^1}(\partial F\times D^2).
```

All strands lie away from the rounding. Reversing the disk cuts gives $`F`$ one two-dimensional zero-handle and $`h`$ one-handles whose co-cores are the chosen arcs. Taking the product with $`D^2`$ gives a four-ball with $`h`$ four-dimensional one-handles. Their belt spheres in $`U`$ are

```math
 S_j=\partial(a_j\times D^2)
     =(a_j\times S^1)\cup(\partial a_j\times D^2).
```

The $`j`$th component of $`K`$ crosses $`S_j`$ at exactly one point, transversely, and misses the other belt spheres. Attach a framed two-handle along each component of $`K`$. These are exactly the geometric intersections required for [handle cancellation, Lemma 7.5 in Sadykov's notes](https://math.k-state.edu/~sadykov/4-manifolds.pdf). To cancel successively, order the chosen one-handle last and its matching two-handle first. The other belt spheres and the other attaching circles survive this surgery with their original intersections since they are disjoint from the chosen attaching circle. Transport them through the cancellation diffeomorphism and repeat. The final four-manifold is a four-ball.

On the boundary, attaching each two-handle replaces a tubular neighborhood $`S^1\times D^2`$ with $`D^2\times S^1`$. Thus the exterior of $`K`$ in $`U`$ embeds in the resulting boundary $`S^3`$. Restriction first to the page product with those tubes removed, and then to the exterior of the full lifted braid, gives the required embedding. The image is proper because the original page has boundary and the caps over it are outside the image. Remove a point in the complement to get three-space. Different covers can use different fillings and embeddings.

## Independent check in dimension three

The same surgery has a short fundamental group check. Work with the exterior of $`K`$ in $`U`$, before removing any other strands. Each sphere $`S_j`$ punctured by the tube of its matching strand gives a disk spanning that strand's meridian in the exterior. Hence restoring all original tubes kills only already trivial meridians. By van Kampen the exterior has fundamental group $`\pi_1(U)`$.

The projection $`U\to F`$ induces an isomorphism on fundamental groups. Filling $`F\times S^1`$ by the caps over its boundary kills the clock generator and introduces no other relations, since each cap has fundamental group generated by its boundary-page direction. The chosen walks give a free basis of $`\pi_1(F)`$ up to conjugating and inverting individual elements, by collapsing the cut disk to the vertex of a bouquet. A framed surgery kills one longitude per tube, with any meridional corrections already trivial. The quotient group is therefore trivial. The [smooth Poincaré theorem](https://www.claymath.org/library/monographs/cmim03.pdf) again identifies the filled boundary as $`S^3`$.

## Use with the observation covers

A surjection from $`\pi_1(P)`$ onto a finite group and any finite list of transitive actions give precisely the type of covers used here. If the actions all have degree $`D`$ and there are $`N`$ of them, this construction needs $`N(1+D(r-1))`$ strands, with no assertion of minimality. The unbranched covering of each drilled exterior is still obtained by following the page coordinate and applying the original monodromy. Every base page generator can be drawn at a fixed clock time avoiding the finitely many strand positions, so the full monodromy survives. The construction provides embeddings of the individual total spaces. It imposes no geometric symmetry of the embeddings in three-space.

## One more strand makes the monodromy pseudo-Anosov

Start with any smooth pure closed braid on $`P`$. Count each boundary component as a puncture and mark every old strand position at time zero. Suppose the resulting punctured sphere $`S`$ has at least three punctures. Let $`q`$ be an extra point missing the old tracks, possible since a finite union of smooth curves has empty interior. Given any homomorphism $`\rho:\pi_1(S,q)\to G`$ to a finite group, we can add a strand at $`q`$ and move it along a loop in

```math
 [\ker\rho,\ker\rho]
```

so that the monodromy on $`S\setminus\{q\}`$ is pseudo-Anosov. Here and below monodromy means the mapping class on the punctured interior, so boundary twists have no effect. If a location for $`q`$ was specified in advance away from the initial positions, a small perturbation of the old tracks relative to their ends makes them avoid it.

**Allowed pushes.** Write $`\Pi=\pi_1(S,q)`$. Intersect all subgroups of $`\Pi`$ of index at most $`|G|`$ to get a characteristic finite-index subgroup $`C\subseteq\ker\rho`$. There are finitely many such subgroups by the permutation actions of the finitely generated group $`\Pi`$. The group $`C`$ is nonabelian free, so $`[C,C]`$ is infinite. By the [Birman exact sequence, Farb and Margalit, Theorem 4.6](https://press.princeton.edu/books/hardcover/9780691147949/a-primer-on-mapping-class-groups), point pushing injects this subgroup into the pure mapping class group $`\Gamma`$ of the sphere with the extra puncture. Conjugation acts on pushes through automorphisms of $`\Pi`$, so the image of the characteristic subgroup $`[C,C]`$ is normal. The group $`\Gamma`$ is torsion-free by iterating the same sequence down to the trivial pure group of the three-punctured sphere. It is irreducible since any essential curve has infinite orbit under a twist about an intersecting curve. By [Ivanov's results as stated in Gelander and Glasner, Theorem 5.3 and Lemma 5.4](https://www.ias.edu/sites/default/files/math/csdm/05-06/tgedlander_countable_primitive_groups.pdf#page=19), this infinite normal subgroup contains a pseudo-Anosov $`a`$.

**Choice of direction.** Let $`f\in\Gamma`$ be the old monodromy with $`q`$ stationary. Write $`aA_\pm=\lambda^{\pm1}A_\pm`$ for the multiplier $`\lambda>1`$ and the invariant measured laminations of $`a`$. We use the [standard measured foliation theory](https://press.princeton.edu/books/paperback/9780691147352/thurstons-work-on-surfaces) in lamination coordinates. Each $`A_\pm`$ fills and is uniquely ergodic, so its zero intersection set among nonzero measured laminations is precisely its own ray. Thus

```math
 N(\mu)=i(\mu,A_+)+i(\mu,A_-)
```

is positive off zero and its unit level is compact by projective compactness. If $`f`$ interchanged the two rays, the two scaling factors would multiply to one by invariance of $`i(A_+,A_-)`$. Then $`f^2`$ would preserve $`N`$. Every simple curve of unit weight would have finite orbit, since integral multicurves are locally finite in measured lamination space. A common positive power would fix a pants decomposition and a transverse curve for each cuff. After another power it preserves each side of each cuff, hence is a product of cuff twists by cutting into pairs of pants. Each transverse curve crosses just its own cuff, forcing the corresponding exponent to vanish. Torsion-freeness would give $`f=1`$, impossible for an interchange. Replacing $`a`$ by its inverse if necessary, we have $`f[A_+]\ne[A_-]`$.

**Product check.** For all sufficiently large $`n`$, the product $`a^n f`$ is pseudo-Anosov. Otherwise along an unbounded sequence the Nielsen–Thurston classification gives an invariant measured multicurve $`\mu_n`$ with $`N(\mu_n)=1`$. Indeed a reducible class preserves the equal-weight sum of a reducing system and a periodic pure class here is the identity. Take a subsequence converging to $`\mu`$ with $`N(\mu)=1`$. From $`a^n f\mu_n=\mu_n`$,

```math
 i(\mu_n,A_+)=\lambda^{-n}i(f\mu_n,A_+),\qquad
 i(f\mu_n,A_-)=\lambda^{-n}i(\mu_n,A_-).
```

Both left sides tend to zero by continuity and compactness. Hence $`[\mu]=[A_+]`$ and $`f[\mu]=[A_-]`$, a contradiction.

**What the lifts retain.** Run the original braid first, keeping $`q`$ stationary. During a final interval freeze the old strands and perform the push for $`a^n`$ by a loop in $`[C,C]`$, taking the inverse loop if required by the push convention. Forgetting the new strand recovers the old braid up to reparametrization. In every cover induced by a $`G`$-action, each element of $`C`$ lifts to a closed loop from every sheet. Thus every lifted push is a product of commutators in the page punctured at **all old positions**, and has zero integral homology there. For the product covers above, $`\rho`$ factors through filling the old punctures and the cover extends over the old braid exterior. The difference between the new and stationary lifted tracks retracts in that final product interval to this same null-homologous loop. The comparison is made before drilling the new strand. The simultaneous embeddings survive by restriction.
