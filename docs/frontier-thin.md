# Arbitrarily many thin attractors behind a single scalar signal

[Results guide](frontier-hidden.md) · [Smooth construction](frontier-thin-model.md) · [Seven-sheet example](frontier-plykin.md) · [Finite checks](../research/frontier/thin.py)

One can prescribe both the fractal dimension and the entropy of an arbitrarily large family of topologically different hyperbolic attractors in ordinary space. A short scalar record recovers all three local directions. Even the whole past and future together with all periodic return data can leave every member of the family possible.

## Theorem

Fix a prime $`p`$, an integer $`k\ge2`$, a real $`2\lt d\lt 3`$ and $`h>0`$. One smooth autonomous vector field on $`\mathbb R^3`$ has $`p`$ pairwise nonhomeomorphic, compact connected nonsingular hyperbolic attractors, in disjoint balls. A single smooth real function on three-space has the following properties on these attractors.

- Each flow is topologically mixing, with topological entropy $`h`$ per time unit and a mixing full-support physical probability. Each attractor has topological dimension two, empty interior, and Hausdorff and box dimensions $`d`$.
- Five equally spaced scalar readings recover a common observed state. In neighborhoods the measurement map has rank three. Each observed state on the attractor has exactly $`D=p^{k(k+3)/2-1}`$ lifts per system. All possible complete signals, their stationary law under the stated probabilities, and the least periods, multiplicities and smooth return germs over each periodic signal agree.
- Among stationary couplings of two different systems over equal signals with the stated first marginal, the best probability of predicting the second state given the entire first trajectory is $`1/p`$. The smallest residual conditional entropy of the second trajectory is $`\log_2 p`$ bits.
- Follow the same dense observed trajectory to several near returns. Transport all its lifts, then match the small remaining gaps by proximity. At every sufficiently fine positive tolerance, fewer than $`k`$ return permutations always match by one relabeling. Exactly $`k`$ well-chosen returns can distinguish a given pair. For $`p>2`$ the least number identifying all types with a single list is $`k+1`$.

Thus one can select $`N`$ types and hide at least $`m`$ bits by taking $`p\ge\max(N,2^m)`$. The geometry, sensor and time step may depend on the family. The near-return test requires access to the multiple lifts in the candidate models. It is additional information beyond the scalar time series. For paths strictly on the observed invariant set, without even a small closing gap, [all joint loop tests must agree](frontier-three-limit.md).

The new difficulty compared with [attracting solids](frontier-many.md) is that making a smooth thin hyperbolic attractor can require drilling extra periodic orbits through the domain. This changes its homology. We drill the singular orbits first. We then choose regular periodic orbits whose lifts write an identifiable sequence of ranks into the remaining manifold. The test only uses the abstract topology of the attractor.

## 1. Start with one surface return map

Use the [finite actions](frontier-five.md#step-1-a-finite-experiment-over-a-prime-field). In brief, $`V=\mathbb F_p^k`$, $`U`$ is the upper triangular matrix space, and the group $`G`$ and sheet sets are

```math
 \begin{aligned}
 G&=V\times V\times\{B\in U:\mathrm{tr}(B)=0\},\\
 (v,w,B)(a,b,A)&=(v+a,w+b+Ba,B+A),\\
 \Omega_s&=\{(C,u)\in U\times V:\mathrm{tr}(C)=s\},\\
 (v,w,B)(C,u)&=(C+B,u+w-(C+B)v).
 \end{aligned}
```

Write $`T_t=t e_1 e_1^\top`$ and $`H_t=\{(v,T_tv,0):v\in V\}`$. Then $`\Omega_s\simeq G/H_s`$. We use the group both for transporting sheets and for writing homology classes over the same prime field.

Take a disk with $`2k+k(k+1)/2-1`$ holes and map its free generators onto generators of $`G`$. Cross with a circle, assigning trivial transport to the clock. In the page covers of degrees $`D`$ given by $`\Omega_s`$, apply the [simultaneous drilling lemma](frontier-drill.md). Reserve a free disk and drill $`p`$ stationary **anchor** strands there, one per index $`t`$. Add the auxiliary strand of the [point-pushing lemma](frontier-drill.md#one-more-strand-makes-the-monodromy-pseudo-anosov) so the monodromy is pseudo-Anosov. No condition on the homology of this last motion is needed here.

Take the affine pseudo-Anosov representative on the marked sphere, of expansion factor $`\lambda>1`$. Delete all its previously unmarked singular orbits as well. This gives an open mapping torus $`Y`$, a regular $`G`$-cover $`Y_*`$, and intermediate covers $`Y_s=H_s\backslash Y_*`$. All page covers stay connected. Indeed filling the extra punctures gives the original surjection on the page group. The coverings are transported by the isotopies of the return map and then restricted to the drilled open sets.

Each $`Y_s`$ is a link complement in $`S^3`$. In the [surgery description](frontier-links.md#from-compact-domains-to-links) each extra deleted orbit is simply another link component. In particular every anchor has $`D`$ separate lifts, with the original meridian slopes since none of them was used in the surgery. Their meridians $`b_{t,i}`$, $`i\in\Omega_s`$, form part of a basis of $`H_1(Y_s;\mathbb F_p)`$. Here and below a link complement has its meridian basis by Alexander duality, with the coordinate for a component given by the linking number with that oriented component. Orient the links and intermediate three-spaces consistently with the covering on the unfilled exteriors.

## 2. Choosing primitive orbits in a prescribed finite class

The following fact applies again after drilling any finite number of regular periodic orbits of this return. The open page is the marked sphere with all singularities deleted. For related distribution results see [McMullen, *Knots which behave like the prime numbers*, Theorem 1.4](https://people.math.harvard.edu/~ctm/papers/home/text/papers/cheb/cheb.pdf). His theorem treats topologically mixing pseudo-Anosov flows. The unit clock used at this stage has a circle factor. The direct rectangle proof below gives the existence result needed in this setting.

**Lemma.** Given a connected finite regular covering of the open mapping torus and any element $`g`$ of its deck group, there are arbitrarily long primitive closed suspension orbits with a lift running from $`z`$ to $`gz`$ for a suitable starting point $`z`$. They may be required to meet any given open rectangle of regular points on the page.

**Proof.** Lift the clock return to the inverse image of the page. It commutes with the deck transformations. Call the lifted return $`T`$. It permutes the connected components of the page preimage in one cycle since the mapping torus cover is connected. If that cycle has length $`a`$, then $`T^a`$ on any one component is mixing for normalized flat area.

Here are details on the mixing assertion, including one-prong punctures. All pages carry the pulled-back singular flat structure. On the original punctured sphere take also the characteristic cover from homology modulo three. Each peripheral loop has order three there. Intersect its subgroup with the subgroup defining the component, choosing base paths for the lifted power. The power lifts further since the additional subgroup is characteristic. On filling points, every old mark lifts with local degree a multiple of three. All cone angles are now at least $`3\pi`$, so the affine lift is a pseudo-Anosov homeomorphism of a closed surface of genus greater than one. [Gerber and Katok, Section 2.3, pp. 176–177](https://www.numdam.org/item/10.24033/asens.1424.pdf#page=5) give mixing of flat area and entropy equal to the logarithm of the expansion factor. Projecting gives mixing on the component. The same argument for the original page gives topological entropy $`\log\lambda`$ on the filled sphere, since a finite-to-one factor with uniformly bounded fibers preserves topological entropy by the [block cover argument](frontier-plykin.md#dense-periodic-points-and-transitivity).

In the chosen page component choose a small closed flat square $`R=[-r,r]^2`$ whose concentric threefold enlargement lies in a single regular chart and projects injectively downstairs. Let $`R'`$ be the concentric square of half the side. There is a residue class of $`n`$ modulo $`a`$ for which $`T^n`$ sends this component to its $`g`$-translate. For large such $`n`$, the area of

```math
 \{x\in R':g^{-1}T^n x\in R'\}
```

is bounded below by a positive constant, by mixing of $`T^a`$. The map $`g^{-1}T^n`$ in the two charts is affine with stable and unstable slopes of moduli $`\lambda^{-n}`$ and $`\lambda^n`$.

For each of those points continue its affine branch inside $`R`$ for as long as the image stays in $`R`$. More precisely the intersection of $`R`$ with the affine inverse of $`R`$ is a full stable strip of area $`4r^2\lambda^{-n}`$ for large $`n`$. The two half-size margins ensure the stable coordinate maps strictly inside and the inverse unstable coordinate does likewise. The formula holds on the strip by following straight segments from the starting point. Neither the segment nor its predicted image meets a puncture, so local affine continuation cannot end early. Each strip has a unique fixed point in its interior by the two coordinate contractions, one taken in reverse. Overlapping interiors have the same formula and hence the same strip. This gives at least $`c\lambda^n`$ different points with $`T^n z=gz`$ for a constant $`c>0`$.

For comparison there are at most $`C\lambda^j`$ points fixed by the original $`j`$th iterate in the projected square. Two such points with unstable coordinates less than $`r\lambda^{-j}`$ apart lie on the same affine branch of the return into the enlarged chart. Indeed the segment between them has predicted image displacement at most $`2r\lambda^{-j}`$ in the stable coordinate and less than $`r`$ in the unstable one, starting inside the original square. Thus the image stays in the enlarged chart and the same continuation applies. The affine equation has only one fixed point. The separation in unstable coordinates proves the claimed bound. The sum over proper divisors $`j`$ of $`n`$ is $`O(\lambda^{n/2})`$. The square projects injectively, hence some projected orbits have least period $`n`$, as claimed.

## 3. Recording a matrix in the link

A **packet** will mean the $`D`$ separate lifts in an intermediate space of one extra primitive orbit with trivial $`G`$-transport. Add packets one at a time. At each step still write $`Y_*`$ for the current regular exterior and let $`b_t`$ be a meridian of one chosen lift of anchor $`t`$ there. For a packet of type $`t`$ prescribe the following class on this regular cover,

```math
 \alpha_t=\sum_{a\in H_t} a_* b_t
 \quad\text{in }H_1(Y_*;\mathbb F_p).
```

It can always be realized. The subgroup of $`\pi_1(Y_*)`$ killed by passage to first homology modulo $`p`$ is characteristic and finite index. It is normal in the base group, since $`Y_*`$ is regular. Use the lemma on this further finite regular cover with the deck element representing $`\alpha_t`$ in the kernel of projection to $`G`$. A choice of the inverse element accommodates the convention for deck transformations. The selected primitive orbit has trivial $`G`$-transport and one of its regular lifts has class $`\alpha_t`$. Indeed the endpoints on the further cover give precisely the homology displacement of that closed regular lift, independent of the path used to base it in $`Y_*`$.

Use the translates of the chosen anchor lift and of the chosen regular orbit lift to index their projections to $`Y_s`$. A translate by $`m\in G`$ has label $`m^{-1}H_s`$. Thus in the exterior before adding the packet the class on label $`i`$ is

```math
 v_{ti}=\sum_{a\in H_t} b_{t,a i}.
```

In fact $`(ma)^{-1}H_s=a^{-1}i`$ and inversion permutes $`H_t`$. This works on every intermediate cover at once.

Drill this orbit. Its new boundary tori have independent meridians $`u_i`$. The image of the homology of torus $`i`$ is spanned by $`u_i`$ and a parallel copy of its longitude. In the final meridian basis this longitude has vector $`v_{ti}`$ plus a combination of meridians in its own packet. Indeed the prescribed class gives every coefficient on earlier components. Every later orbit was chosen with zero linking modulo $`p`$ against this packet, so by symmetry of linking the reverse coefficients also vanish. The parallel copy can be chosen in the final tube neighborhood. No control of the linking numbers inside one packet is necessary.

Consequently the sum of the boundary images for this packet is the direct sum of its $`D`$ meridian space and

```math
 L_t=\mathrm{span}_{\mathbb F_p}\{v_{ti}: i\in\Omega_s\}.
```

These horizontal subspaces lie in disjoint anchor blocks for different $`t`$. Each packet of a given type has the **same** horizontal space.

## 4. Reading the ranks after forgetting all labels

Let $`B`$ bound the number of boundary tori in any intermediate space before any packets. For instance use $`D`$ times the number of ends of the initial $`Y`$, including its deleted singularities. For $`t=p-1,p-2,\ldots,0`$ choose recursively

```math
 R_t=B+D+1+D\sum_{j>t} R_j .
```

Add $`R_t`$ packets of type $`t`$. This is finite. The size of this topological construction is deliberately unrestricted.

On the final open exterior $`X_s`$ denote by $`W_T`$ the image of the first homology of a sufficiently deep torus end collar in $`H_1(X_s;\mathbb F_p)`$. A homeomorphism permutes these images with multiplicity, since nested tails of a given collar have identical images and their images under the homeomorphism are cofinal in the target end.

For a positive integer $`R`$ let $`E_R`$ consist of zero and all vectors expressible in **each** of $`R`$ pairwise disjoint nonempty subfamilies of ends. To be expressible in a subfamily means belonging to the sum of its $`W_T`$. This definition involves no labels or meridian slopes. At the specified thresholds it gives subspaces,

```math
 E_{R_t}=L_0\oplus\cdots\oplus L_t .
```

For the forward inclusion discard all subfamilies touching an old torus or a packet of type $`j>t`$. At most $`B+D\sum_{j>t}R_j`$ subfamilies are removed. More than $`D`$ remain. For any one packet at least one remaining subfamily misses it completely, since it has only $`D`$ tori. The vector therefore has no coordinate in that packet's meridian space. This holds for every packet. The only other possible contributions to any remaining representation are in the indicated anchor blocks, specifically their spaces $`L_j`$. Conversely, for each of $`R_t`$ representations take a fresh whole packet of each type $`j\le t`$. Each type has enough copies, and the formula for a packet proves the reverse inclusion.

Take successive dimension increments, starting with zero before the first term. In type $`s`$ the increment for test $`t`$ is the rank over $`\mathbb F_p`$ of the operator $`\sum_{a\in H_t}a`$ on the sheet module. On a block with fixed $`C`$, it sends the label $`u`$ to a formal sum over $`u+(T_t-C)v`$ for $`v\in V`$. If $`T_t-C`$ is singular, each term repeats a multiple of $`p`$ times, giving zero. If it is invertible, each column is the same nonzero sum of all labels, giving rank one. Thus

```math
 \dim L_t
 =p^{k(k-1)/2}
 \begin{cases}
 ((p-1)^k+(p-1)(-1)^k)/p & s=t,\\
 ((p-1)^k-(-1)^k)/p & s\ne t.
 \end{cases}
```

Indeed an invertible upper triangular matrix has arbitrary entries above the diagonal and nonzero diagonal entries summing for $`T_t-C`$ to $`t-s`$. For a direct count, the numbers of ordered lists of $`j`$ nonzero entries summing to zero or to a particular nonzero value start at $`(1,0)`$ for $`j=0`$. Appending an entry sends $`(a,b)`$ to $`((p-1)b,a+(p-2)b)`$, yielding the formula. Its two values differ by $`(-1)^k p^{k(k-1)/2}`$. This separates all $`p`$ exteriors even after forgetting the projection. For instance $`p=3,k=2`$ gives the three profiles $`(6,3,3),(3,6,3),(3,3,6)`$.

The open exteriors still have pseudo-Anosov monodromy. Every additional puncture marked a regular periodic point, so the same affine representative works, with two prongs there. By [hyperbolization for surface bundles](frontier-links.md#from-compact-domains-to-links), each exterior is a complete finite-volume hyperbolic three-manifold with its lifted metric. By [Mostow–Prasad–Marden rigidity](https://www.mat.univie.ac.at/~maschenbrenner/pdf/3-manifold-groups.pdf#page=11) their fundamental groups are pairwise nonisomorphic.

## 5. From the exteriors to the compact attracting sets

Apply the [smooth realization and dimension proof](frontier-thin-model.md) to the final sphere with **all** the indicated punctures and to the connected lifted pages, including the regular page. The resulting suspended attractors are compactly contained in the corresponding open mapping tori. The latter have the homeomorphism types of the exteriors just distinguished. Each intermediate flow embeds near its attractor in three-space and attracts a compact neighborhood $`W_s`$ whose interior has this same homotopy type.

An abstract homeomorphism of two compact attractors would force an isomorphism of the two neighborhood groups. Here are details without any assumption that the homeomorphism respects leaves. The neighborhoods $`W_{s,n}=\Phi_n(W_s)`$ are cofinal by uniform attraction, and all their inclusions for increasing $`n`$ are homotopy equivalences. The inverse up to homotopy is forward flow by the corresponding time difference, using forward invariance throughout.

Extend a proposed homeomorphism and its inverse to continuous maps of ambient three-spaces by extending their three coordinates. Each maps sufficiently deep neighborhoods into any prescribed target neighborhood by compactness. They therefore induce homomorphisms of the initial neighborhood groups, using the inclusion isomorphisms to identify all levels. One may base the groups at the corresponding attractor points. The homomorphisms do not depend on how deep one goes, by commutation with inclusions. Each composition agrees with the identity on the attractor. On a sufficiently deep neighborhood its straight-line homotopy to the inclusion lies in the initial neighborhood by compactness and fixes the base point. Thus the induced homomorphisms are inverse, which is impossible by Step 4. The distinction belongs to the compact sets themselves.

## 6. Information and the exact near-return test

Use the common sensor and the time change of the [smooth construction](frontier-thin-model.md#the-clock-and-the-sensor). Place the intermediate models in disjoint balls, extending the local fields and the pulled-back sensor by smooth cutoffs equal to one on the trapping neighborhoods. Their sums give one complete autonomous field and one globally smooth function. The claims concern the indicated attractors. The field may have other invariant sets away from those balls.

The regular attractor carries a mixing physical probability of full support invariant under the deck group, and projections give the stated probabilities. A primitive periodic signal of period $`T`$ determines a primitive orbit downstairs by the five-sample embedding. Its permutation has the same cycle type on every $`\Omega_s`$ by the [single-element relabeling](frontier-five.md#step-1-a-finite-experiment-over-a-prime-field). Each length-$`j`$ cycle contributes one primitive orbit of period $`jT`$ with smooth return germ pulled back in a covering chart. Every nonperiodic signal likewise has all its lifts. This proves equality of the stated records.

For a stationary coupling over equal signals with specified first marginal of type $`s`$, lift the first state uniformly to the regular attractor and record the second state by a label in $`\Omega_t`$. Time acts on the regular state alone. Its marginal is the regular ergodic measure by deck invariance. Conditioning on any positive-mass label thus gives that same measure, as in the [stationary prediction proof](frontier-five.md#step-4-exact-information-loss). The label distribution must be $`H_s`$-invariant, and every such distribution works. Its smallest possible supporting orbit for $`t\ne s`$ has $`p`$ elements, since orbit sizes are $`p^{\mathrm{rank}(T_s-C)}`$ and $`C=T_t`$ attains the minimum. The uniform distribution on such an orbit proves both sharp bounds. The information cost is for the entire trajectory, with zero rate per unit time.

### What can be learned along one dense trajectory

Use the Euclidean metric on delay vectors in the observed compact set. For two sufficiently close vectors their fibers in any of the models have a canonical bijection obtained by matching nearby points in the model. Indeed distinct points of one fiber are uniformly separated by compactness and local injectivity. Uniformly small changes of readings admit continuous local lifts in evenly covered neighborhoods, so the nearest point in the new fiber is unique, with the inverse given by the reverse match. The same statements hold on the regular cover with any fixed compatible metric. These identifications commute with deck transformations and with the projections by continuity and uniqueness. Use a single small tolerance valid on the finite collection.

Start at a point $`y`$ on a dense forward observed trajectory. At a positive time when the observed state is within tolerance of $`y`$, transport the whole fiber by the flow and apply this proximity bijection back to the original fiber. On the regular cover the result is a permutation commuting with the deck action, thus right multiplication by a group element in a chosen frame. The intermediate permutations are the corresponding sheet actions, up to the inverse convention.

Every group element occurs, even at arbitrarily late returns. Pick a regular lift $`z`$ of $`y`$. The union over deck translates of the closure of its forward orbit is the whole regular attractor since it projects onto the whole observed attractor. One of these closed forward-invariant sets contains a point with dense forward orbit by transitivity. Therefore it is the entire attractor, and so is each translate. Every forward tail is still dense since the flow is invertible. In particular the lifted orbit comes arbitrarily close to each $`gz`$. At those times the proximity matching returns it to $`gz`$ exactly. The finite [pair and family thresholds](frontier-five.md#why-identifying-the-whole-family-takes-one-more-probe) now give the theorem. This does not require the closing jump itself to be an actual path in the observed set.

## Checks and scope

Run `python research/frontier/thin.py`. The checker verifies the ranks by finite-field elimination and triangular counts, and tests the disjoint-representation argument with uncontrolled internal linking terms in a small model. The realization, choice of primitive orbits and topological distinction are proofs, independent of a numerical search. The structure of derived surface attractors has substantial precedents, including [Barge and Martensen](https://arxiv.org/abs/1002.1485). The construction here uses regular orbit drilling after all singularities have been marked and a rank test with characteristic equal to the sheet prime. No assertion of historical priority is intended.
