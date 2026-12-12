# Four-component hyperbolic links distinguishable by triple covers

[Main results](frontier-hidden.md) · [Three-component fillings](frontier-few-links.md) · [Scattering](frontier-scattering.md) · [Seven-sheet geometry](frontier-plykin.md) · [Exact calculation](../research/frontier/four_links.py)

Two hyperbolic link complements have the same primitive complex lengths, even matched over a common base, and the same number of connected double covers. But one has **124 connected triple covers** and the other has **116**. These counts forget all choices of peripheral slopes. The links have four components each. A version of the construction also gives two nonhomeomorphic hyperbolic attractors of smooth flows in three-space.

## Theorem

Write $`P,L`$ for the point and line actions of the seven-point projective plane. The construction below gives connected seven-sheeted manifolds $`X_P,X_L`$ covering a common two-cusped hyperbolic three-manifold $`X`$ of finite volume.

- Each total space is the complement of a four-component link in the three-sphere, with one component a braid axis. The other three components form the closure of a braid on fifteen strands.
- Over each end of $`X`$ the cusp neighborhoods agree as Riemannian covers. The volumes, primitive real and complex lengths with multiplicities and the unitary equivalence classes of the Hodge Laplacians agree. See also the [separate comparison of scattering data](frontier-scattering.md).
- The integral maps on first homology from the peripheral tori agree in matched bases, including the pairwise linking numbers. At zero energy the one-form scattering matrices agree under the same cuspwise isometries.
- The fundamental groups have different numbers of homomorphisms to $`S_3`$, namely 630 and 582. Even their profinite completions are nonisomorphic as topological groups. In particular the complements are nonhomeomorphic.
- All these conclusions persist when the braid is replaced by its $`17^j`$th power for any integer $`j\ge0`$, with the corresponding lifts. Volumes grow by the factor $`17^j`$.

The proof also gives an intrinsic distinction for the thin attracting sets by counting cohomology classes on their double covers. A complement and its attracting set are different objects. The complete hyperbolic metric concerns the open three-manifold. The hyperbolic dynamics concern a compact subset of a smooth suspension.

## One braid and three permutations

Use a disk with three punctures and a base point on the outer circle. Take standard meridians $`x_1,x_2,x_3`$ freely generating its fundamental group, with peripheral product $`x_1x_2x_3`$. The braid is

```math
 w=\sigma_1\sigma_2^6\sigma_1\sigma_2\sigma_1^3\sigma_2^2\sigma_1^2 .
```

The digits in `1222222121112211` stand for the two generators. Products of maps act by the rightmost map first. The [Artin action](https://dehornoy.lmno.cnrs.fr/Talks/Dzd.pdf#page=187) used here sends the adjacent pair of generators at $`i,i+1`$ to $`(x_i x_{i+1}x_i^{-1},x_i)`$ and fixes the others. To compute the images under a product, start with the three generators. Read digits **from the left**, replacing the corresponding current entries $`(a,b)`$ by $`(aba^{-1},a)`$. This appends a factor on the right of the automorphism already computed. Write $`\phi`$ for the result. The freely reduced image lengths are 55, 25 and 35.

Use the punctured interior as the page and the mapping torus as $`X`$. With the stable letter chosen to give the indicated conjugation convention, its group has presentation

```math
 \Pi=\langle x_1,x_2,x_3,t\ \mid\
      t x_i t^{-1}=\phi(x_i),\quad 1\le i\le3\rangle .
```

Removing the outer boundary collar does not affect the presentation. Set $`G=\mathrm{GL}(3,2)`$, index nonzero vectors by $`x_1+2x_2+4x_3`$ for their binary coordinates, and assign $`x_1,x_2,x_3,t`$ the permutations $`A,B,C,I`$, respectively. Here $`I`$ is the identity.

| Image of the meridian | 1 | 2 | 3 | 4 | 5 | 6 | 7 |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| A | 6 | 5 | 3 | 4 | 2 | 1 | 7 |
| B | 2 | 1 | 3 | 7 | 5 | 6 | 4 |
| C | 7 | 2 | 5 | 4 | 3 | 6 | 1 |

These are linear involutions. Closing under multiplication gives all $`(8-1)(8-2)(8-4)=168`$ invertible matrices. The three substitutions evaluated on this tuple return exactly $`A,B,C`$, so the assignment defines an epimorphism $`\rho:\Pi\to G`$. Its restriction to the page is already onto. Take the coverings induced by the nonzero columns and by the nonzero covectors under $`g\mapsto g^{-\mathsf T}`$. A covector represents the projective line given by its kernel. All these assertions can be checked by the [finite calculation](../research/frontier/four_links.py).

## Why there are four components

The page covers are connected by transitivity. On points and lines alike each inner peripheral element has cycle lengths $`1,1,1,2,2`$ and $`D=(ABC)^{-1}`$ is a seven-cycle. There are sixteen page ends. The Euler characteristic upstairs is $`7(2-4)=-14`$. Hence both covering pages have genus zero, with fifteen punctures inside one outer circle. Because $`t`$ maps to the identity, the lift of the return with this marking fixes the entire fiber above the outer base point. A representative equal to the identity on the outer collar lifts to the identity there. It also lifts to the regular page, commuting with the deck transformations.

The three inner punctures are permuted cyclically. The return takes meridian $`i`$ to a conjugate

```math
 \phi(x_i)=h_i x_{r(i)}h_i^{-1},\qquad
 (r(1),r(2),r(3))=(3,1,2).
```

Read $`h_i`$ from the first half of each reduced word, excluding its middle letter. In three returns the first meridian comes back conjugated by $`\phi^2(h_1)\phi(h_3)h_2`$. The image $`U=\rho(h_1)\rho(h_3)\rho(h_2)`$ sends the labels to

```math
 (2,6,4,3,1,5,7),\qquad U^2=A .
```

Indeed $`\rho\phi=\rho`$ on the page group. Any change in the conjugator by a meridian power leaves the peripheral image unchanged. To see the connection with the torus, follow an access path to the first puncture through three returns and bring it back along the original access path. This gives a longitudinal transport up to a power of the meridian. Equivalently, if $`h=\phi^2(h_1)\phi(h_3)h_2`$, the element $`h^{-1}t^3`$ commutes with $`x_1`$ and has the required clock degree. A peripheral element of this degree differs from it by a page element centralizing $`x_1`$, necessarily a power of $`x_1`$ in the free group.

Thus the inner cusp has image $`\langle A,U\rangle=\langle U\rangle`$, with orbit sizes $`1,2,4`$ in both actions. It lifts to three cusps. The outer cusp has image $`\langle D\rangle`$ and lifts to one cusp. Matching a generator in each cyclic image matches every peripheral permutation for that cusp. This proves isomorphism as covers on each cusp neighborhood. The three inner orbits of page punctures have sizes $`3,6,6`$, since $`U`$ acts on the five cycles of $`A`$ with orbit sizes $`1,2,2`$.

Fill the inner page punctures by points. The resulting disk map fixes its boundary and is isotopic to the identity relative to it by the Alexander trick. The suspension of the filled disk is therefore a solid torus, and the traces of the marked points under the isotopy give the closed braid in it. Put this solid torus in $`S^3`$ as the exterior of an unknot. Omitting its boundary amounts to deleting the axis, the core of the complementary solid torus, up to extending a collar. This proves the claimed link realization. For the base the same argument gives the axis and one closed three-strand braid. All these are tame links, since disk motions of a finite set can be represented by smooth braids.

## Hyperbolic geometry

The two standard half twists act on the branched double-cover torus by the matrices

```math
 R=\begin{pmatrix}1&1\\0&1\end{pmatrix},\qquad
 S=\begin{pmatrix}1&0\\-1&1\end{pmatrix},\qquad
 RS^6RSR^3S^2R^2=\begin{pmatrix}13&19\\15&22\end{pmatrix}=M .
```

Here the outer end is treated as a fourth marked point. This is the [three-strand Burau representation at minus one](https://academic.oup.com/imrn/article/2024/10/8618/7525791). Geometrically, a half twist about an arc lifts to a twist about its double lift, and the two lifted circles cross once. Reversing both handedness conventions conjugates the matrices by a reflection. For an explicit pillowcase model use the quotient by negation of the torus with its four half-lattice points marked. Put the outer mark at the origin and use the horizontal and vertical arcs along the opposite half-period lines. A shear $`(x,y)\mapsto(x+u(y),y)`$ with $`u`$ odd, $`u(y+1)=u(y)+1`$ and its transition near $`y=1/2`$ descends to the first half twist. Its square is a full twist downstairs, since the total two turns lift the two parallel twists. Interpolate $`u(y)`$ to $`y`$, preserving the permutation of the marks. The vertical counterpart gives $`S`$.

The trace is 35, so the four-punctured sphere map is pseudo-Anosov with stretch factor

```math
 \lambda=(35+\sqrt{1221})/2.
```

See [Dunfield and Tiozzo, Proposition 2.14](https://people.math.harvard.edu/~ctm/home/text/others/dunfield/braids_roots/braids_roots.pdf#page=14). By [Thurston's theorem for surface bundles](https://people.math.harvard.edu/~ctm/papers/home/text/papers/renorm/book.pdf#page=50), $`X`$ carries a complete finite-volume hyperbolic metric. Both covers use its pullback. Each has seven times the base volume.

For any $`g\in G`$ the ranks of $`g-I`$ and $`g^{-\mathsf T}-I`$ coincide. Thus the fixed counts agree on all powers, and subtracting shorter cycles gives identical cycle lengths. In particular over **each** primitive oriented closed base geodesic of complex length $`\ell+i\theta`$ a cycle of length $`a`$ gives one primitive geodesic of complex length $`a\ell+ia\theta`$ modulo $`2\pi i`$. Every primitive orbit upstairs occurs in this way.

The real point-line incidence matrix is equivariant, with Gram matrix $`2I+J`$, where $`J`$ is the all-ones matrix. Indeed a point lies on three lines and two points share a unique line. Multiplying the incidence map on the right by $`(2I+J)^{-1/2}`$ gives an orthogonal intertwiner. Applied in local covering charts it commutes with differentiation and the metric operations on forms. The [complete-manifold argument](frontier-links.md#the-operators-on-a-noncompact-manifold) gives unitary equivalence, including the continuous spectral part. The [scattering calculation](frontier-scattering.md) describes the induced change of basis at the cusps.

## Identical peripheral homology and threshold scattering

The following calculation shows how much information can still agree before comparing finite covers. Put $`d=x_1x_2x_3`$, $`x=x_1`$ and

```math
 \beta=h^{-1}t^3=h_2^{-1}t h_3^{-1}t h_1^{-1}t .
```

On the outer torus use the basis $`(t,d)`$ downstairs. Choose the usual untwisted embedding of the solid torus, so the clock loop bounds a meridional disk of the complementary solid torus. On the inner torus use $`(x,\beta)`$. The row labels below are the degrees of the corresponding cusp covers. Each displayed pair consists of a link meridian $`m_j`$ and a parallel curve $`l_j`$ running once along that component, with framing left unspecified.

| Degree | $`m_j`$ | $`l_j`$ | Starting point label | Starting line label |
| ---: | --- | --- | ---: | ---: |
| 7 | $`t`$ | $`d^7`$ | 1 | 1 |
| 4 | $`x^2`$ | $`\beta^2 x`$ | 1 | 1 |
| 2 | $`x`$ | $`\beta^2`$ | 3 | 5 |
| 1 | $`x`$ | $`\beta`$ | 7 | 3 |

The labels choose one lift where both words close. Indeed $`\rho(\beta)=U^{-1}`$ and $`\rho(x)=U^2`$ on the inner cusp. The determinant of the pair in each base lattice has absolute value equal to the cusp degree, so it is a basis upstairs. The inner meridians are the least positive powers of the page meridian closing on their respective sheets. They bound the disks added when the page marks are filled.

In order $`7,4,2,1`$ the meridians give an integral basis by Alexander duality. In **both** exteriors the coefficients $`[l_i]=\sum_j N_{ij}[m_j]`$ are

```math
 (N_{ij})=
 \begin{pmatrix}
 0&6&6&3\\
 6&-15&-12&-9\\
 6&-12&-25&-3\\
 3&-9&-3&-5
 \end{pmatrix}.
```

To verify it, use the [lifted paths](#reproducing-the-ranks) below and record signed traversal counts of the 28 oriented edges for each of the eight words at its specified label. The 21 relation rows have rank 18 over the rationals. Adjoining the four meridian rows gives rank 22. Adjoining instead any row for $`l_i`$ minus the indicated combination of meridian rows leaves rank 18, as checked by `peripheral_homology` in the [verifier](../research/frontier/four_links.py). All these paths are cycles. Rational equality modulo the relations implies integral equality since first homology here is torsion-free. Orient the components along the parallel curves, using the common ambient orientation making their displayed meridians positive. The convention is consistent since the ordered pairs have the same boundary orientation on all tori. Indeed the outer and inner page boundaries have opposite orientations and their displayed bases exchange the order of clock and page. The off-diagonal entries are then the pairwise linking numbers.

Matching the tori over the base identifies the indicated pairs, since each pair is written in the same base words. Consequently the image of the restriction of first cohomology to the union of cusp tori agrees by duality. In flat harmonic coordinates the matching is an isometry. By the [one-form threshold identity](frontier-scattering-forms.md#reading-the-topology-from-the-matrix), reflection in that image gives the scattering matrix at zero energy. It follows that **cuspwise** identification works at this threshold. The general transplantation for other frequencies can mix different cusps.

For the [powers](#infinitely-many-pairs) the same comparison follows by projection to the starting pair. Each cusp has a single preimage because its clock degrees generate either $`\mathbb Z`$, $`3\mathbb Z`$ or $`6\mathbb Z`$, all surjective modulo $`17^j`$. Each peripheral lattice restricts to the sublattice of clock degrees divisible by $`17^j`$. On meridians the projection multiplies $`m_7`$ by $`17^j`$ and carries the three inner meridians to themselves. Thus its first homology map is injective with the same image on both sides. All peripheral maps still agree integrally in these bases.

Separately, for the [three-component fillings](frontier-few-links.md) of the original pair, the relation $`[m_7]+q[l_7]=0`$ replaces the first basis element by the same combination of the other three on both sides. This is the entire change in first homology by Mayer–Vietoris, since a complementary slope accounts for the generator of the attached solid torus. The peripheral maps on the remaining cusps still agree under their common covering identification. With the new lifted hyperbolic metrics this gives the same cuspwise one-form comparison at zero.

## A topological distinction from all double covers

Let $`Y`$ be either total space. By Alexander duality its first integral homology is free of rank four. Hence there are exactly $`2^4-1=15`$ nonzero homomorphisms $`\chi:\pi_1Y\to\mathbb F_2`$. They classify the connected double covers $`Y_\chi`$ up to isomorphism over $`Y`$. Put $`b_\chi(K)=\dim H^1(Y_\chi;K)`$. The entries below count characters, with no marking of $`Y`$ required.

| Action | Field | Dimension 4 | 5 | 6 | 7 | 8 |
| --- | --- | ---: | ---: | ---: | ---: | ---: |
| Points | Rationals | 9 | 0 | 6 | 0 | 0 |
| Lines | Rationals | 9 | 0 | 6 | 0 | 0 |
| Points | $`\mathbb F_5`$ | 6 | 3 | 6 | 0 | 0 |
| Lines | $`\mathbb F_5`$ | 9 | 0 | 6 | 0 | 0 |
| Points | $`\mathbb F_3`$ | 6 | 2 | 4 | 2 | 1 |
| Lines | $`\mathbb F_3`$ | 5 | 3 | 5 | 1 | 1 |

In particular a connected double cover with $`b_\chi(\mathbb F_5)=5`$ exists only on the point side. A homeomorphism would give a bijection of connected double covers preserving these dimensions.

### Reproducing the ranks

Only the fundamental group matters for the first homology of any cover. Use the presentation complex of $`\Pi`$ and its seven-sheeted lift. The following instructions specify the entire matrices in the [exact verifier](../research/frontier/four_links.py).

1. Use seven vertices and 28 oriented edges. Number the edge for generator $`j=1,2,3,4`$ from vertex $`v=1,\ldots,7`$ by $`7(j-1)+v`$. Traverse each word from the left. A positive letter uses the inverse of its image permutation on the current label, making this a right action. A negative letter traverses the positive edge backwards. The three relation words $`t x_i t^{-1}\phi(x_i)^{-1}`$ from each starting vertex give 21 closed paths.
2. Choose a spanning tree by scanning edges in increasing order and keeping each edge joining two previously distinct components. Assign a bit to each edge, zero on the six tree edges, with sum zero around every relation path. These are precisely the characters. Relabeling the two layers over vertices can make the bits zero on the tree, uniquely up to a global exchange. Row reduction over two elements with leftmost pivots leaves four free bits. Their one-based edge numbers are $`18,20,21,28`$ on points and $`15,19,21,28`$ on lines. Take all fifteen nonzero choices.
3. Lift the 21 paths from both layers. An edge changes the layer by its bit. In a row for each lifted path record signed traversal counts of the 56 oriented edges, labeling each edge by the layer at its positive tail. For the resulting $`42\times56`$ matrix $`B_\chi`$ the dimension is

```math
 b_\chi(K)=56-14+1-\mathrm{rank}_K B_\chi .
```

This subtracts the rank 13 of the vertex boundary on a connected graph. With the first free edge as low bit, for masks 1 through 15 the ranks over $`\mathbb F_5`$ are

```math
 \begin{aligned}
 P:\;&37,39,39,37,37,38,38,37,37,39,39,37,38,39,39,\\
 L:\;&39,37,39,37,39,37,39,37,39,37,39,37,39,39,39 .
 \end{aligned}
```

A second calculation uses the involution of the double cover. Over each of our three fields the symmetric and antisymmetric parts split. The symmetric cohomology has dimension four in degree one. For the antisymmetric part, use just the paths from layer zero, negating contributions from edges based in layer one and combining the layers into 28 columns. Call the resulting matrix $`B_\chi^-`$. The antisymmetric vertex coboundary has rank seven since the connected double cover has only constant zero-cocycles, all symmetric. Thus $`b_\chi(K)=4+28-7-\mathrm{rank}_K B_\chi^-`$. Both computations agree for each character. The ranks use integer row operations over the rationals and exact prime-field elimination.

## Why degree three is the first different cover count

Write $`S_3`$ as the affine permutations $`x\mapsto sx+u`$ of $`\mathbb F_3`$, with $`s=\pm1`$. For a homomorphism from $`\pi_1Y`$, the sign is a character. There are $`3^4`$ homomorphisms with trivial sign. For a fixed nonzero $`\chi`$, the translation part satisfies

```math
 u(gh)=u(g)+(-1)^{\chi(g)}u(h).
```

These crossed homomorphisms form a vector space of dimension $`b_\chi(\mathbb F_3)-3`$. Indeed the first cohomology with this sign action is the antisymmetric part above, of dimension $`b_\chi(\mathbb F_3)-4`$. Concretely, after contracting the spanning tree, a signed cochain assigns one translation to each remaining edge. Its relation sums vanish exactly when the displayed rule descends to the group. Passing from cocycles to cohomology removes the one-dimensional space of coboundaries $`u(g)=(1-(-1)^{\chi(g)})c`$.

The table gives

```math
 |\mathrm{Hom}(\pi_1Y,S_3)|=3^4+\sum_{\chi\ne0}3^{b_\chi(\mathbb F_3)-3}
 =\begin{cases}630& P,\\582& L.\end{cases}
```

Finite-target homomorphisms correspond to continuous homomorphisms from the profinite completion by its universal property. This proves the claimed profinite distinction. All abelian finite targets give equal counts by the integral homology computation. Thus six, the order of $`S_3`$, is the smallest possible order of a distinguishing finite target for this pair.

Among maps with a given nonzero sign, precisely three fail to be surjective, one for each reflection subgroup. Hence there are 504 and 456 surjections. Connected triple covers correspond to transitive actions on three letters up to conjugacy. Surjective actions contribute $`504/6=84`$ and $`456/6=76`$ since the center of $`S_3`$ is trivial. The other transitive actions have image of order three and contribute $`(3^4-1)/2=40`$ on each side, since conjugation can invert the image. Adding gives **124 and 116**. Degrees one and two gave equal counts.

## Infinitely many pairs

Use the positive powers $`n=17^j`$ for $`j\ge0`$. Taking the $`n`$th iterate of each lifted return gives an $`n`$-fold cyclic cover of the corresponding mapping torus. The numbers of cusps persist since the end orbit lengths divide six. The seven-sheeted actions still come from the full page group, so all geometric comparisons apply again. The covering metrics multiply volume by $`n`$ compared to the starting pair. Different values of $`n`$ therefore give distinct finite-volume hyperbolic manifolds, even topologically by [Mostow–Prasad rigidity](https://www.mat.univie.ac.at/~maschenbrenner/pdf/3-manifold-groups.pdf#page=11).

In fact **every row of the double-cover table persists**, including the rational rows. Let $`F`$ be the free group of rank fifteen on the lifted page and let $`\alpha`$ be its monodromy automorphism. Take the meridians of the fifteen inner ends as basis. On their abelianization $`\alpha`$ is a permutation of order six. Since $`n`$ is odd and coprime to six, a sign character on $`F`$ is $`\alpha^n`$-invariant precisely when it is $`\alpha`$-invariant. Restricting to the cyclic cover therefore gives a bijection on characters, preserving also the sign on the stable letter.

For any of the three fields $`K`$ use the group $`D(K)`$ of affine maps $`x\mapsto sx+u`$ with $`s=\pm1`$ and $`u\in K`$. A homomorphism of the original mapping torus group into this target consists of a page map $`a:F\to D(K)`$ and an image $`b\in D(K)`$ of the stable letter, satisfying $`Ta=C_b a`$. Here $`T`$ is precomposition by $`\alpha`$ and $`C_b`$ is target conjugation by $`b`$. These two operations commute. The restriction sends $`(a,b)`$ to $`(a,b^n)`$. Raising to the power $`n`$ is bijective on this target, multiplying a translation by $`n`$ and fixing each reflection.

Fix the invariant signs on the basis and fix $`b`$. Then $`A=C_b^{-1}T`$ acts on the translation coordinates of $`a`$ by an affine map of $`K^{15}`$, since substitution of words with fixed signs is linear in their translations. Write $`L`$ for its linear part. The relation for the cyclic cover is $`A^n a=a`$. In translation coordinates,

```math
 A^n a-a=(I+L+\cdots+L^{n-1})(Aa-a).
```

The parenthesized matrix is invertible. Otherwise an eigenvalue of $`L`$ would be a nontrivial $`n`$th root of unity, since $`n\ne0`$ in $`K`$. A power of this eigenvalue would then be a primitive seventeenth root. Such a root generates an extension of degree sixteen over each of our fields. Over the rationals use Eisenstein at 17 on $`((1+x)^{17}-1)/x`$. Over the prime fields use that both 3 and 5 have order 16 modulo 17, since their eighth powers are $`-1`$. This contradicts the eigenvalue's degree of at most fifteen.

Thus the two relations are equivalent. Restriction gives a linear bijection on crossed homomorphisms for each fixed sign character, as seen directly on the translation coordinates, including that of the stable letter. For nonzero signs the dimension is $`b_\chi(K)-3`$ by the same sign-cochain argument as above. This proves persistence of the table and hence of the triple-cover counts.

## Two thin attractors distinguished by a double-cover test

The monodromy also has a smooth realization with a compact hyperbolic attracting set in each three-manifold. For each exponent $`n=17^j`$ and each $`2\lt d\lt3`$, this gives a pair of connected, transitive, nonhomeomorphic attractors in $`\mathbb R^3`$ of common Hausdorff dimension $`d`$ and entropy $`n\log\lambda`$ per unit time. Their scalar records agree including marked periods, multiplicities and smooth return germs in common charts. We spell out the changes to the [construction on the four-punctured sphere](frontier-plykin.md).

### Permuting the sources

Work first at $`n=1`$. In the pillowcase description $`M`$ fixes the origin and cycles the three remaining half-lattice points. In each small source chart centered at $`a`$, use the target chart at $`Ma`$ and the same linear eigenbasis everywhere. Apply the [local modification](frontier-plykin.md#making-an-attracting-set-on-the-sphere) with eigenvalues $`\lambda,1/\lambda`$. The estimates there use only the two positive eigenvalues, disjoint supports and identical charts at the four centers. The map is isotopic to the linear one through maps with the same marked permutation. It lifts by transporting the chosen lifts through this isotopy. The deck commutations of the regular lift and all permutations of ends persist.

The four source disks pull back to concentric smaller disks at their predecessor centers. Their compact complement $`K`$ therefore traps. In the compactified page covers the chart maps between successive ends are positive dilations followed by rotations, since the local covering degrees are constant around each orbit of ends. There are finitely many periodic sources. The trapping sets are connected intersections of nested connected pages. The [semiconjugacy argument](frontier-plykin.md#dense-periodic-points-and-transitivity) still applies. In particular a center at reverse time $`j`$ projects forward to $`M^j a`$, and the uniqueness argument uses exactly the fact that an irrational unstable line contains at most one half-lattice point. Rational points off the half-lattice give dense periodic preimages. Spectral decomposition of the hyperbolic closure of periodic points then gives a transitive component on each connected trapped set. This holds also on the regular cover. The same argument applies to every positive iterate, with the same trapped sets, dense periodic points and finitely many isolated source orbits.

The [stable compression and pressure estimates](frontier-plykin.md#prescribing-the-hausdorff-dimension) use the union of the four disks, preserved as a set of centers. They apply without change since $`\lambda>12`$ and the eigendirections are irrational. More explicitly, the stable slice dimension for the compressed map with parameters $`0\lt\tau\le1`$ and $`0\lt\eta\le1/2`$ lies between

```math
 \frac{\log\lambda}{\log(\lambda/((1-\eta)\tau))}
 \quad\text{and}\quad
 \frac{\log\lambda}{\log(\lambda/\tau)} .
```

Choose the taper parameter $`\eta`$ so that at $`\tau=1`$ the lower bound is above $`d-2`$. Then choose small positive $`\tau`$ making the upper bound smaller than $`d-2`$. Continuity gives the prescribed slice dimension between these choices. The unstable interval and suspension add two. The finite coverings are smooth local diffeomorphisms near the compact sets. Hence the same dimension applies throughout. Iteration before suspension preserves the trapped sets and multiplies the return entropy by $`n`$. Use roof one in each case.

### Embedding, observation and attraction

A fixed outer end in each planar page suffices for the [smooth suspension embedding](frontier-plykin.md#embedding-the-suspensions). The isotopy of the filled sphere need only keep this end at infinity. The other end cycles give the three moving link components. Removing small open tubes around the suspended sources gives a compact trapping region $`W`$ with four boundary tori upstairs. Use the same radial convention as for a fixed source, since the dilation is constant along each source orbit. The flow points inside $`W`$ and the nested integer forward images converge to the suspended attractor $`\mathcal A`$. Extend the embedded vector field by a smooth cutoff outside a neighborhood of $`W`$. This realizes a complete autonomous flow on three-space. The thin attractor has empty interior. The roof-one suspension has a clock factor and is not mixing as a flow.

For each periodic base trajectory, the regular-cover transport gives one group element. Its matching cycle lengths give all lifted least periods and multiplicities over that record. Local covering charts identify the time maps and return germs. Every aperiodic trajectory has seven lifts on either side. The [azimuth sensor argument](frontier-solid.md#one-physical-sensor-in-ordinary-three-space) uses only a phase-preserving placement on a compact phase neighborhood and a small common phase correction. Both are available here. Thus seven readings at step $`1/13`$ recover the full base state using the same cosine of azimuth near both attractors, after the coordinated placement. Pulling back the correction leaves the same seven sheets over every state. The [stationary prediction proof](frontier-plykin.md#an-exact-statistical-obstruction) applies since the regular trapping set is transitive hyperbolic. The best prediction probability under the stated physical first marginal and a stationary coupling over equal records is again one third.

### Why the distinction is intrinsic to the fractals

An embedding of two nonhomeomorphic neighborhoods alone would not establish this. Use the following invariant of a compact set $`A`$. For each nonzero class $`c\in\check H^1(A;\mathbb F_2)`$, construct a two-sheeted space $`A_c`$ by gluing the labeled pairs over open sets of a representative cover using the representing cocycle on overlaps. More explicitly, take a degree-one cocycle on the nerve of an open cover representing the class in the Čech direct limit. Its value on the edge $`ij`$ says whether to exchange the two labels on the intersection. The triangle rule gives consistency. A coboundary merely changes labels over individual open sets and a refinement gives the same double cover up to isomorphism. Representatives of one Čech class agree up to a coboundary on a common refinement. Hence the multiset

```math
 \left\{\!\left\{ \dim\check H^1(A_c;\mathbb F_5):
    0\ne c\in\check H^1(A;\mathbb F_2)\right\}\!\right\}
```

is intrinsic. This construction needs no local path connectedness of $`A`$.

For $`A=\mathcal A`$, inclusion induces an isomorphism $`H^1(W;\mathbb F_2)\to\check H^1(A;\mathbb F_2)`$. Indeed the compact neighborhoods $`\Phi_m W`$ shrink cofinally to $`A`$ and their inclusions are homotopy equivalences via forward flow. Use [continuity of Čech cohomology](https://webhomes.maths.ed.ac.uk/~v1ranick/papers/eilestee.pdf) and agreement with ordinary cohomology on compact manifolds. Thus each nonzero class comes from a unique character on $`W`$. On a triangulated compact manifold the nerve construction on small open stars gives the ordinary double cover with that character, by summing the bits along a loop. Restricting gives $`A_c`$ by naturality.

In the corresponding double cover of $`W`$ the preimages of $`\Phi_m W`$ also include by homotopy equivalences. The forward-flow homotopies lift by path lifting, sending the whole double cover into those preimages and preserving each preimage during the homotopy. Their intersection is $`A_c`$. A second application of continuity therefore identifies its degree-one Čech dimension over $`\mathbb F_5`$ with the ordinary dimension of the double cover of $`W`$. Removing the source tubes only truncates collars in the open mapping torus, and the transported page isotopies preserve its homeomorphism type. Consequently the computed finite-field table applies. Exactly **three** classes give dimension five on the point attractor and **none** do on the line attractor. This proves nonhomeomorphism even after forgetting the flow, the surrounding manifold and the sensor.

## Reproduction and context

Run `python research/frontier/four_links.py` from the repository root with assertions enabled. It uses only the Python standard library. The checker verifies the stated permutation, lifted-cell and rank computations. The geometry, infinite family and dynamics use the mathematical arguments above.

The point-line mechanism is classical in [isospectral constructions](https://math.dartmouth.edu/~doyle/docs/drum/drum.pdf). Related hyperbolic constructions with cusps include [Garoufalidis and Reid](https://arxiv.org/abs/1509.05309) and [Linowitz](https://arxiv.org/abs/2307.09718). [Tenie](https://arxiv.org/abs/2111.11454) distinguishes strongly isospectral compact hyperbolic three-manifolds by cohomology rings. Here the particular braid, the realization of both spaces as four-component link complements and the small-cover counts tie the spectral and dynamical comparisons together. No assertion of historical priority or minimal number of components is made.
