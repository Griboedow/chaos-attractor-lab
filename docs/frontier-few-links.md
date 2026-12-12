# Three components and a lower bound for common covers

[Main results](frontier-hidden.md) · [The initial four-component pair](frontier-four-links.md) · [Scattering](frontier-scattering.md) · [Exact calculation](../research/frontier/few_links.py)

**Three components suffice.** There are infinitely many pairs of nonhomeomorphic hyperbolic link complements in the three-sphere, each with three components, that cover the same hyperbolic **knot** complement in degree seven. In each pair the primitive complex lengths agree with multiplicities, even over individual base geodesics. The Hodge Laplacians are unitarily equivalent in every degree. Corresponding cusps are isometric as covers of a base cusp, with degrees 1, 2 and 4.

**The number three is sharp through degree fifteen.** Use two connected finite covers of the same manifold with torus ends. Require equal numbers of fixed sheets for every base loop, as in the Sunada method. If both total spaces are link complements in the three-sphere and the sheet actions are inequivalent, they each have at least three components for any covering degree up to fifteen. Knot complements as both total spaces are impossible in **every** degree in this setting. Two-component pairs are also impossible in every degree if the joint permutation group is nilpotent or metabelian.

The new fillings concern the topology and spectral geometry of open manifolds. The [compact hyperbolic attracting sets](frontier-four-links.md) are studied in the unfilled construction.

## Filling the axis

Use exactly the [braid, group presentation and permutations](frontier-four-links.md#one-braid-and-three-permutations) of the four-component pair at exponent one. Write $`X`$ for the axis and braid exterior downstairs, $`Y`$ for either point or line cover and $`d=x_1x_2x_3`$ for the page rim. We work with compact exteriors for surgery and their interiors for hyperbolic geometry. The return is the identity on an outer collar. In particular $`t`$ is a vertical boundary loop with the orientation chosen for the presentation. On the outer torus $`\rho(t)=1`$ and $`\rho(d)`$ is a seven-cycle.

Fix any integer $`q`$. Fill the base axis and the single axis over it along the respective slopes

```math
 t d^{7q},\qquad \widetilde t\,\widetilde d^{\,q},
 \qquad \widetilde t\longmapsto t,\quad\widetilde d\longmapsto d^7 .
```

These are genuine braid framings. After adjoining the inner marked points each page is a disk. The lifted return fixes all sheets at the boundary base point and is the identity on the outer collar. On each disk use an isotopy of the unmarked return to the identity relative to the rim. It identifies the suspension with a solid torus, keeping the vertical boundary coordinate unchanged. Embed it as the standard exterior of an unknot with vertical circle a meridian of the removed axis and rim its longitude. This specifies both embeddings and rules out any extra framing term.

A disk rotation through $`j`$ full turns over one clock revolution sends the vertical slope to the vertical slope plus $`j`$ rims. It extends over the solid torus occupied by the braid. Thus each surgery still gives the three-sphere after restoring the strands. The remaining links are closed braids with the same strand permutations as before. Downstairs there is one component, upstairs three. The new base braid is the original word $`w`$ multiplied by $`\pm7q`$ full twists, with the sign depending on orientation conventions.

The filled slope maps trivially under $`\rho`$. Thus the epimorphism still maps onto the whole group, and the covers extend unbranched over the solid tori since the lifted meridian maps once onto the new meridian. The inner peripheral group still has cyclic image of order four and orbit sizes $`1,2,4`$.

### Every integer gives a hyperbolic base

Use [Futer, Kalfagianni and Purcell, Theorems 5.2 and 5.5](https://arxiv.org/pdf/0808.2716#page=32). Every twisted three-braid here is generic, since drilling its axis gives the same hyperbolic exterior $`X`$. Among generic three-braids the obstruction to a hyperbolic closure is conjugacy to $`\sigma_1^a\sigma_2^b`$. In the two-dimensional representation at minus one a full twist acts by $`-I`$. The absolute trace remains 35. A product of two powers has trace $`2-ab`$, so $`ab=-33`$ or $`37`$. Then $`a+b`$ lies in $`\{\pm8,\pm32,\pm38\}`$. None of these is congruent to 16 modulo 42, whereas the twisted braid has exponent sum $`16\pm42q`$. This proves hyperbolicity with no exceptions.

The [lower bound for Dehn fillings](https://arxiv.org/pdf/math/0612138#page=2) and the [strict volume decrease](https://arxiv.org/pdf/0808.2716#page=25) give convergence of the filled volumes to the unfilled volume strictly from below along long slopes. The slopes above have lengths tending to infinity with $`|q|`$. Multiplying volumes by seven gives infinitely many volumes upstairs. This argument does not require distinct volumes for every two integers.

The [point-line intertwiner and the matching of cycles](frontier-four-links.md#hyperbolic-geometry) apply to the filled base with its new complete metric. They give the length and operator conclusions. See also the [scattering conjugacy](frontier-scattering.md) and the [comparison on peripheral homology](frontier-four-links.md#identical-peripheral-homology-and-threshold-scattering).

## All fillings are distinguished by double covers

Each filled total space has seven connected double covers up to equivalence over it, since the first integral homology is free of rank three. Among these covers count those of first Betti number **three** over the indicated field.

| Filling parameter | Field | Point side | Line side |
| --- | --- | ---: | ---: |
| Even | $`\mathbb F_5`$ | 2 | 4 |
| Odd | $`\mathbb F_{1091}`$ | 4 | 3 |

This invariant forgets the link, the filling and all peripheral choices. Even the profinite completions of the two groups are nonisomorphic. In fact a connected double cover corresponds to an open index-two subgroup of the profinite completion. Its mod-$`p`$ dimension counts independent continuous homomorphisms from that subgroup to the cyclic group of order $`p`$. This computes the usual dimension because a finite-index subgroup carries the full induced profinite topology, by taking cores.

### Proof of the counts

On the unfilled $`Y`$ the fifteen nonzero mod-two characters $`\chi`$ have restrictions $`(a,b)=(\chi(\widetilde t),\chi(\widetilde d))`$. Exactly three have $`(a,b)=(0,0)`$, and four have each other value. The characters extending over filling are precisely those with $`a+qb=0`$ modulo two. For the three trivial restrictions, the double cover has first Betti number six over both fields before filling. For the other extending characters the unfilled dimensions are as follows.

| Restriction | Field | Points | Lines |
| --- | --- | --- | --- |
| (0, 1) | $`\mathbb F_5`$ | 4, 4, 5, 5 | 4, 4, 4, 4 |
| (1, 1) | $`\mathbb F_{1091}`$ | 4, 4, 4, 4 | 4, 4, 4, 5 |

For the finite calculation, follow the [lifted presentation and two rank computations](frontier-four-links.md#reproducing-the-ranks) with these primes. Add the character bits on the lifted loop for $`t`$ and on the lifted loop for $`(x_1x_2x_3)^7`$ to obtain the two restriction entries separately. The [checker](../research/frontier/few_links.py) verifies the same entries at every starting sheet and computes all rows, with direct checks after filling for $`q=0,1`$.

Filling takes the quotient of first homology by the span of the filled slopes. A trivial restriction gives two tori over the axis and can lower the dimension by at most two, leaving at least four. A nontrivial extending restriction gives just one torus. Its meridian projects once onto the slope in $`Y`$, which has nonzero homology over either field since filling $`Y`$ reduces the dimension from four to three. Hence on this double cover the dimension falls by exactly one. Counting fours in the last table proves the first table for **all** integers.

Run `python research/frontier/few_links.py` from the repository root with assertions enabled. The checker uses only the standard library and the adjacent `four_links.py`.

## The constraints from meridians

Let the base be a connected compact three-manifold with nonempty boundary consisting of tori, or its interior with covers extended over collars. Let two connected covers be exteriors of links in the three-sphere and have equal fixed-sheet counts for every loop. Pass to the joint finite permutation image $`G`$. Both actions are faithful since fixing every sheet in one is equivalent to fixing every sheet in the other. Write their sheet sets as $`G/H`$ and $`G/K`$. Assume the actions are inequivalent, so $`H,K`$ are nonconjugate. Such a pair of actions is called a Gassmann triple.

For each base torus write $`P`$ for its image in $`G`$, abelian and generated by at most two elements. Its orbits count the tori above it. This count agrees on the two sides by averaging the fixed counts. The image of the fundamental group of the first total space is $`H`$. Its meridians normally generate it because restoring the link kills the fundamental group. Each meridian image is conjugate in $`G`$ into a peripheral $`P`$, and fixes a sheet. The same holds for $`K`$.

If the number of tori upstairs equals that downstairs, every $`P`$ is transitive. In an abelian transitive action any element fixing one sheet fixes all. Then every meridian has trivial image, forcing $`H=K=1`$, a contradiction. This proves the knot obstruction in every degree. For **two** components upstairs the only remaining possibility is one base torus and exactly two orbits for its group $`P`$.

### A normal subgroup obstruction in every degree

Suppose there are two components. If $`N`$ is normal in $`G`$, contains $`H,K`$, and $`G=NP`$, then

```math
 \langle\!\langle P\cap N\rangle\!\rangle_N=N .
```

To prove this, let $`L`$ be the normal closure on the left. It is also normalized by $`P`$, hence normal in $`G`$. A meridian in $`H`$ can be written $`m=gpg^{-1}`$ for $`g\in N`$ and $`p\in P\cap N`$, since $`G=NP`$ and $`P`$ is abelian. Thus $`H,K\le L`$. Both $`P`$-orbits meet $`N/H`$ by $`G=PN`$, and the intersections are precisely the two $`P\cap N`$-orbits. If $`L`$ is proper, its orbits there are the fibers over $`N/L`$, so $`[N:L]=2`$ and those orbits coincide with the two intersections.

Now $`p`$ fixes $`g^{-1}H`$ and therefore its entire $`L`$-orbit by commutativity of $`P\cap N`$. Hence $`m`$ fixes $`L/H`$ pointwise. Since the kernel of this action of $`L`$ is contained in $`H`$, normal generation shows that $`H`$ is the kernel, so $`H`$ is normal in $`L`$. For any $`u\in P`$, the element $`ugu^{-1}g^{-1}`$ lies in $`L`$ because $`N/L`$ has order two. Thus $`umu^{-1}`$ is $`L`$-conjugate to $`m`$. As $`H`$ is the normal closure in $`L`$ of its meridians, $`P`$ normalizes $`H`$ as well.

Consequently $`H`$ has at most two conjugates in $`G`$. Every element of $`K`$ fixes a sheet in $`G/H`$, so $`K`$ lies in their union. A group cannot be a union of two proper subgroups, as the product of elements unique to each lies in neither. Equal orders now give conjugacy, a contradiction.

Taking $`N=G`$ shows that **$`P`$ normally generates $`G`$**. In particular no nilpotent $`G`$ works, since every maximal subgroup of a finite nilpotent group is normal. More generally, no normal nilpotent $`N`$ containing $`H`$ with abelian quotient works. Indeed $`K\le N`$ by equality of fixed counts and $`G=NP`$ by normal generation. The lemma would force $`P\cap N=N`$ and then $`G=P`$, which has only one orbit.

## A two-component obstruction for all metabelian groups

**In every degree, a pair with two components must have a nonabelian commutator subgroup in its joint sheet group.** Suppose instead that $`N=G'`$ is abelian. Write its operation additively. Since $`P`$ normally generates $`G`$, we have $`G=NP`$. As both factors are abelian, $`N=[P,N]`$. Set

```math
 C=P\cap N,\qquad U=H\cap N,\qquad V=N/U,\qquad Q=P\cap NH .
```

Here $`C`$ is central in $`G`$ and meets $`U`$ trivially by faithfulness. Identify $`V`$ with the $`N`$-orbit of the sheet $`H`$. This orbit meets each of the two $`P`$-orbits, and the intersections are precisely the two $`Q`$-orbits, since $`Q`$ is the setwise stabilizer in $`P`$ of this $`N`$-orbit. An element of $`Q`$ acts affinely on $`V`$, with linear part induced by its conjugation on $`N`$. Indeed it lies in $`NH`$, which normalizes $`U`$. In particular $`C`$ acts by translations. The action of $`Q`$ on $`V`$ is faithful, since fixing $`V`$ pointwise would fix both $`P`$-orbits pointwise.

Choose one meridian image for each component. Write it as $`n_i p_i n_i^{-1}`$ in multiplicative notation with $`n_i\in N`$ and $`p_i\in P`$. The element $`p_i`$ fixes the corresponding peripheral orbit pointwise. Indeed a path to the lifted torus gives a sheet there fixed by the projected meridian. Expressing the conjugator as a product in $`NP`$ only changes the sheet within that orbit. We have $`p_i\in Q`$ and $`Q=C\langle p_1,p_2\rangle`$ by projecting normal generation of $`H`$ to $`G/N`$. At least one $`p_i`$ is nontrivial, and each nontrivial one fixes exactly its own orbit in $`V`$.

Write $`L_i`$ for conjugation by $`p_i`$ on $`N`$ or its induced linear map on $`V`$, and put $`W=(1-L_1)N+(1-L_2)N`$.

The subgroup $`W\langle p_1,p_2\rangle`$ is normal in $`G`$. The group $`P`$ preserves both factors, and conjugation by $`N`$ alters the generators by elements of $`W`$. It contains the meridian images, hence contains $`H`$.

There is also an injection

```math
 N\longrightarrow\prod_{a\in P} N/(aUa^{-1}).
```

Its kernel is trivial by faithfulness, since $`N`$ centralizes $`U`$ and $`G=PN`$. Each factor is identified with $`V`$ by conjugation by $`a^{-1}`$, respecting both $`L_i`$ because $`P`$ is abelian.

### When the linear differences have order at most two

Suppose $`|(1-L_i)V|\le 2`$ for each $`i`$. Each $`L_i`$ fixes its difference image pointwise, so $`L_i^2=1`$ on $`V`$. The affine transformation has a fixed point and therefore also squares to the identity. Faithfulness gives $`p_i^2=1`$. By the injection above, $`W`$ is a 2-group. Thus $`H`$ and $`U`$ are 2-groups.

If both $`p_i`$ are nontrivial, these hypotheses hold automatically. Each affine fixed set is a coset of a proper subgroup of $`V`$. The two sets partition $`V`$, so each has index two. In this case $`V/C`$ has two equal-sized orbits of $`Q/C`$, a 2-group. Hence $`|V/C|`$ is a power of two. If only one $`p_i`$ is nontrivial, choose $`H`$ in its fixed orbit by conjugating by an element of $`N`$, so that this $`p_i`$ belongs to $`H`$. The fixed orbit in $`V`$ is then $`C`$, and $`|V/C|=|(1-L_i)V|=2`$ under the present hypotheses.

Thus $`N/(U+C)`$ is a 2-group in both cases. The odd part of $`N`$ lies in $`U+C`$ and therefore in $`C`$ since $`U`$ is a 2-group. But $`C`$ is central and $`N=[P,N]`$, so the odd part is trivial. Then $`NH`$ is a normal 2-group with abelian quotient, excluded by the preceding normal subgroup obstruction.

### One nontrivial meridian and a larger quotient

It remains to consider one nontrivial $`p=p_i`$, again arranged in $`H`$, with $`|V/C|>2`$. Its action on $`V`$ is linear, say $`L`$. Its fixed set is precisely $`C`$, and it acts transitively on the nonzero elements of $`V/C`$. Therefore $`1-L`$ is onto on that quotient, giving $`N=W+C+U`$. The inclusion $`H\le W\langle p\rangle`$ gives $`U\subset W+C`$, hence $`N=W+C`$. As $`W`$ is $`P`$-invariant and $`C`$ central, $`N=[P,N]\subset W`$. Consequently $`1-L`$ is onto on $`V`$ and has zero kernel, giving $`C=0`$.

The automorphism $`L`$ is now transitive on all nonzero elements of $`V`$. These elements have a common order, necessarily a prime $`r`$. The vector space $`V`$ over $`\mathbb F_r`$ is irreducible under $`L`$. Thus $`F=\mathbb F_r[L]`$ is a field, since each nonzero polynomial operator has invariant kernel and is invertible. The space $`V`$ is one-dimensional over $`F`$ since each nonzero vector generates it under $`L`$. The product injection above realizes $`N`$ as an $`F`$-subspace of copies of $`V`$. Indeed the image is additive and stable under $`L`$. Now $`U`$ is an $`F`$-hyperplane of $`N`$, and so is $`U'=K\cap N`$. For the latter, $`K`$ contains a conjugate of $`p`$ by equality of fixed counts. This conjugate acts on $`N`$ by the same $`L`$ since $`G=NP`$. Also $`NH=NK`$ by equality of fixed counts and normality of both products, giving $`|U|=|U'|`$.

For $`v\in N`$ the fixed count on $`G/H`$ is

```math
 \frac1{|H|}\sum_{g\in G}\mathbf 1_{gUg^{-1}}(v).
```

All conjugates are $`F`$-hyperplanes since conjugation commutes with $`L`$ on $`N`$. The indicators of distinct hyperplanes are linearly independent over the rationals. In dimension one there is a single hyperplane. In higher dimensions restrict to projective points. The Gram matrix has constant diagonal equal to the number of points of a hyperplane, and strictly smaller constant off-diagonal equal to the number in a codimension-two subspace. This matrix is positive definite.

It follows from equal fixed counts that the conjugates of $`U`$ and $`U'`$ occur with identical multiplicities. After conjugation take $`U=U'`$. As $`K`$ contains a conjugate of $`p`$, we can further conjugate by $`N`$ to put $`p`$ in $`K`$ while preserving $`U`$. Both $`H`$ and $`K`$ now equal $`U\langle p\rangle`$ since their common image modulo $`N`$ is generated by $`p`$. This final contradiction proves the metabelian obstruction.

## Closing all nineteen cases through degree fifteen

Use [Bosma and de Smit, Theorem 3 and the action descriptions on pp. 4–6](https://pub.math.leidenuniv.nl/~smitbde/papers/ants2002-bosma-desmit.pdf#page=4). The input from the classification is the exhaustive list of faithful transitive pairs with equal permutation characters and inequivalent sheet sets. We use the notation `12T38` for degree 12, entry 38. The following eliminations concern the two-component case.

### Projective actions in degrees 7, 13 and 15

For `7T5`, `13T7` and `15T15,21,47,72` the sheets in one action are projective points of $`V`$ of respective dimensions $`3,3,4`$ over $`\mathbb F_2,\mathbb F_3,\mathbb F_2`$. In dimension three over $`\mathbb F_3`$ use the unique determinant-one representatives of projective matrices. Thus the commuting elements of $`P`$ are commuting matrices throughout.

If $`P`$ acts irreducibly, every element fixing a projective point is scalar, since the corresponding eigenspace is invariant. This kills every meridian and is impossible. Otherwise there is a unique nonzero proper invariant subspace $`W`$. Indeed its projectivization must be one orbit, and two distinct proper subspaces cannot cover $`V`$. Both $`W`$ and $`V/W`$ are irreducible. Writing $`p`$ for the characteristic, the $`p`$-part of $`P`$ is trivial on both, since a finite $`p`$-group has a nonzero fixed vector in characteristic $`p`$ by counting orbits, and the fixed space is invariant.

Every element of order prime to $`p`$ is semisimple and has only one irreducible factor in its minimal polynomial. Otherwise the kernels of two distinct factors give two invariant subspaces. Its factor degree therefore divides both $`\dim V`$ and $`\dim W`$, since both are vector spaces over the field generated by the element. In dimension three this forces scalars, impossible because at least one of the irreducible quotients has dimension greater than one. In particular **no abelian subgroup has two orbits in the Fano action**, even without the meridian condition. Indeed in the irreducible case a faithful abelian projective action would be free, and seven cannot split into two equal parts. The checker also enumerates the orbits directly.

In dimension four the only possibility is $`\dim W=2`$ and a nonscalar odd-order element generating $`\mathbb F_4`$. All elements of $`P`$ are then linear over this field. In a basis with first line $`W`$, the 2-part acts by upper triangular unipotent matrices. It is nontrivial, since otherwise the odd-order group could not act transitively on the twelve vectors outside $`W`$. Commuting with a nontrivial such matrix forces equal diagonal entries. The odd part therefore consists of scalars. There are at most four translations and three scalars, so transitivity on the twelve forces the entire group of order twelve.

This last case fails a boundary condition. Form the real permutation bundle of rank fifteen on the base. Its second Stiefel–Whitney class restricts to zero on the sole boundary torus, whose fundamental class bounds modulo two. Pass on the torus to the threefold cover killing the scalar part. Its monodromy is the full translation group $`C_2^2`$, fixing three vectors and acting regularly on each of three four-element orbits. Each regular summand splits into four real lines with first classes $`0,a,b,a+b`$ for a basis $`a,b`$ of mod-two first cohomology. The [Whitney product formula](https://math.stanford.edu/~ralph/fiber.pdf) gives first class zero and second class $`ab`$ because $`a^2=b^2=0`$. Three copies give $`ab\ne0`$, contradicting the vanishing after restriction and pullback.

### Degree 14

Entries `14T10,17,19` all have a quotient sheet action on the seven Fano points, forgetting an orientation or a copy label. The image of $`P`$ has at most two orbits there, hence acts transitively. Every meridian then acts trivially on these seven points. This is impossible since the image of $`H`$ in the Fano group has index at most fourteen in a group of order 168. For the wreath product `14T52` the two seven-point blocks must be exchanged by some element of $`P`$ by normal generation. The subgroup preserving the blocks then has two orbits on one block, again impossible.

### Degrees 8, 11 and 12

- **`8T15`** is a 2-group, already excluded.
- **`8T23` and `12T124`** act on nonzero vectors over $`\mathbb F_3`$ in dimension two and nonzero vectors modulo sign over $`\mathbb F_5`$ in dimension two, respectively. Their groups are the full linear group and the full linear group modulo $`\{\pm I\}`$, respectively. The determinant of the stabilizer surjects onto the cyclic group of order two or four. Thus some meridian has determinant of full order. After conjugacy into $`P`$ it fixes a sheet, so it has a representative with eigenvalues $`1,c`$ for a generator $`c`$ of the field units. Every element of $`P`$ preserves both eigenspaces. In the case modulo sign the matrix cannot be conjugate to its negative since the latter lacks eigenvalue one. The two axes and their complement thus give at least three orbits.
- **`11T5`** has group $`\mathrm{PSL}_2(11)`$ of order 660. The two orbit sizes are coprime since their sum is eleven. Their product must divide 660, leaving $`1+10`$ or $`5+6`$. Either would require commuting elements of orders two and five. An element of order five lifts to an order-five matrix in $`\mathrm{SL}_2(11)`$ with distinct eigenvalues in $`\mathbb F_{11}`$. Its negative has order ten, so the projective centralizer comes from diagonal determinant-one matrices in this eigenbasis and has order five.
- **`12T26,49`** act on primitive columns over $`\mathbb Z/4`$. Reduction modulo two gives three blocks of four. If the transitive block image of $`G`$ has order three, its kernel is a normal 2-group containing $`H`$, already excluded. Otherwise the image is $`S_3`$, and $`H`$ maps onto the order-two block stabilizer since the reduction kernel is transitive on each block. To see the last assertion directly, the full kernel consists of $`I+2A`$ and consists entirely of even permutations. On each four-point block it acts by translations. It thus belongs to both entries and is transitive on each block. Some meridian consequently induces a transposition of blocks. Conjugate it into $`P`$. Since the block image of $`P`$ is abelian, this image has order two. The fixed block of four must be one full orbit, so the meridian conjugate fixes that block pointwise. Differences within this block comprise all even vectors. Fixing them forces identity modulo two, a contradiction.
- **`12T38`** has order 72 and abelian commutator subgroup $`G'`$. Both stabilizers have order six. A cyclic stabilizer is impossible because its generator would fix a sheet of the other action, forcing conjugacy. Thus both are $`S_3`$. Their order-three subgroups are conjugate by the fixed-count condition. Conjugate the stabilizers to arrange that these subgroups agree. Some meridian of $`H`$ has order two by normal generation, and is conjugate to an element of $`K`$. Since $`G=G'P`$ and this meridian is conjugate into the abelian $`P`$, its entire conjugacy class is a single $`G'`$-orbit. Conjugation by $`G'`$ preserves the shared order-three subgroup, contained in the abelian $`G'`$. This conjugates $`H`$ to $`K`$.
- **[`12T57`](https://hobbes.la.asu.edu/Groups/group-data/d12t57.html) and [`12T104`](https://hobbes.la.asu.edu/Groups/group-data/d12t104.html)** both have a quotient block action `3T1`, cyclic of order three, as recorded under *Subfields* in the linked transitive-group tables. Their orders are 96 and 192. The kernel is therefore a normal 2-group containing the point stabilizer. The normal subgroup obstruction applies.

This exhausts the classification. The lower bound is attained by the seven-sheeted fillings above.

## Scope of the obstruction

For knot complements the same argument works for an orientable hyperbolic orbifold base with a single pillowcase cusp. Its peripheral group acts transitively on the sheets. A sheet stabilizer inside the peripheral group consists of translations, since all other elements have order two and the covering manifold group is torsion-free. Every subgroup of translations is normal there, as the extra rotation acts by inversion. This again makes a peripheral element fixing one sheet fix every sheet.

The proof leaves open two-component pairs in higher degrees outside the stated group obstructions, and does not settle general spectral rigidity for knots. In particular it does not treat arbitrary rigid orbifold cusps. For a different restriction on commensurable knots without hidden symmetries see [Boileau, Boyer, Cebanu and Walsh, Theorem 1.7](https://genevieve.walsh.math.tufts.edu/papers/BBoCWaGT.pdf). For the spectral background see [Garoufalidis and Reid](https://arxiv.org/abs/1509.05309) and [Linowitz](https://arxiv.org/abs/2307.09718). The specific filling family, its parity-dependent finite tests and the low-degree bound are the results proved here. We make no claim of historical priority.

### A test case for extending the lower bound

The two-orbit and normal-generation tests alone cannot settle every degree. Take $`G=\mathrm{PSL}_4(3)`$ on the 40 points and the 40 hyperplanes of projective three-space over $`\mathbb F_3`$. The two fixed counts agree by comparing the eigenspaces for $`1,-1`$ of a lift and its inverse transpose. The actions are transitive and faithful, since bases can be adjusted to determinant one and a matrix preserving every line is scalar. The point stabilizer preserves no hyperplane. In a basis starting with the point, choose the representative fixing its first vector. The stabilizer is then $`H=\mathbb F_3^3\rtimes\mathrm{SL}_3(3)`$ with the normal subgroup acting by arbitrary shears toward the first vector. These shears preclude invariant complements, and the quotient representation precludes invariant hyperplanes containing the point.

Write the four-dimensional space as $`\mathbb F_9^2`$. Take the image $`P`$ of the maps

```math
 (x,y)\longmapsto a(x+by,y),\qquad a\in\mathbb F_9^\times,\quad b\in\mathbb F_9.
```

Their determinants over $`\mathbb F_3`$ are $`\mathrm{Norm}(a)^2=1`$. Modulo sign this is $`C_4\times C_3^2`$, a two-generator abelian group. On the first coordinate line over $`\mathbb F_9`$ it acts transitively on four projective points over $`\mathbb F_3`$. The remaining 36 form a regular orbit. The trace pairing $`\mathrm{Tr}(xy'-yx')`$ identifies the contragredient matrices with the same set of maps, replacing $`a`$ by $`a^{-1}`$. Thus both actions have this orbit structure. The second Stiefel–Whitney test gives zero, since passing to an odd cover killing the translations leaves a cyclic action on the torus, factoring through an infinite cyclic group. Pullback by an odd-degree torus cover is injective in mod-two degree two.

Choose the stabilized point in the four-element orbit. Any nonzero translation $`b`$ with $`a=1`$ induces a transvection on the quotient by this point, since its difference from the identity has rank two with image the entire first coordinate line. Its normal closure in $`H`$ projects onto $`\mathrm{SL}_3(3)`$ because the conjugates of a transvection include the elementary generators. Commuting with the normal shear subgroup gives a nonzero invariant subgroup there, hence that entire subgroup by irreducibility. So the translation normally generates $`H`$, and the same works on the dual side. The other orbit has trivial stabilizer. This finite configuration is consistent with the meridian normal-generation test even with the second meridian image trivial. It supplies **no** realization by link exteriors.

### What a realization in degree forty would require

In fact each putative two-component link in the preceding configuration would have linking number $`\ell\equiv3\pmod6`$. Let $`B`$ be the base and $`Y`$ either exterior over it. The group $`G`$ is perfect since elementary matrices are commutators and generate $`\mathrm{SL}_4(3)`$. Thus $`B`$ is orientable, as an orientation character would vanish on the covering subgroup and factor through $`G`$. Likewise $`H_1(Y;\mathbb Z)\to H_1(B;\mathbb Z)`$ is onto, since the quotient by its image factors through $`G`$. Meridians now show that the base torus surjects on integral homology. Over any field its image has dimension one by the half-lives, half-dies lemma for an orientable manifold with a single torus boundary. Equivalently, the image of restriction on first cohomology equals its own annihilator by the exact sequence of the pair and Poincaré–Lefschetz duality. Hence $`H_1(B;\mathbb Z)=\mathbb Z`$, using all prime fields to exclude torsion.

In the base peripheral lattice $`\Lambda`$ write $`\Lambda_4,\Lambda_{36}`$ for the sublattices of the two orbits. Then $`\Lambda_{36}=3\Lambda_4`$, since their quotient is the translation group $`C_3^2`$. Let $`r_4,r_{36}`$ be the meridian images in $`\mathbb Z`$. They are coprime. The first lattice therefore maps onto $`\mathbb Z`$, the second onto $`3\mathbb Z`$. The preferred longitude of the second component has image $`\ell r_4`$, so $`3\mid\ell`$.

Finally $`H^2(B;\mathbb F_2)=0`$ by the Betti numbers and zero Euler characteristic. The representation lifts through the central double cover $`\mathrm{SL}_4(3)\to G`$. Indeed the obstruction is the mod-two class of the pulled-back group extension, and group cohomology in degree two injects into that of $`B`$ by building a classifying space with cells of dimension at least three. On the subgroup for $`Y`$, the action on the stabilized one-dimensional space, in the dual representation for the other cover, gives a sign character.

A primitive generator $`\lambda`$ of the kernel of $`\Lambda\to\mathbb Z`$ generates $`\Lambda/\Lambda_4=C_4`$ since $`\Lambda_4`$ maps onto $`\mathbb Z`$. Its lifted matrix has scalar factor of order eight over $`\mathbb F_9`$. The fourth power therefore acts by $`-1`$ on the stabilized line, since translations fix that line pointwise. Thus the sign character is nonzero on $`4\lambda`$, whereas the base mod-two class vanishes there and restricts nontrivially on $`\Lambda_4`$. The restriction of first mod-two cohomology of $`Y`$ to this torus has rank two. Its meridian and preferred longitude map in link homology to the first basis vector and $`\ell`$ times the second, so $`\ell`$ is odd as claimed.
