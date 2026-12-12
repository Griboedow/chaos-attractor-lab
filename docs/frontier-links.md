# Hyperbolic link complements with the same primitive lengths

[Attracting domains](frontier-many.md) · [Drilling and filling](frontier-drill.md) · [Linear comparison](frontier-transplant.md)

**Corollary.** For every prime $`p`$ and integer $`k\ge2`$ there are $`p`$ pairwise nonhomeomorphic link complements $`X_s`$ in $`S^3`$ that cover a common hyperbolic link complement $`X`$. With the lifted complete finite-volume metrics they have the same volume, the same primitive real and complex lengths with multiplicities, and unitarily equivalent $`L^2`$ Hodge Laplacians in every degree. Above each cusp of $`X`$ the lifted cusp neighborhoods are isometric as covers. Thus the family size is unbounded, independently of the loop threshold $`k`$.

Even retaining the projection of each primitive geodesic to the base gives identical data. Every list of fewer than $`k`$ based loops in $`X`$ gives identical sheet permutations up to one relabeling for the list. The least list size separating a specified pair is $`k`$. For $`p>2`$ the least size identifying all types at once is $`k+1`$.

## From compact domains to links

Take the final braid exteriors $`M_s\to M`$ of the [many-domain construction](frontier-many.md), after moving the auxiliary strand. Write $`X_s=\mathrm{int}\,M_s`$ and $`X=\mathrm{int}\,M`$. The base is a link complement. Realize the disk times the clock circle as an unknotted solid torus, remove the tubes over the holes and the tubes of the braid, and include the core of the complementary solid torus in the link.

For the covers we need the actual fillings of the [embedding proof](frontier-drill.md#filling-along-the-distinguished-sublink). The final lifted braid in $`F_s\times S^1`$ still contains the distinguished sublink $`K_s`$ up to isotopy. The construction of $`S^3`$ fills every boundary torus of $`M_s`$ with exactly one solid torus.

* Over each boundary circle of $`F_s`$ use the original cap $`S^1\times D^2`$.
* On each component of $`K_s`$ use the replacement solid torus from the two-handle surgery.
* For every remaining lifted strand component restore its ordinary tube.

The cores of all these filling tori form a link $`\mathcal L_s`$. Removing each core leaves a torus collar, so $`X_s\cong S^3\setminus\mathcal L_s`$. A component arising from surgery is the core of the **replacement** torus. No identification of meridian slopes between different links is required.

The base fibers over the circle with fiber a finite-type punctured sphere of negative Euler characteristic. Its monodromy is [pseudo-Anosov](frontier-drill.md#one-more-strand-makes-the-monodromy-pseudo-anosov). By [Thurston's hyperbolization theorem for surface bundles, McMullen, Theorem 3.9](https://people.math.harvard.edu/~ctm/papers/home/text/papers/renorm/book.pdf#page=50), $`X`$ admits a complete finite-volume hyperbolic metric. Each lifted volume is $`p^{k(k+3)/2-1}\mathrm{vol}(X)`$.

The [homology invariant](frontier-many.md#a-topological-test-without-labels) still distinguishes the open manifolds. For each end take the image of the first rational homology of a sufficiently far torus collar in $`H_1(X_s;\mathbb Q)`$. Nested tails give the same image, precisely the boundary subspace $`W_T`$ in the compact calculation. A homeomorphism permutes ends and carries these subspaces to the corresponding ones. Indeed each image tail contains a sufficiently far target tail and, after shrinking the source tail, lies inside any prescribed target tail. Both inclusions give equality of the homology images. Thus the counts of lines shared by specified numbers of ends survive without any labels or extension of the homeomorphism to a boundary.

## Loops, cusps and geodesics

Removing boundary collars preserves the fundamental group. The common monodromy still surjects onto $`G`$, so the [finite action calculation](frontier-five.md#step-1-a-finite-experiment-over-a-prime-field) gives both thresholds. In particular every single element acts with identical cycle lengths on all types.

Choose disjoint cusp neighborhoods downstairs. Each peripheral group has cyclic image in $`G`$. On an original page boundary the clock direction acts trivially. On a drilled tube the meridian acts trivially because the representation extends over that tube in the original product. In either case just one generator remains. Matching the permutations of that generator matches the entire peripheral action. The preimages of each chosen neighborhood are therefore isomorphic covers and hence isometric with the pullback metrics. The matching can depend on the cusp.

Orient the covers by projection. For a primitive closed geodesic downstairs let $`\ell`$ be its length and $`\theta`$ the rotation angle on the oriented normal plane. Each cycle of length $`j`$ in its sheet permutation gives one primitive closed geodesic upstairs of complex length

```math
 j\ell+i\,j\theta\pmod{2\pi i}.
```

Indeed the first return of the lifted unit tangent occurs after exactly $`j`$ circuits and the normal holonomy is raised to that power. Every primitive orbit upstairs arises this way by taking the least period of its projection. This counts oriented orbits. Pairing reverse orientations gives the same conclusion for unoriented geodesics.

## The operators on a noncompact manifold

Use the [orthogonal matrix](frontier-transplant.md#explicit-optimal-operators) intertwining the two sheet actions, valid also at $`p=2`$. Apply it to the column of forms in every common covering chart. Equivariance identifies the prescriptions on overlaps and pointwise orthogonality gives a unitary map on square-integrable forms. In either direction compact supports stay compact, since they lie over compact sets under a finite covering. The matrix is locally constant and commutes with the exterior derivative and its formal adjoint. It thus intertwines the Hodge Laplacians on smooth compactly supported forms. On these complete manifolds the operators are [essentially self-adjoint by Gaffney's theorem](https://ems.press/content/serial-article-files/33511#page=3), so taking closures gives the asserted equivalence, including the continuous spectral part.

This corollary concerns these operators and the specified geometric data. We make no assertion about equality of scattering matrices in chosen cusp coordinates. For related constructions in the cusped setting see [Garoufalidis and Reid](https://arxiv.org/abs/1509.05309) and [Linowitz](https://arxiv.org/abs/2307.09718). No priority claim is intended.
