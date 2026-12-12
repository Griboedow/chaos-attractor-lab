# Same periods and multipliers, different topology

[Interactive loop test](https://griboedow.github.io/research/chaos-attractor-lab/docs/frontier.html?family=loops&case=2#viewer) · [Exact checker](../research/frontier/holonomy.py) · [Volume twins](frontier-volume.md) · [Identical scalar observations](frontier-combs.md)

Two connected attractors have **8,000 fixed points each**. Even recording the least period and all 24 derivative eigenvalues of **every periodic orbit** fails to distinguish them. Their intrinsic flat metrics also have identical Laplace spectra in every degree. One can tell them apart with three loops. In the first space three circle directions always reverse together. In the second space no three do.

These are explicit real analytic maps of open sets in $`\mathbb R^{24}`$. Each has just one nonempty compact invariant set attracting a neighborhood in that domain. Its dimension is nine, its entropy is $`9\log 3`$, and the dynamics on it are topologically exact. The two attracting manifolds are **not homeomorphic**. A fixed observation of 18 real quantities gives the same set of possible histories and the same law at all times. This comparison does not fix a correspondence between individual periodic points and observations.

The [formal group proof](frontier-holonomy-lean.md) rules out embeddings in both directions. In fact [every continuous map between these two spaces has degree zero](frontier-degrees.md#from-matrices-to-dynamical-coverings). The [marked examples](frontier-marked.md) go further. They also agree on the precise record attached to each periodic orbit. [Compare joint tests](https://griboedow.github.io/research/chaos-attractor-lab/docs/frontier-marked.html#experiment) to see the distinction.

## The two gluing rules

Use three base coordinates $`y`$ and six circle coordinates $`x`$, with $`x_i`$ taken modulo one. A matrix $`C`$ lists six columns in $`\mathbb F_2^3`$. Encode a column $`(u,v,w)`$ by $`u+2v+4w`$. Use

```math
 C_A=(1,1,1,2,5,6),\qquad C_B=(1,1,2,2,5,5).
```

An integer shift $`a\in\mathbb Z^3`$ of the base identifies

```math
 (x,y)\sim (S_a x,y+a),\qquad
 S_a=\mathrm{diag}\big((-1)^{a\cdot c_i}\big).
```

The result $`M_C`$ is a connected compact flat manifold. It is covered by the rectangular torus with periods one in $`x`$ and two in $`y`$. The eight deck transformations act freely by translations in the base combined with possible reflections in the fibers. Each preserves orientation because the number of flipped circles is even.

| Base circuit in binary column notation | Directions reversed in A | Directions reversed in B |
| --- | ---: | ---: |
| 0 | 0 | 0 |
| 1 | 4 | 4 |
| 2 | 2 | 2 |
| 3 | 6 | 6 |
| 4 | 2 | 2 |
| 5 | 4 | 2 |
| 6 | 2 | 4 |
| 7 | 4 | 4 |

The separate count distributions agree. The joint reversal rules differ. The [search](../research/frontier/holonomy.py) found these columns by enumerating multisets of nonzero columns spanning three binary dimensions. Length six is the first length where the joint histogram of base weight and reversal count can agree and the multiplicities of identical columns differ within this search.

## Why the topology must differ

Lifting the circles to real coordinates gives the simply connected cover $`\mathbb R^9`$. The fundamental group is

```math
 \Gamma_C=\mathbb Z^6\rtimes_S\mathbb Z^3.
```

Its commutator subgroup equals $`2\mathbb Z^6\times\{0\}`$. The quotient by this subgroup is abelian, and for each fiber some base generator reverses it. Commuting that generator with a unit translation gives twice the unit translation up to sign.

The commutator subgroup is characteristic. Its real vector space after tensoring with $`\mathbb R`$ carries the conjugation action of the whole group. An isomorphism of groups must preserve the multiset of dimensions of **simultaneous** eigenspaces for this action. Two coordinate axes have the same eigenvalue for every group element exactly when their columns agree. These dimensions are $`3,1,1,1`$ for A and $`2,2,2`$ for B. Thus the fundamental groups differ. Neither a homeomorphism nor a homotopy equivalence is possible.

**Sharp dimension within this construction.** In any base dimension, allow $`m`$ fibers and any binary matrix, even with zero columns. Let $`H`$ be the row space, of dimension $`h`$. The reversal histogram gives its weight enumerator because each word occurs equally often and the zero fraction is $`2^{-h}`$. By averaging characters it also gives the dual weight enumerator

```math
 2^{-h}\sum_{a\in H}(1+s)^{m-|a|}(1-s)^{|a|}.
```

Here $`|a|`$ is the number of nonzero entries. Indeed in the product expansion the term associated to a fiber subset averages to zero unless its indicator is orthogonal to every word.

A binary code of dimension at most two is determined up to a coordinate permutation by its weight enumerator. In dimension two, take the three nonzero weights with multiplicity. Their sum is twice the number $`p`$ of nonzero columns of a two-row generator matrix. Subtract the three weights individually from $`p`$ to recover the multiplicities of the three nonzero column types. A basis change realizes any permutation of these three types. Dimensions one and zero are immediate.

Thus if $`h\le2`$ or $`m-h\le2`$, apply the argument to the code or its dual. Equal histograms with fixed base and fiber dimensions imply that the original matrices differ by column permutations and invertible row operations. These binary row operations lift to integral unimodular base changes by swaps and additions. Together with fiber permutations they conjugate the two quotient maps. Any nonhomeomorphic pair with the same histogram therefore needs at least six fiber and three base directions. Our dimension nine attains this bound.

## Euclidean coordinates and uniform attraction

Add real variables $`u\in(-1/4,1/4)^3`$ and $`v,w\in(-1/4,1/4)^6`$. Under a base shift replace $`w`$ by $`S_a w`$ and leave $`u,v`$ unchanged. Use six real base coordinates and three real coordinates per fiber, writing complex pairs as single quantities,

```math
\begin{aligned}
 Y_j&=(1+u_j)e^{2\pi\mathrm i y_j},\\
 X_i&=(1+v_i)\cos(2\pi x_i),\\
 Z_i&=e^{\pi\mathrm i c_i\cdot y}
       \big((1+v_i)\sin(2\pi x_i)+\mathrm i w_i\big).
\end{aligned}
```

These are invariant under the identifications. To invert locally, read the positive radii and angles of $`Y`$, remove the resulting phase in $`Z_i`$, and take its imaginary part as $`w_i`$. Its real part together with $`X_i`$ gives the circle angle and positive radius. All choices of angle lift yield exactly the stipulated identifications. This gives real analytic coordinates on an open subset of Euclidean space.

For any odd integer $`d\ge3`$ use the map

```math
 (x,y,u,v,w)\longmapsto (d x,d y,u/d,v/d,w/d).
```

This is well defined since $`S_{da}=S_a`$. The zero section attracts the entire domain uniformly, by the explicit contraction of the fifteen transverse variables. Invariance with equality forces every compact invariant set into the zero section. Every relatively open patch of the zero section contains a projected open ball in the cover. Multiplication by $`d^n`$ makes the ball cover a fundamental domain for all sufficiently large $`n`$. This proves exactness and forces a compact neighborhood attractor to contain the entire zero section.

The map on the section expands locally by $`d`$ in the flat metric. For a sufficiently small fixed radius, a ball in the length-$`n`$ Bowen metric is a flat ball of radius proportional to $`d^{1-n}`$. Indeed at each step two points within the fixed radius have images at exactly $`d`$ times their distance provided $`d`$ times that radius is below the injectivity radius. The volume comparison gives entropy $`9\log d`$. Rational grid points with denominators coprime to $`d`$ in the rectangular torus are periodic and dense. The Lyapunov exponents along the attractor are nine copies of $`\log d`$ and fifteen copies of $`-\log d`$. The derivative is diagonal up to signs in the material coordinates, whose norms are uniformly equivalent to the ambient ones along the compact section.

**The typical orbit.** In the unit cube of representatives for $`x,y`$, the integer base digit $`a=\lfloor dy\rfloor`$ makes the update $`(S_a dx\bmod 1,dy-a)`$. Apart from boundaries, each of the $`d^9`$ digit cubes maps bijectively onto the entire cube with constant Jacobian magnitude $`d^9`$. A prescribed word of length $`n`$ cuts out a cube up to boundary points, of volume $`d^{-9n}`$ and diameter at most $`3d^{-n}`$. Thus normalized material volume gives independent uniform symbols, a generating partition and measure entropy $`9\log d`$. Almost every itinerary visits each finite word with its prescribed frequency. This follows by the strong law applied separately at each offset modulo word length. Shrinking cylinders then give equidistribution on the whole section. The base and circle equations ignore the normal coordinates and normal offsets shrink uniformly. The same limit holds for Lebesgue-almost every start of the ambient open domain.

## Every period and every derivative spectrum

Put $`q=d^n`$. A fixed point of the $`n`$th iterate, represented with $`y\in[0,1)^3`$, satisfies

```math
 (q-1)y=a,\qquad qx=S_a x\pmod1.
```

Each parity of $`a`$ occurs exactly $`((q-1)/2)^3`$ times in the base. With $`r`$ reversals, each such base point has $`(q-1)^{6-r}(q+1)^r`$ choices upstairs. At each one the derivative is conjugate to a diagonal matrix with the following eigenvalues including multiplicities.

| Eigenvalue | Multiplicity |
| --- | ---: |
| $`q`$ | $`9-r`$ |
| $`-q`$ | $`r`$ |
| $`1/q`$ | $`15-r`$ |
| $`-1/q`$ | $`r`$ |

The reversal weights have multiplicities $`1,3,3,1`$ at $`r=0,2,4,6`$ in both spaces. Summing gives

```math
 \#\mathrm{Fix}(F^n)
 =\left(\frac{q-1}{2}\right)^3\big((q-1)^2+(q+1)^2\big)^3
 =\big((q-1)(q^2+1)\big)^3.
```

For the default $`d=3`$, the four groups at time one contain 64, 768, 3,072 and 4,096 points. To count only least period $`n`$, subtract the contributions of all proper divisors. A cycle of period $`k`$ contributes $`k`$ points with its signs raised to power $`n/k`$. This preserves its reversal count for odd quotients and gives zero reversals for even quotients. Induction therefore gives the same number of primitive cycles of each derivative spectrum at every period.

Each reversal count occurs at **every least period**. Take $`x=0`$. For a nonzero binary vector $`a`$ use $`y=a/(d^n-1)`$. A numerator one forces least period $`n`$ in the base. For zero parity use $`y=(2,0,0)/(d^n-1)`$ modulo one. If $`n>1`$ then $`2(d^{n-1}-1)<d^n-1`$, again excluding any earlier return.

**Even the local analytic dynamics match.** At a periodic point translate the material chart to that point. The return is exactly the diagonal linear map above, since the base chart transition is an integer translation and the indicated reflections. A permutation of corresponding fiber and normal coordinates identifies any paired returns of the same type. Transport the identification along the two cycles by the local analytic inverses. The return identity makes this consistent at the final step. Hence the local maps near matching cycles are analytically conjugate, with the attracting sections carried to one another.

## Identical Laplace spectra in every degree

Use the intrinsic flat metric inherited from the rectangular covering torus. This choice matters. It need not agree with the metric induced by the embedding above.

On the common covering torus, a deck transformation is determined up to conjugacy by coordinate permutations by two counts, the number of odd base shifts and the number of fiber reversals. In fact one permutation matches the translated base coordinates and another matches the reflected fiber coordinates. The two lists have exactly the same pairs of counts. To pass from one table column to the other, exchange circuits 5 and 6, both of base weight two.

Fix any degree of differential form and any eigenvalue of the flat Hodge Laplacian upstairs. The eigenspace is finite dimensional. In flat coordinates it consists of constant coefficient forms multiplied by Fourier modes of the specified squared frequency. Deck transformations and the coordinate permutations just described act on this space. Paired deck transformations have equal trace by conjugacy. The projection to invariant forms is the average of all eight deck pullbacks, so its rank, the average trace, agrees for A and B. Invariant forms are exactly pullbacks of forms downstairs since the covering is locally isometric. This proves equality of Laplace spectra with multiplicities in all degrees, including functions.

The ring of cohomology classes still distinguishes the spaces. Over the reals the cohomology of a flat torus is represented by constant forms. This follows, for instance, by contracting each nonzero Fourier mode of the de Rham complex with its frequency vector and dividing by its nonzero differential factor. Averaging over the finite group preserves closedness and exactness, so downstairs one uses the invariant constant forms. The only invariant one-forms are the three base differentials. After quotienting the cohomology ring by the ideal they generate, the surviving degree-two basis consists of fiber pairs $`dx_i\wedge dx_j`$ with identical columns. In A all these pairs use the first three directions, so all pairwise products vanish. In B three disjoint pairs remain and products of distinct basis elements are nonzero.

## Integral homology also agrees

Use the single-vertex, single-edge cell structure on each fiber circle, and unit cubes in the universal base. A reflection preserves each fiber cell and reverses the orientation of its edge. In the quotient cellular chain complex, group the cells by the subset $`I`$ of fiber edges they contain. The fiber boundary vanishes. For a base face the two opposite lifts differ by the sign of the base generator acting on that fiber cell. Thus the summand for $`I`$ is shifted by $`|I|`$ degrees and has the exterior chain groups of $`\mathbb Z^3`$ with differential contraction by

```math
 ((-1)^{\chi_1}-1,(-1)^{\chi_2}-1,(-1)^{\chi_3}-1),\qquad
 \chi=\sum_{i\in I}c_i\pmod2.
```

For the zero character the differential is zero. Otherwise an integral basis change reduces the row to $`(2,0,0)`$. Separating terms with the first basis vector from those without gives one copy of $`\mathbb Z/2`$ per subset of the two remaining generators, in the degree of that subset before shifting. By character averaging the generating polynomial of zero-character subsets is

```math
 \frac18\sum_a(1+s)^{6-r(a)}(1-s)^{r(a)}=(1+s^2)^3 .
```

Consequently the free rank and the number of cyclic summands of order two in each degree have generating polynomials $`(1+s)^3(1+s^2)^3`$ and $`(1+s)^2((1+s)^6-(1+s^2)^3)`$, respectively. Both spaces have exactly these groups. The distinction in the ring comes from multiplication.

## What a sensor misses

Observe all three complex $`Y_j`$, the six real $`X_i`$ and the six squared magnitudes $`|Z_i|^2`$. None of these expressions depend on the columns when computed from the same material coordinates. The material updates are identical, so the two systems have matching observation histories from every such pair of starts. Uniform material measure on the section is preserved and gives identical joint distributions at all times. The observable factors through independent reflections of the fibers on the section and loses the joint reversal information.

On the section the complex base values are raised to power $`d`$, each real $`X_i`$ evolves by the Chebyshev polynomial $`T_d`$, and $`|Z_i|^2=1-X_i^2`$. In $`\arccos(X_i)/\pi`$ coordinates each of the six observed interval maps has $`d`$ full branches. Together with the three observed circle maps, uniform measure in these coordinates gives measure entropy $`9\log d`$ by the same digit argument. As a continuous factor the observation cannot have higher topological entropy than the original. Thus the entire entropy is visible even though topology is lost.

**Marking a record by its orbit period breaks the tie.** At $`d=3`$, set the transverse variables to zero and take $`y=(1/2,0,0)`$. Take the third fiber coordinate equal to either $`1/4`$ or $`3/4`$, and all the other fiber coordinates zero. The two starts have the same constant record. They are the only two points over that record. Tripling exchanges the two possible angles. Returning the base to its original chart reverses the third fiber in A but leaves it unchanged in B. Thus the same record represents **two fixed points** in A and **one two-cycle** in B.

## Arbitrarily large indistinguishable families

Take $`b`$ independent blocks. In block $`j=0,\ldots,b-1`$ choose A or B and repeat **each column** $`L_j=2b+1+j`$ times, retaining one three-dimensional base per block. The reversal weights in the block simply multiply by $`L_j`$. Thus the histogram, all period spectra, dimensions, Laplace spectra and observation laws agree across the $`2^b`$ choices. The fixed point calculation above uses the new total number of fibers in place of six.

The joint eigenspace dimensions are the union of the block lists, since characters in different blocks act on different base generators. These lists are $`(3L_j,L_j,L_j,L_j)`$ or $`(2L_j,2L_j,2L_j)`$. The ranges of $`L_j,2L_j,3L_j`$ are disjoint, so the dimensions recover every choice. This produces $`2^b`$ pairwise nonhomeomorphic attractors with identical unmarked periodic data, for any positive $`b`$.

### Exponentially many shapes in linearly growing dimension

We can improve the dimension by recording the order of the blocks through extra circles. Use $`b`$ independent three-dimensional bases, each carrying a single copy of A or B. For block $`j`$ let $`f_j`$ denote the character with mask 4 supported in that block. Append these columns to the binary matrix.

* Eight copies of $`f_1`$.
* Four copies of each $`f_j`$ for $`2\le j\le b`$.
* Six copies of $`f_j+f_{j+1}`$ for each adjacent pair.

This gives $`16b-2`$ fibers over a base of dimension $`3b`$. The $`2^b`$ choices now give dimension **$`19b-2`$** in ambient dimension $`54b-6`$. The matching of circuits by exchanging 5 and 6 preserves the value of mask 4. All extra contributions to the reversal counts therefore agree under the same matching. The common Laplace spectra, unmarked return data and observed histories follow as before.

To recover the ordered list, regard the distinct simultaneous characters of the conjugation action as homomorphisms from the fundamental group to the two signs. Their multiplication corresponds to binary addition of masks. This relation and the multiplicities are intrinsic. Characters of multiplicity 8 and 4 identify the vertices of a path rooted at the unique multiplicity-8 vertex. Two vertices are adjacent exactly when their sum has multiplicity 6. This recovers the order. At vertex $`f_j`$ the block is A exactly when $`f_j`$ can be written as the sum of a multiplicity-three character and a multiplicity-one character. In A use masks 1 and 5. B has neither multiplicity and two different blocks cannot combine to give a character supported in only one. Thus every choice gives a distinct fundamental group.

Run `python research/frontier/holonomy.py` to repeat the search, check all spectra through iterate 64 at fifteen odd expansion rates and test all block assignments through eight blocks. The identities above give the unbounded statements.
