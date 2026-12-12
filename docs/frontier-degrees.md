# Which degrees can a map between the attractors have?

[Marked attractors](frontier-marked.md) · [Integer checker](../research/frontier/cover_degrees.py) · [Lean results](frontier-marked-lean.md) · [Earlier pair](frontier-holonomy.md)

The [marked pair](frontier-marked.md) can cover each other in **both** directions. The first pair needs at least **64 sheets** for a covering between the attractors. The next needs $`2^{60}`$. These numbers concern a new map from one attractor to the other. The two maps to the common observation space have a different degree.

**Theorem.** For every threshold $`k\ge2`$, the signed topological degrees of all continuous maps from $`M_0`$ to $`M_1`$, and in the opposite direction, are exactly the integer multiples of

```math
 2^{b_k},\qquad b_k=2^{k-1}\prod_{i=1}^{k-1}(1+2^i).
```

Every nonzero degree occurs by an analytic covering intertwining the dynamics for every odd expansion factor. These coverings need not preserve the sensor. In fact no map commuting with the dynamics and preserving the readings exists even measurably almost everywhere, by the [tracking theorem](frontier-tracking.md).

| Threshold | Degree to the sensor | Smallest degree between attractors |
| ---: | ---: | ---: |
| 2 | 16 | 64 |
| 3 | 256 | $`2^{60}`$ |
| 4 | 8,192 | $`2^{1080}`$ |
| 5 | 524,288 | $`2^{36720}`$ |

## Reducing the lower bound to lattices

Use the [fundamental groups and translation lattices](frontier-marked.md#why-the-spaces-cannot-be-homeomorphic) of the marked pair. The manifolds are orientable. For each matrix the permutation of its vector labels by a nonzero translation consists of $`2^{k-1}`$ transpositions, an even number.

Let $`f`$ be any continuous map of nonzero degree in either direction and $`\phi`$ its induced homomorphism of fundamental groups. In the source lattice take the finite-index sublattice whose image consists of pure translations. Passing to this torus cover of the source allows a lift to the full translation torus of the target. The lift has nonzero degree by multiplicativity. Its lattice map is therefore injective with full rank, since a torus map has degree the determinant of its integer matrix, by the exterior product of the degree-one cohomology classes.

Every source translation commutes with the sublattice just used. Its image commutes with a full-rank lattice, so its linear part is the identity. Thus we can lift using the full translation tori on both sides. The resulting integer matrix $`A`$ has $`\det A=\deg f`$ with compatible orientations, since the two torus covers have the same degree. If an element maps to a translation, it must commute with every source translation by injectivity on that lattice, hence is itself a translation. This proves that $`\phi`$ is injective and induces an isomorphism of the two holonomy groups, both of order $`2^k`$.

Conjugation now shows that the integer matrix intertwines the two lattice actions, possibly after relabeling the holonomy group. Write the group as $`V=\mathbb F_2^k`$. Under $`H_t`$, the coordinate axes labeled by $`(C,u)\in\Omega_0`$ are acted on by

```math
 u\longmapsto u+(C+T_t)v.
```

Thus they are precisely the permutation modules of all matrices of trace $`t`$ acting on their vector labels. The base axes are trivial in both modules. A transitive orbit is determined by the subspace $`E\le V^*`$ annihilating the stabilizer. Its basis vectors are indexed by functionals on $`E`$ and the group acts by adding evaluation at $`v`$. Denote this lattice by $`P_E=\mathbb Z[E^*]`$. Its size as a basis is $`2^r`$ for $`r=\dim E`$.

## Count the difference exactly

Let $`a(E)`$ be the number of copies of $`P_E`$ on side zero minus the number on side one, with the displayed identification of holonomies. For a subspace $`J\le V^*`$ count the axes fixed by $`J^\perp`$. The joint shift argument gives

```math
 \sum_{E\le J}2^{\dim E}a(E)
 =
 \begin{cases}
 2^k & J=0,\\
 0 & J\ne0 .
 \end{cases}
```

Indeed a proper subgroup of $`V`$ admits a common relabeling. The full group sees the difference in singleton axes. The triangular system has the solution

```math
 a(E)=(-1)^r m_r,\qquad
 m_r=2^{k-r+\binom r2}.
```

To verify it, fix a line in a nonzero $`J`$. Group the summands by their span together with that line. In a span of dimension $`d`$, the span itself and its $`2^{d-1}`$ complementary hyperplanes to the line cancel exactly.

Thus after canceling matching copies, side zero has only even ranks and side one only odd ranks. The total number of unmatched axes **on each side** is $`2b_k`$. For the count use

```math
 \sum_{E\le V^*} 2^{\binom{\dim E}2} z^{\dim E}
 =\prod_{i=0}^{k-1}(1+2^i z).
```

Induct by fixing a hyperplane. Each subspace of dimension $`r`$ in it contributes itself and $`2^{k-1-r}`$ extensions of dimension $`r+1`$ meeting the hyperplane in that subspace. Evaluating at one and minus one gives the count. In particular the difference between the two numbers of axes of even rank stays $`2b_k`$ under **any** linear relabeling of the holonomy group.

## The determinant must have enough factors of two

In each orbit take the integral character columns with entries $`(-1)^{u(\xi)}`$, where $`u\in E^*`$ indexes the rows and $`\xi\in E`$ the columns. Their orthogonality makes the absolute change-of-basis determinant $`2^{r2^r/2}`$.

In character coordinates an integral intertwiner sends a source column of rank $`r`$ into columns of the same character. In a target orbit of rank $`s`$ the coefficient is an integer divisible by $`2^{\max(r-s,0)}`$. Indeed evaluate the image at the zero functional. The corresponding row of the integer matrix is constant along the source orbits of the target stabilizer. The character is constant there too. These suborbits have size at least $`2^{r-s}`$ if $`r>s`$, by projecting the target stabilizer to the source quotient.

Expand the determinant in these coordinates and convert it back to integer lattice coordinates. For a matched pair of columns the contribution to the guaranteed exponent of two is at least

```math
 \max(r-s,0)+(s-r)/2=|r-s|/2.
```

The half-integer change-of-basis terms sum to a fixed integer across a whole determinant term. At least $`2b_k`$ columns have to change parity by the count above, even if common summands were retained and the groups relabeled. Every nonzero term is divisible by $`2^{b_k}`$ and hence so is the determinant.

## A six-axis building block

For a fixed two-plane $`U`$ in the character space, take the three distinct lines $`L_1,L_2,L_3`$ in it. There is an integral equivariant map

```math
 P_0\oplus P_0\oplus P_U
 \longrightarrow
 P_{L_1}\oplus P_{L_2}\oplus P_{L_3}
```

of absolute determinant eight. Send each of the four basis vectors of $`P_U`$ to the sum of its restrictions to the three lines. Send the two trivial generators to the sums of both basis vectors in the first and second target pairs, respectively. Using the four functionals in binary order first and the two trivial generators last gives

```math
 \begin{pmatrix}
 1&1&0&0&1&0\\
 0&0&1&1&1&0\\
 1&0&1&0&0&1\\
 0&1&0&1&0&1\\
 1&0&0&1&0&0\\
 0&1&1&0&0&0
 \end{pmatrix}.
```

Restriction commutes with the translations and direct elimination gives the determinant. The transpose works in reverse since the actions are permutations.

## Why this block works in all dimensions

Keep one two-plane $`U`$ fixed. For **every** $`E`$ disjoint from $`U`$ except at zero, put $`r=\dim E`$. Use $`m_r/2`$ copies of the block tensored with the identity of $`P_E`$. This is an integer number since $`r\le k-2`$. Reverse the block if $`r`$ is odd. The tensor identity $`P_E\otimes P_L=P_{E\oplus L}`$ for $`L\le U`$ follows by indexing the two independent functionals.

Check the multiplicity of an arbitrary subspace $`J`$. Put $`j=\dim(J\cap U)`$ and $`r=\dim J-j`$. The choices of a complement $`E`$ in $`J`$ to $`J\cap U`$ number $`2^{rj}`$, since they are graphs of linear maps. The three possibilities are

| Intersection dimension | Position in a block | Total multiplicity |
| ---: | --- | ---: |
| 0 | Two trivial summands before tensoring | $`m_r`$ |
| 1 | The matching line | $`2^r m_r/2=m_{r+1}`$ |
| 2 | The whole plane | $`2^{2r}m_r/2=m_{r+2}`$ |

This accounts for every unmatched summand exactly. Each tensor block sends $`6\cdot 2^r`$ axes to the same number, with absolute determinant $`2^{3\cdot2^r}`$. The total exponent is therefore half the unmatched axis count, exactly $`b_k`$. Use the identity on the common summands, including all base axes. This constructs a minimal integer map on the permuted axes in either direction.

## From matrices to dynamical coverings

On the permuted circles apply the integer matrix just constructed. On the period-two $`y`$ torus, the two sets of translations from $`H_t`$ are injective linear images of $`V`$ modulo two. Extend the prescribed correspondence of their bases to an invertible binary map. Lift it to a unimodular integer matrix by lifting elementary row additions and swaps. It carries the two translation rules to each other modulo two. The $`z`$ coordinates may stay fixed.

The product is an equivariant torus covering of the indicated degree. It descends to a local diffeomorphism of the compact quotient manifolds. Its degree stays the same since the two quotient groups have equal order. All matrices commute with scalar expansion. Multiplying any one $`z`$ coordinate by an arbitrary nonzero integer gives every nonzero signed multiple. A constant map gives degree zero. There is at least one such coordinate for $`k\ge2`$.

**Rigidity with the dynamics.** In fact every continuous map of nonzero degree that commutes with the two expanding maps is an affine covering. Lift it to the universal covers and write $`\widetilde f(x)=Ax+p(x)`$ where $`p`$ is periodic under the source translations and bounded. Commutation gives $`\widetilde f(dx)=R\,d\widetilde f(x)+c`$ for a single target deck transformation with linear part $`R`$ and translation $`c`$. Boundedness forces $`A=RA`$ and invertibility gives $`R=I`$. Now $`p(dx)=dp(x)+c`$. Iteration and boundedness force $`p(x)=-c/(d-1)`$ everywhere. The affine lift is locally invertible and the source is compact.

For comparison, the same lifting argument applies to the orientable [nine-dimensional pair](frontier-holonomy-lean.md) with equal holonomy orders. Neither fundamental group embeds in the other, so **every continuous map between them has degree zero**. A common torus cover still exists.

## Different optimal maps at the same degree

In the displayed six-axis matrix leave the first four columns in place. Replace the last two columns, originally the first and second pair sums, by the sums of pairs one and two, and of pairs two and three, respectively. The resulting block still has absolute determinant eight. Over the binary field the original matrix has rank four, the modified one rank three, by row reduction. Thus the original cokernel is $`\mathbb Z/4\oplus\mathbb Z/2`$ and the new one $`(\mathbb Z/2)^3`$ by Smith normal form. Both choices are equivariant. For the new block $`M`$, even $`2M^{-1}`$ is an integer matrix of absolute determinant eight in the opposite direction.

The tensor blocks can use either version independently. A choice at rank $`r`$ affects $`2^r`$ copies of the six-axis matrix. These weights are at most $`2^{k-2}`$ and rank zero alone supplies $`2^{k-1}`$ weights of one. Their subset sums therefore cover every integer from zero through $`b_k/3`$. This realizes all the following pairwise distinct **translation lattice cokernels** at the minimum degree.

```math
 (\mathbb Z/4)^j\oplus(\mathbb Z/2)^{b_k-2j},
 \qquad 0\le j\le b_k/3 .
```

They are invariants of the induced lattice inclusions even up to isomorphism of the source and target groups. They need not be deck groups. The argument gives at least that many types and makes no exhaustiveness assertion about cokernels.

The six-axis relation is the classical Klein four example of a [Brauer relation](https://ems.press/content/serial-article-files/32073). The degree calculation uses the integral determinants and the multiplicities of this specific family.

Run `python research/frontier/cover_degrees.py` to check the counts and explicit integer maps. The combinatorial proof above applies with no size cutoff.
