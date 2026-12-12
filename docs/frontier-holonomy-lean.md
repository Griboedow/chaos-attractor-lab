# A group obstruction, equal spectra and a dimension bound

[Geometric argument](frontier-holonomy.md) · [Lean checker](../research/frontier/formal/holonomy_check.py) · [Lean setup](atlas-formal.md)

Neither deck group embeds into the other. This holds for **every** injective candidate, even if it mixes base and fiber generators. The same two binary actions match circuit by circuit after permutations that can depend on the circuit. A separate theorem gives the minimum dimension for inequivalent binary row codes with equal reversal histograms.

## The obstruction

[HolonomyGroup.lean](../research/frontier/formal/HolonomyGroup.lean) implements the two integer semidirect products with columns $`(1,1,1,2,5,6)`$ and $`(1,1,2,2,5,5)`$ and checks the group laws. The central result is `Holonomy.no_embedding`.

1. For a coordinate translation $`z_i`$, any element $`p`$ satisfies $`p z_i=z_i^{\pm 1}p`$. Its base degree determines the sign by pairing with column $`i`$.
2. Some element reverses each source coordinate. The image of that coordinate under a homomorphism therefore has base degree equal to its own negative. This forces degree zero in $`\mathbb Z^3`$.
3. Under an injection the image has a nonzero translation coordinate $`j`$. Comparing that coordinate in the transported identity forces the original sign character to equal the pullback of target character $`j`$, simultaneously for every $`p`$.
4. Testing the three elementary base shifts separates four source characters. The target offers only three distinct characters. Lean derives the impossible injection of a four-element set into a three-element set.

[HolonomyReverse.lean](../research/frontier/formal/HolonomyReverse.lean) checks the other direction in `Holonomy.no_reverse_embedding`. Label each of the four characters of A by the unique character of B whose coordinate images use it, choosing an arbitrary label for unused characters. One label occurs on the triple of identical columns of A. Among the two other labels, at least one can occupy at most one of the three remaining coordinates. Its two unit translations therefore both map to a single integer axis. If their entries there are $`m,n`$, raising the two images to powers $`n,m`$ respectively gives equal elements. Injectivity would force the same relation between two independent source translations. Lean also handles zero entries.

Consequently neither manifold covers the other, since a covering induces an injection of fundamental groups. They still have a common torus cover. The identification of these groups with the fundamental groups of the manifolds uses the universal covering argument in the article.

## What the spectral proof checks

[HolonomySpectra.lean](../research/frontier/formal/HolonomySpectra.lean) pairs the eight circuits by exchanging 5 and 6. `pair_shift`, `pair_sign` and `perm_bijective` verify the actual base and fiber permutations. `sum_equal` proves equality of the sum of any function of the two weights with values in any additive commutative monoid. This supplies the trace comparison once the eigenspace and trace have the geometric interpretation given in the article.

For every $`t\in\mathbb N`$ and $`q=2t+1`$, `fixed_count` proves the exact sum

```math
\sum_{a\in\mathbb F_2^3}
 t^3(q-1)^{6-r(a)}(q+1)^{r(a)}
 = \big((q-1)(q^2+1)\big)^3.
```

`fixed_equal` compares individual reversal counts. `primitive_equal` proves equality at every positive least period for any two cycle counts satisfying the stated fixed-point decomposition. It accounts for the loss of negative signs at even repetitions. `subset_polynomial` checks the integer identity for the character average entering integral homology. The coordinate charts, geometric counting formulas, analytic conjugacies, Laplacian and cellular chain complexes remain in the written argument.

## Minimum dimension for the binary construction

[HolonomyDual.lean](../research/frontier/formal/HolonomyDual.lean) proves finite character cancellation, the character projection formula, double duality and preservation of equal weight histograms by duality. [HolonomyMinimal.lean](../research/frontier/formal/HolonomyMinimal.lean) proves the bound for arbitrary binary matrices of the same size, including dependent rows and zero columns.

The proof uses equality of sums against every integer-valued test function of the weight. This is equivalent to equality of histograms by taking indicators. Each matrix response occurs equally often by translation of its null space. The multiplicity at weight zero gives the common factor to divide out.

For a linear code of at most four words, every weight-preserving bijection with another linear code is additive. The zero word is unique and the sum of two different nonzero words must be the fourth word. Character orthogonality then recovers the multiplicities of **all** coordinate functions on the code. Equal multiplicities give a permutation of the coordinates. The same proof applies to the dual.

`Binary.matrix_bound` concludes that inequivalent row codes with the same histogram require at least three base directions, at least six fiber directions and total dimension at least nine. Indeed both the code and its dual must contain more than four words, and their sizes multiply to $`2^m`$ for $`m`$ fiber directions. The geometric conclusion uses the additional argument in the article that equivalence of row codes lifts to a unimodular base change and a fiber permutation. This bound concerns that construction only.

## Rebuild

With the prepared Mathlib v4.24.0 checkout, run from the repository root

```sh
python research/frontier/formal/holonomy_check.py /path/to/mathlib4
```

The checker builds all five modules in a clean temporary directory, treats warnings as errors, and audits the declared results for dependencies outside Lean's standard axioms.
