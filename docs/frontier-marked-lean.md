# The exact number of marked shifts needed to distinguish the sheets

[Geometric construction](frontier-marked.md) · [Lean source](../research/frontier/formal/Marked.lean) · [Rebuild script](../research/frontier/formal/marked_check.py) · [Lean setup](atlas-formal.md)

For each positive integer $`k`$, fewer than $`k`$ shifts always admit one simultaneous conjugacy between the two sheet sets. The $`k`$ basis shifts have $`2^k`$ common fixed sheets on one side and none on the other. The result holds uniformly in $`k`$. It does not depend on a cutoff in a search.

## The finite system

Over $`\mathbb F_2`$ a sheet of type $`t`$ is a pair $`(C,u)`$ with $`C`$ upper triangular of size $`k`$, $`\mathrm{tr} C=t`$ and $`u\in\mathbb F_2^k`$. For any vectors $`v,w`$ and upper triangular $`B`$ of trace zero, `move` is the permutation

```math
(C,u)\longmapsto (C+B,\ u+w+(C+B)v).
```

The inverse subtracts $`B`$ from the matrix and $`w+Cv`$ from the vector, using the matrix at the input of the inverse. Lean verifies both compositions on sheets with the required trace.

## The two bounds

For a finite family indexed by $`J`$ with $`|J|<k`$, there are more linear functionals than lists of responses on the vectors $`v_j`$. Subtracting two functionals with identical responses gives a nonzero row $`\lambda`$ annihilating the entire list. If $`i`$ is its first nonzero entry, then $`D=e_i\lambda`$ is upper triangular, has trace one, and kills every $`v_j`$. Translation $`(C,u)\mapsto(C+D,u)`$ is a bijection from type $`t`$ to type $`t+1`$. The two orders of composition differ only by $`Dv_j=0`$ in the vector. `simultaneous` proves this for all shifts together. `all_words` proves the same statement for every finite word in these shifts and their inverses, with a single bijection for all words.

For shifts $`(e_i,0,0)`$, a common fixed point requires every column $`Ce_i`$ to vanish. `common_fixed` proves the equivalence with $`C=0`$. `fixedEnumeration` gives an explicit equivalence between the common fixed sheets at trace zero and a finite type of cardinality $`2^k`$. `basis_detects` rules out any such sheet at trace one. `no_conjugacy` excludes every simultaneous relabeling by transporting a common fixed point.

## The integral action also distinguishes the spaces

[MarkedNorm.lean](../research/frontier/formal/MarkedNorm.lean) treats an arbitrary finite group $`H`$ acting on a finite set $`X`$. On the integral lattice of functions on $`X`$, the norm satisfies

```math
(Na)(x)=\sum_{h\in H}a(hx)=|H_x|\sum_{y\in Hx}a(y).
```

`norm_image` proves both directions of the divisibility test. An invariant function belongs to the image precisely when its value on each orbit is divisible by the stabilizer order. For sufficiency, put the quotient on a single chosen representative of each orbit and zero elsewhere.

If $`|H|=2^{r+1}`$, every proper stabilizer has order dividing $`2^r`$. For invariant $`u,v`$, `tag_eq` proves

```math
 2^r(v-u)\in N\mathbb Z^X
 \quad\Longleftrightarrow\quad
 u(x)\equiv v(x)\pmod 2\ \text{for all }x\in X^H.
```

Every parity vector on fixed axes occurs. This counts the classes in the image of multiplication by $`2^r`$ on the norm quotient without choosing a decomposition into cyclic groups. `fixed_invariant` proves that any additive lattice isomorphism intertwining the actions preserves the number of fixed axes, even under an arbitrary bijection between the groups' underlying sets.

[MarkedIntegral.lean](../research/frontier/formal/MarkedIntegral.lean) applies this obstruction. Under $`H_t`$ the original labels have trace-zero matrices $`C`$ and the label action adds $`(C+T_t)v`$ to $`u`$. Relabeling by $`C'=C+T_t`$ puts the labels in type $`t`$, with action $`u\mapsto u+C'v`$. This is the action used in Lean. With any number $`n`$ of additional trivial axes the two fixed-axis counts are $`2^k+n`$ and $`n`$. `integral_obstruction` rules out any compatible additive lattice isomorphism for every positive $`k`$.

## The six-axis block and the divisor at two generators

For the [covering-degree argument](frontier-degrees.md), [MarkedCover.lean](../research/frontier/formal/MarkedCover.lean) checks the integral map

```math
(a,b,c,d,p,q)\longmapsto
 (a+b+p,\ c+d+p,\ a+c+q,\ b+d+q,\ a+d,\ b+c).
```

`equivariant` checks both Klein group generators, with the first four source coordinates forming a regular orbit and the two additional coordinates fixed. `exact_representatives` proves that every integer vector has a **unique** decomposition into an image vector and one of the eight representatives

```math
(\alpha+\gamma,-\gamma,\beta,0,0,0),
\qquad \alpha,\beta,\gamma\in\{0,1\}.
```

`coset_criterion` verifies that two vectors have the same residual bits precisely when their difference is in the image. This proves index eight per block. `transpose_identity` checks the transpose against the integer pairing, and `transpose_relation` expresses it using the same block with permutations on each side. `many_blocks` and `many_residues` extend either decomposition to any number $`m`$ of copies with $`8^m`$ residual choices.

For the converse, `four_paired` uses the target action on singleton and two-element orbits. The four images of a coordinate occur in equal pairs, so every signed character sum is even. Each of the eight free-orbit columns therefore contributes a factor two to every Leibniz term. `covering_divisor` assumes the character-column formula and the determinant change of basis with absolute factors $`16^2\cdot 2^2`$ and $`2^8`$. It proves $`64\mid d`$ for the original signed determinant $`d`$. The decomposition into these orbits, the basis factors, the reduction from coverings to lattice maps and the realization of covering degrees use the geometric argument.

## Verification boundary

The Lean statements cover finite permutations, the integral norm, and inequivalence of the two lattice actions. The geometric argument identifies these lattices as intrinsic translation subgroups and interprets the shifts as marked loops. The checker copies all four modules to a fresh directory, rebuilds with warnings as errors, and audits 43 declarations for dependencies outside Lean's standard axioms.

From the repository root with the prepared Mathlib v4.24.0 checkout, run

```sh
python research/frontier/formal/marked_check.py /path/to/mathlib4
```
