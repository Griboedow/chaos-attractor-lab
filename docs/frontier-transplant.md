# Sharp integral costs of matching the linear data

[Five-dimensional attractors](frontier-five.md) · [Position readings](frontier-twelve.md) · [Three-dimensional setting](frontier-three.md) · [Exact verifier](../research/frontier/transplant.py)

For distinct members of the odd-prime family, no single permutation of the sheets respects every loop. Yet one orthogonal **linear** change of coordinates intertwines all the loop permutations, all the lifted dynamics and the corresponding linear differential operators. Its entries can be taken rational. How many times must a signal be multiplied to work over the integers? The exact costs for the odd primes and for the earlier binary pair differ. They also control natural comparisons of homology over all pullbacks.

## Two exact costs for odd primes

Fix any odd prime $`p`$, threshold $`k\ge2`$ and distinct types $`t,s\in\mathbb F_p`$. A matrix between two sheet spaces will be called equivariant if it intertwines the action of every group element. Use the sheet bases and their standard inner products. Let $`A`$ be an equivariant integer matrix from type $`t`$ to type $`s`$, and $`B`$ one in reverse. Consider

```math
 BA=dI,\qquad d\in\mathbb Z_{>0}.
```

The two spaces have the same size, so this also implies $`AB=dI`$.

| Constraint | Exactly the possible integers $`d`$ | Smallest at $`p=3`$ |
| --- | --- | ---: |
| Any such pair | Positive multiples of $`p^3`$ | 27 |
| Require $`B=A^\top`$ | Squares of positive multiples of $`p^2`$ | 81 |

In particular the smallest common denominator of a rational orthogonal intertwiner is **$`p^2`$**. It is also the smallest simultaneous denominator for a rational equivariant isomorphism and its inverse, even without orthogonality. These bounds are independent of $`k`$. They concern linear maps on the full permutation lattices. They do not give the degree of a continuous map between manifolds, or the minimum for a single homology group.

## The action and the shape of an intertwiner

Let $`V=\mathbb F_p^k`$ and let $`K`$ consist of the upper triangular $`k\times k`$ matrices of trace zero. The [group in the construction](frontier-five.md) acts by

```math
 (v,w,B_0)(C,u)=(C+B_0,u+w-(C+B_0)v),
 \quad v,w,u\in V,\quad B_0\in K.
```

Here $`C`$ is upper triangular with trace the chosen type. Put $`\delta=s-t`$. Write $`T_D`$ for adding an upper triangular $`D`$ of trace $`\delta`$ to the matrix label, and $`\tau_x`$ for adding $`x`$ to the vector label.

The shifts in $`K`$ and $`V`$ with $`v=0`$ act simply transitively on each sheet space. Equivariance under them means exactly that every column uses the same offsets. Thus

```math
 A=\sum_{D,x} a_D(x) T_D\tau_x .
```

For the remaining shifts, equivariance is equivalent to

```math
 a_D(x+Dv)=a_D(x)\quad\text{for all }v.
```

Indeed interchanging translation and the group action changes the vector offset by $`Dv`$. In particular the weights at a fixed matrix offset are constant on cosets of its image. Every offset has positive rank because its trace is nonzero. The same description holds for $`B`$ with coefficients $`b_E(x)`$ at offsets of trace $`-\delta`$.

## A lower bound from two reductions

**First reduction.** Sum over vector labels, retaining the matrix offsets. This gives multiplication by convolution kernels on the additive group of upper triangular matrices. Every coefficient in each kernel is divisible by $`p`$ since each coset in the preceding condition has size $`p^{\mathrm{rank}(D)}`$. Therefore $`p^2\mid d`$. Divide both kernels by $`p`$ and reduce their integer coefficients modulo $`p`$. Denote the resulting functions by

```math
 f(D)=\frac{1}{p}\sum_x a_D(x)\pmod p,\qquad
 g(E)=\frac{1}{p}\sum_x b_E(x)\pmod p.
```

For a contradiction suppose $`p^3\nmid d`$. Then $`f*g`$ is a nonzero scalar times the point mass at zero. Only offsets of rank one can contribute to $`f,g`$. A rank-one upper triangular matrix of trace $`\delta`$ has a single nonzero diagonal entry $`\delta`$. Two nonzero diagonal entries would give an invertible two-by-two minor.

Split $`f=\sum_i f_i`$ and $`g=\sum_j g_j`$ according to the position of this diagonal entry. For $`i\ne j`$, the diagonal $`\delta(e_i-e_j)`$ of the sum determines the **ordered** pair $`(i,j)`$ because $`p`$ is odd. Hence $`f_i*g_j=0`$ for all different positions. At least one $`f_i`$ has nonzero coefficient sum since $`f*g`$ does.

Any kernel with nonzero coefficient sum $`c`$ is a unit in this convolution algebra. In characteristic $`p`$ its $`p`$-fold convolution power is $`c`$ times the point mass at zero, by the binomial identity and the exponent of the group. Consequently $`g_j=0`$ for all $`j\ne i`$. Then $`g_i=g`$ is a unit, so $`f_j=0`$ for all $`j\ne i`$ as well.

**Second reduction.** For that position take the functional $`\lambda(x)=x_i`$ and a primitive complex $`p`$-th root $`\zeta`$. In the original convolution evaluate each vector shift $`\tau_x`$ at $`\zeta^{\lambda(x)}`$, leaving matrix offsets unchanged. The coefficient at $`D`$ is

```math
 \widehat a_D=\sum_x a_D(x)\zeta^{\lambda(x)} .
```

If $`\lambda D\ne0`$, this is zero by summing a nontrivial character over each coset. Otherwise it belongs to $`p\mathbb Z[\zeta]`$ by the coset sizes. After division by $`p`$ its reduction modulo $`1-\zeta`$ is $`f(D)`$ in the latter case. This uses $`\mathbb Z[\zeta]/(1-\zeta)=\mathbb F_p`$, from evaluating the cyclotomic polynomial at one. However $`f(D)\ne0`$ requires $`D_{ii}=\delta`$, which would force $`\lambda D\ne0`$. Thus **every** coefficient of $`\widehat a/p`$ reduces to zero. The reverse kernel $`\widehat b/p`$ is also integral in this ring. Their convolution is $`d/p^2`$ times the point mass at zero. Its nonzero reduction gives the contradiction.

We have proved $`p^3\mid d`$. If $`B=A^\top`$, the common row and column sum of $`A`$ is an integer $`a`$ by the offset formula. Evaluation on the constant vector gives $`d=a^2`$. Thus $`p^4\mid d`$ in this case.

## Explicit optimal operators

All offsets in the construction below use only the first two coordinates. Set $`W=\langle e_1,e_2\rangle`$ and for any subspace $`J\le W`$ put $`N_J=\sum_{x\in J}\tau_x`$. Define

```math
 P_*=\frac{N_W}{p^2},\qquad
 P_L=\frac{N_L}{p}-P_*
 \quad\text{for each line }L\le W .
```

These are mutually orthogonal projections summing to the identity. Averaging over a subgroup projects onto the invariant vectors. Two distinct line averages multiply to the plane average. Finally each nonzero vector belongs to one line, and zero belongs to all $`p+1`$ lines.

For the line $`L_0=\langle e_1\rangle`$ take $`D_0=\delta e_1e_1^\top`$. For any other line $`L=\langle a e_1+ e_2\rangle`$ take $`D_L=\delta(a e_1+e_2)e_2^\top`$. Write $`T_L=T_{D_L}`$ and $`T_0=T_{D_0}`$. Each matrix is upper triangular of trace $`\delta`$, with image exactly its line. Hence $`T_L P_L`$ intertwines the actions, since $`P_L`$ is invariant under translation by any vector in that line. The same holds for $`T_0P_*`$. All vector translations commute with all matrix translations and are central in the action.

**Orthogonal matching.** The operator

```math
 Q=T_0(P_*+P_{L_0})+\sum_{L\ne L_0} T_LP_L
```

is an isometry on each orthogonal sector and maps it onto the corresponding target sector. Thus $`Q^\top Q=I`$ and $`p^2Q`$ is integral. Taking $`A=p^2Q`$ achieves the second minimum.

**Different maps in the two directions.** Put $`R=P_*+P_{L_0}=N_{L_0}/p`$, $`h=\tau_{e_1}`$ and

```math
 H(h)=\sum_{j=0}^{p-1}(p-1-j)h^j,\qquad
 (I-h)H(h)=pI-N_{L_0}.
```

Use

```math
\begin{aligned}
 A &=pT_0R+p\sum_{L\ne L_0} T_L(I-h)P_L,\\
 B &=p^2T_0^{-1}R+p\sum_{L\ne L_0} T_L^{-1}H(h)P_L .
\end{aligned}
```

All terms are integral. Indeed $`(I-h)N_W=0`$, while $`H(h)N_W=p(p-1)N_W/2`$ has every coefficient divisible by $`p`$. The composition on $`R`$ is $`p^3I`$. On each remaining sector $`N_{L_0}P_L=0`$, so the polynomial identity gives the same product. This proves sharpness. Integer scaling of one map, or of both in the transpose case, realizes every claimed value.

Finally if $`Q'`$ and its inverse have a common denominator $`n`$, then clearing both gives product $`n^2I`$. Thus $`p^2\mid n`$. The same lower bound on the power of $`p`$ holds if one permits arbitrary additional prime factors.

## Why the binary pair behaves differently

The [earlier binary construction](frontier-marked.md) uses exactly this action at $`p=2`$, where the two signs agree. Here the possible products for integral equivariant $`A,B`$ satisfy

```math
 BA=dI\ \text{is attainable}
 \quad\Longleftrightarrow\quad
 16\mid d
 \quad\text{or}\quad
 \big(4\mid d\ \text{and some odd prime }q\mid d
 \text{ has }q\equiv3,5\pmod 8\big).
```

In particular the minimum is **12**. Both 12 and 20 work, whereas 28 and 68 fail. For $`B=A^\top`$ the allowed products are exactly the squares of multiples of four, with minimum **16**. These are costs for the two sheet permutation modules over the reading space. The [mapping degree problem](frontier-degrees.md) uses different modules and a different group.

### Constructing the binary maps

The orthogonal construction above still works. It gives all multiples of 16 by scaling one factor. For a prime $`q\equiv3,5\pmod8`$, choose $`r=q`$ or $`-q`$ so that $`r\equiv5\pmod8`$. Set $`n=(r-1)/4`$, which is odd.

On the first two coordinates use the three trace-one matrix translations $`T_L`$ already constructed, including $`T_{L_0}=T_0`$. Let $`T_*`$ be the remaining trace-one translation supported on the upper-left two-by-two block and $`S=T_*+\sum_L T_L`$. Extend translations to all matrix labels for the calculation. The four offsets form a coset of a group of order four, and each translation is its own inverse. Thus

```math
 T_*^2=I,\qquad
 S^2=4T_* S,\qquad
 (T_*+nS)(rT_*-nS)=rI .
```

Take

```math
\begin{aligned}
 A&=2\Big(\sum_L T_LP_L+(T_*+nS)P_*\Big),\\
 B&=2\Big(r\sum_L T_LP_L+(rT_*-nS)P_*\Big).
\end{aligned}
```

They are equivariant because $`P_*`$ averages over the entire plane. They are integral since the coefficient of $`N_W/2`$ in the expanded expression for $`A`$ is $`(1+n)T_*+(n-1)\sum_L T_L`$, with even coefficients. For $`B`$ it is $`(r-n)T_*-(r+n)\sum_L T_L`$, also even. The product is $`4rI`$. If needed, negate one factor to obtain $`4qI`$.

### Necessity from second moments

As before write $`d=4r`$ with $`r`$ an integer, and suppose $`4\nmid r`$. This time keep the kernels

```math
 F(D)=\frac12\sum_x a_D(x),\qquad
 J(E)=\frac12\sum_x b_E(x)
```

over the integers, with $`F*J=r[0]`$ using $`[0]`$ for the convolution identity. Both are supported at upper triangular offsets of trace one. One kernel must have odd coefficient sum since $`4\nmid r`$. Switch the roles if necessary so that it is $`F`$. Its reduction $`f`$ modulo two is a unit by the convolution power argument. It is supported only at rank-one offsets.

For every binary functional $`\lambda`$ on the vector labels evaluate the original kernels at $`(-1)^{\lambda(x)}`$ and divide each by two to form integral $`F_\lambda,J_\lambda`$. The reduction of $`F_\lambda`$ equals $`f`$ on the offsets with $`\lambda D=0`$ and vanishes elsewhere. The analogous rule holds for $`J_\lambda`$.

The coefficient sum of $`F_\lambda`$ is odd for **every** $`\lambda`$. For odd $`r`$ this follows from $`F_\lambda*J_\lambda=r[0]`$. For even $`r`$, the reduction of $`J`$ is zero because $`f`$ is a unit. Hence $`J_\lambda`$ has all coefficients even, while $`r`$ contains only a single factor of two. This again forces the sum for $`F_\lambda`$ to be odd.

For a rank-one offset in the support write $`v(D)`$ for the unique nonzero vector in its image. Subtract the coefficient sum at each $`\lambda`$ from that at zero and reduce modulo two. Since $`\lambda D\ne0`$ exactly when $`\lambda(v(D))=1`$, we get

```math
 \sum_D f(D)v(D)=0.
```

Suppose now that every odd prime divisor of $`r`$ is $`1`$ or $`7`$ modulo eight. Every signed character sum $`\sum_D F(D)(-1)^{\ell(D)}`$ for a binary linear functional $`\ell`$ on the **matrix** labels is an odd divisor of $`r`$ by convolution. It is therefore $`\pm1`$ modulo eight.

Project $`F`$ onto any two linear coordinates $`(\ell_1,\ell_2)`$, giving four integer weights. Its four Walsh coefficients each equal a sign modulo eight. The sum of the four signs must be divisible by four by the inverse transform at zero, so there is an even number of minus signs. Any such sign pattern on $`\mathbb F_2^2`$ is a character or its negative. The inverse Walsh transform of that sign pattern is a signed point mass. Changing the coefficients by multiples of eight changes the four weights by even integers because the inverse transform divides by four. Thus the original four weights reduce to a single point mass modulo two.

It follows that the binary second moments factor for every two linear coordinates,

```math
 \sum_D f(D)\ell_1(D)\ell_2(D)
 =
 \ell_1(M)\ell_2(M),\qquad
 M=\sum_D f(D)D .
```

Write $`a(D)`$ for the column of diagonal entries. For a rank-one trace-one upper triangular $`D`$, its unique nonzero diagonal entry selects a nonzero column, so $`v(D)=D a(D)`$. Applying the second moment formula componentwise gives

```math
 0=\sum_D f(D)v(D)=M a(M).
```

This is impossible. The upper triangular $`M`$ has trace one because $`f`$ has odd coefficient sum. At the last nonzero diagonal position, the vector $`M a(M)`$ has entry one. This proves necessity.

For a transpose pair the product must again be a square $`d=a^2`$, with $`a`$ the common row sum. If $`4\nmid a`$, then $`a/2`$ is odd and $`r=(a/2)^2`$. For the binary labels each translation is its own inverse, so $`F=J`$. Each matrix Walsh coefficient of $`F`$ therefore equals $`\pm a/2`$. Multiply $`F`$ by the odd scalar $`a/2`$. Its coefficients modulo two are unchanged, and all Walsh coefficients now reduce to $`\pm1`$ modulo eight because an odd square is one modulo eight. The second-moment argument gives the same contradiction. Thus $`4\mid a`$ as claimed.

## The common divisor of the indices

A related cost is the index of the image of one full-rank integer map $`A`$. This is $`|\det A|`$, the order of its cokernel. The least positive $`d`$ for this particular $`A`$ is the **exponent** of its cokernel. Indeed $`B=d A^{-1}`$ has integer entries exactly when $`d`$ kills that cokernel, and equivariance then holds automatically.

Write $`h=p^{k(k+3)/2-1}`$ for the number of sheets. At **every prime**, the [greatest common divisor of the determinants](https://arxiv.org/pdf/2104.01956#page=5) in the sense used by Sutherland is exactly

```math
 \gcd_A |\det A|=p^h .
```

Choose origins for the two matrix labels differing by $`D_0`$. This makes $`A`$ a convolution on $`K\times V`$. Its eigenvalues are indexed by linear functionals $`\ell,\lambda`$ on the respective factors and equal

```math
 \sum_{D,x} a_D(x)\zeta^{\ell(D-D_0)+\lambda(x)}.
```

Each is in $`p\mathbb Z[\zeta]`$ by the same coset sum as before. Their product divided by $`p^h`$ is a rational algebraic integer, hence an integer. To see the exact power of $`p`$, take $`A=\sum_L T_L N_L`$. Each eigenvalue divided by $`p`$ reduces modulo $`1-\zeta`$ to the number of lines of $`W`$ killed by $`\lambda`$. That number is either one or $`p+1`$, both giving one in the residue field. Thus no higher power divides this determinant. No other prime divides every determinant because $`p^2Q`$ has absolute determinant $`p^{2h}`$.

For $`p=2,3`$ this greatest common divisor is **never attained**. Equality would force every eigenvalue divided by $`p`$ to be a unit of $`\mathbb Z[\zeta]`$. For these two primes every such unit has absolute value one, by the integer norm in $`\mathbb Z`$ or in the imaginary quadratic field. Diagonalization by the unitary Fourier transform would then give $`A^\top A=p^2I`$, contradicting the transpose bound.

## What survives a change of base

Return to the odd-prime family. Let $`Y`$ be the common base of the covers, with monodromy given by the above action through $`G`$. This includes both the closed hyperbolic position manifold and its unit tangent bundle in the [flow construction](frontier-five.md). For any continuous map $`Z\to Y`$ form the two pullbacks $`Z_t,Z_s`$. They may be disconnected.

For each singular simplex of $`Z`$, its lifts to either cover are indexed by the sheets over its first vertex. Apply $`A`$ to the coefficient vector of the lifts there, and similarly use $`B`$ in reverse. The maps are independent of a compatible choice of frames from the common principal $`G`$-cover. Taking a face either keeps the first vertex or transports it along an edge. Equivariance commutes with that transport. This constructs chain maps in both directions with compositions $`p^3I`$. The maps are natural for further pullbacks, and the same construction allows local coefficients pulled back from $`Z`$.

* On integral homology and cohomology the resulting maps have kernel and cokernel killed by $`p^3`$. All primary torsion subgroups for primes different from $`p`$ agree. Over $`\mathbb Z[1/p]`$ the chain complexes are isomorphic.
* These are module maps for the action of cohomology classes from $`Z`$ on cohomology via cup product. In the simplex formula, the base factor is the same on every lift, and restriction to the other face commutes with the map. This does not identify the full rings on the two covers.
* Over $`\mathbb Z[1/p]`$ one can instead use $`Q`$ and $`Q^\top`$. They preserve the constant vector and the sum of coefficients in the fiber. They commute with the corresponding pullback and transfer maps between the base and the covers. On closed oriented manifolds with induced orientations they preserve the integrated complementary-degree pairing. Indeed the fiber sum of the product is the standard dot product, and parallel transport along the simplex identifies the two vertex frames.

For a space whose monodromy image is smaller, better integral maps may exist. For example, on a path-connected, locally path-connected pullback base whose monodromy is generated by fewer than $`k`$ shifts the sheet sets themselves admit a common relabeling. The two sharp minima apply to the **full** group action.

### Sharpness for homology across all pullbacks

Fix **one** degree $`j\ge0`$ and either integral homology or integral cohomology. Suppose maps in both directions are required for every $`Z\to Y`$, natural under every map over $`Y`$, with compositions $`dI`$. If the base monodromy is the full action, the set of possible $`d`$ is exactly the one computed above, including the binary case.

Indeed take $`P`$ to be a point for $`j=0`$ and the oriented sphere $`S^j`$ for $`j>0`$. Use the constant map $`P\to Y`$ at the base point. Both pullbacks consist of copies of $`P`$ indexed by sheets, each contributing one generator in degree $`j`$. For a loop $`\gamma`$ at this point, map $`P\times [0,1]`$ to $`Y`$ by $`(x,u)\mapsto\gamma(u)`$. The two end inclusions induce isomorphisms on the pullbacks' groups. Comparing these isomorphisms transports the chosen generators by the loop permutation, or its inverse for cohomology. Naturality forces both integer matrices at the constant map to intertwine every permutation. This gives the lower bound. Conversely the chain construction realizes all allowed products, using the corresponding binary maps when $`p=2`$. The same argument applies to the transpose constraint if it is imposed on the sheet bases at the constant map.

## Spectra, flow and resonances

Over a Riemannian base and using the pullback metrics, apply $`Q`$ pointwise in any common covering chart to columns of real or complex functions, differential forms or sections of a bundle lifted from the base. The matrix is constant on that chart, and equivariance makes the prescription agree on overlaps. Since the charts are local isometries, this defines a unitary correspondence on square-integrable sections.

The correspondence commutes with every differential expression acting by the same base coefficients on every sheet. On closed manifolds this identifies, for example, the spectra with multiplicities of the Hodge Laplacians in every degree and of Schrödinger operators with any common smooth real potential from the base. Indeed the map and its inverse preserve the smooth eigensections, and ellipticity gives smoothness and completeness of the eigensections. A potential that varies independently between sheets is outside this assertion.

Transport along **any** base path commutes with $`Q`$. The Koopman operators of the lifted flows therefore intertwine at every time. Multiplication by a common observable from the base intertwines as well. In particular any finite composition of these linear operations agrees under the same change of basis. The normalized volumes of the two systems pair corresponding functions with the same integral since the change of basis preserves constants.

**Resonances.** For the geodesic flows restricted to the compact five-dimensional attractors, even the Pollicott–Ruelle resonances on differential forms agree degree by degree, with algebraic multiplicities and Jordan block sizes. Indeed $`Q`$ and its inverse preserve smooth forms and extend to distributional forms by the same constant local matrices. In a sufficiently high half-plane they intertwine the convergent resolvents

```math
 R(z)=i\int_0^\infty e^{iz\tau}(\phi^{-\tau})^*\,d\tau.
```

By [Dyatlov and Zworski, Propositions 3.1–3.3](https://arxiv.org/pdf/1306.4203#page=13), these continue meromorphically as operators from smooth forms to distributions, with finite-rank polar parts. Uniqueness of continuation conjugates all Laurent coefficients. The negative residue is the generalized spectral projection, and the higher principal coefficients give the powers of the nilpotent part on its range, up to sign. Their ranks determine the Jordan block sizes.

This is a signed transformation of amplitudes. Were an orthogonal such correspondence positive on nonnegative functions, its fiber matrix would be an orthogonal nonnegative matrix. Distinct columns would have disjoint support and each would have a single entry one. This would give an equivariant permutation, contradicting the joint loop test. Thus linear matching is consistent with the [stationary prediction obstruction](frontier-five.md).

## Scope and verification

[Sunada's construction](https://doi.org/10.2307/1971195) and the [transplantation argument in Sutherland's notes](https://math.mit.edu/~drew/ArithmeticEquivalenceLectureNotes.pdf) provide the spectral background. [Bartel and Page](https://doi.org/10.1112/jtopol/jtw023) prove agreement of primary torsion away from primes dividing the order of the group for general Sunada covers of closed manifolds. [Arapura, Katz, McReynolds and Solapurkar](https://arxiv.org/abs/1705.01647) construct other hyperbolic families with compatible integral cohomology. The calculations here determine the two exact integer costs for this particular action. They do not assert that the integral homology of any chosen pair of the manifolds must differ.

Run `python research/frontier/transplant.py` from the repository root. The [verifier](../research/frontier/transplant.py) uses sparse integer convolution to test all nonzero differences at primes 3, 5 and 7. It checks the trace, image invariance and both products on the active two-dimensional block. It also checks the binary constructions and independently enumerates every possible binary product through $`d=128`$ for $`k=2`$.

For that enumeration the four trace-one matrix offsets all have rank one. At each offset the weights on the two image cosets, say $`a,b`$, give $`a+b`$ and $`a-b`$ after the two surviving vector character sums are divided by two. They are arbitrary integers of matching parity. The trivial character uses all four offsets. Each of the other three characters selects exactly the offsets whose image is its kernel, partitioning them into blocks of sizes two, one and one. Within each block the matrix Walsh values for the two directions have product $`d/4`$. The enumeration tries all signed divisors, inverts the transforms and checks integrality and parity, requiring equal values in the transpose case. The proofs above have no enumeration cutoff.
