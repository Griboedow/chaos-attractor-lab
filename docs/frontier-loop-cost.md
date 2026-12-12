# How many sheets does a joint loop test need?

[Five-dimensional flows](frontier-five.md) · [The binary construction](frontier-marked.md) · [Mapping degrees](frontier-degrees.md) · [Three-dimensional obstruction](frontier-three-limit.md) · [Finite checks](../research/frontier/loop_cost.py)

If three loops are needed to distinguish two finite covers, each reading must hide at least **30** states. If both fibers are transitive under transport and the loop permutations have central commutators, the minimum rises to **256**. Both numbers are sharp.

## Two exact minima

Take two finite coverings with the same number $`d`$ of sheets and the same base. At a fixed base point, a list of loops agrees if one bijection of the two fibers intertwines every return permutation on the list. This includes all words in these permutations and their inverses. The **threshold** $`k`$ is the length of a shortest list that fails.

Let $`G`$ be the joint image of the fundamental group in the two permutation groups. Thus each element of $`G`$ comes from a loop. A transitive fiber means that any state over the chosen reading can be carried to any other by a loop. This holds for a path-connected total space. Central commutators mean $`[G,G]\le Z(G)`$, equivalently nilpotency class at most two.

**Theorem.** For $`k\ge2`$ the minimum possible number of sheets is $`B_k(2)`$. With both fibers transitive and all commutators central, the minimum is $`D_k(2)`$. More precisely, if the least prime divisor of $`|G|`$ is prescribed to be $`p`$, the respective minima are

```math
 B_k(p)=p\prod_{i=1}^{k-1}(1+p^i),
 \qquad D_k(p)=p^{k(k+3)/2-1}.
```

Both are attained by $`p`$-groups. The odd-order columns use $`p=3`$.

| Threshold | Arbitrary fibers | Arbitrary, odd order | Transitive, central commutators | Transitive, central commutators, odd order |
| ---: | ---: | ---: | ---: | ---: |
| 2 | 6 | 12 | 16 | 81 |
| 3 | 30 | 120 | 256 | 6,561 |
| 4 | 270 | 3,360 | 8,192 | 1,594,323 |
| 5 | 4,590 | 275,520 | 524,288 | 1,162,261,467 |

The first minimum allows disconnected covers. The second applies directly to the sheet actions in the [geodesic flow construction](frontier-five.md) and [flat expanding examples](frontier-marked.md). In particular the leading term $`k^2/2`$ in the binary logarithm of the cost is unavoidable even without those group hypotheses. For transitive fibers **without** the commutator hypothesis, the first case $`k=2`$ has minimum seven by the [small-degree Gassmann classification](https://pub.math.leidenuniv.nl/~smitbde/papers/ants2002-bosma-desmit.pdf#page=3). Indeed one-loop agreement is equivalent to equality of permutation characters, since fixed counts of powers determine cycle counts. The degree-seven actions of $`\mathrm{GL}_3(\mathbb F_2)`$ on nonzero vectors and covectors are separated by the two matrices $`I+e_1e_2^\top`$ and $`I+e_1e_3^\top`$. They fix one common nonzero vector and three common nonzero covectors. For larger thresholds the two formulas bound the transitive problem with arbitrary commutators from below and above.

The proof is finite. Conversely any pair of finite actions can be realized by covers of a bouquet of circles. Use one oriented circle per generator, with a lifted edge from each sheet to its image. This realizes the cost as a statement about actual loops without imposing extra geometric or dynamical conditions.

## From failed matching to subgroup counts

Write $`X,Y`$ for the two $`G`$-sets. The numbers of common fixed points $`|X^H|`$ for all subgroups $`H\le G`$ determine $`X`$ up to isomorphism. Recover the multiplicities of the orbits $`G/H`$ in decreasing order of stabilizer size, up to conjugacy. The fixed count at $`H`$ receives contributions only from orbits with larger stabilizers or with stabilizers conjugate to $`H`$, and the coefficient of $`G/H`$ is positive.

Since matching fails, choose an inclusion-minimal subgroup $`H`$ with unequal fixed counts. Swap the fibers if necessary so that $`\delta=|X^H|-|Y^H|>0`$. Write $`r(H)`$ for its minimum number of generators. Then $`r(H)\ge k`$, since a shorter generating list would have to match. For every $`K\le H`$ define

```math
 \sum_{K\le L\le H}\mu_H(L)=\mathbf 1_{K=H},
 \qquad M(H)=\sum_{K\le H}|\mu_H(K)|.
```

Here the sum runs over individual subgroups. The difference between the numbers of points with **exact** $`H`$-stabilizer $`K`$ is $`\delta\mu_H(K)`$. Indeed summing over stabilizers containing $`K`$ gives precisely the fixed-point difference. Thus

```math
 2d\ \ge\ \delta M(H).
```

If $`H`$ has nontrivial abelianization it has a normal subgroup $`K`$ of prime index $`q`$. Its coefficient is $`-1`$. The points with exact stabilizer $`K`$ come in full orbits of size $`q`$ on both sides by normality, so $`q\mid\delta`$. We handle perfect groups, where the abelianization is trivial, by a stronger bound on $`M`$.

## How a quotient changes the subgroup sum

Let $`\pi:L\to Q=L/N`$ be a quotient of finite groups. For $`K\le L`$ put $`m_K=[N:N\cap K]`$. Group the coefficients by the image subgroup and the index inside the kernel,

```math
 c(J,m)=\sum_{\pi(K)=J,\ m_K=m}\mu_L(K).
```

Then $`c(J,m)=\mu_Q(J)c(Q,m)`$. To prove it, fix a tuple of length $`t`$ generating $`P\le Q`$. Lift its entries independently, uniformly in their fibers. The probability of generating $`L`$ is

```math
 \sum_{J\ge P}\sum_m c(J,m)m^{-t}.
```

Indeed the indicator of generating $`L`$ is the sum of $`\mu_L(K)`$ over subgroups containing the lifted entries. Each entry lands in $`K`$ with probability $`1/m_K`$ if its image belongs to $`\pi(K)`$, and zero otherwise.

For $`P<Q`$ the probability is zero. For all sufficiently large $`t`$ every $`P`$ has such a tuple, by padding with identities. The defining recursion for $`\mu_Q`$ now gives

```math
 \sum_m c(J,m)m^{-t}=\mu_Q(J)\sum_m c(Q,m)m^{-t}.
```

The coefficients agree individually. Otherwise multiply by the smallest differing $`m`$ raised to $`t`$ and let $`t`$ tend to infinity. Taking absolute values before grouping therefore gives

```math
 M(L)\ge M(Q)\sum_m|c(Q,m)|.
```

Suppose $`r(L)=r`$ and $`r(Q)=r-1`$. A generating tuple of length $`r-1`$ in $`Q`$ has no generating lift. Only $`K=L`$ contributes to $`c(Q,1)`$, so

```math
 0=1+\sum_{m>1}c(Q,m)m^{-(r-1)},
 \qquad
 M(L)\ge (1+p^{r-1})M(Q),
```

where $`p`$ is any lower bound on prime divisors of $`|L|`$, since each $`m>1`$ in the sum divides $`|L|`$.

## The universal lower bound

Let $`p`$ be the least prime divisor of $`|G|`$. We claim that for $`r=r(H)\ge2`$,

```math
 M(H)\ge \prod_{i=0}^{r-1}(1+p^i).
```

For perfect $`H`$ we prove twice this bound. This case requires $`p=2`$ by the [odd-order theorem of Feit and Thompson](https://msp.org/pjm/1963/13-3/pjm-v13-n3-p.pdf#page=3).

For $`r=2`$ there are at least $`p+1`$ maximal subgroups. Every element lies in some maximal subgroup by noncyclicity. Each such subgroup has index at least $`p`$ and they all contain the identity, so $`p`$ cannot cover the group. The coefficient at every maximal subgroup is $`-1`$ and the total signed sum is zero. Hence $`M(H)\ge2(p+1)`$.

In a nontrivial perfect finite group every proper subgroup has index at least five, since the permutation groups of smaller degree are solvable. Every maximal subgroup is self-normalizing, since a normal maximal subgroup would give a quotient of prime order. There are at least two conjugacy classes of maximal subgroups. The conjugates of any one proper subgroup $`J`$ cover at most $`1+[H:J](|J|-1)<|H|`$ elements. Thus there are at least ten maximal subgroups and $`M(H)\ge20`$.

For $`r\ge3`$, take a quotient $`L`$ of $`H`$ of smallest order still requiring $`r`$ generators. The subgroup interval above its kernel gives $`M(H)\ge M(L)`$. Choose a minimal nontrivial normal subgroup $`N`$ of $`L`$. By [Lucchini's generator theorem (1995)](https://doi.org/10.1007/BF01198079), also stated in [Damian (2003), Proposition 2.8](https://www.bdim.eu/item?fmt=pdf&id=BUMI_2003_8_6B_1_245_0#page=7),

```math
 r(L)\le\max\{2,r(L/N)+1\}.
```

For solvable groups the generator bound follows directly. Then $`N`$ is abelian, and lifts of generators of $`L/N`$ induce all of $`L`$'s conjugations on $`N`$. Adding any one nonidentity element of $`N`$ generates the rest by minimal normality.

Minimality of $`L`$ gives $`r(L/N)=r-1`$. Apply the quotient estimate and induction, noting that quotients of perfect groups remain perfect. This proves both bounds. Combined with $`2d\ge\delta M(H)`$, the divisibility of $`\delta`$ in the nonperfect case and $`r\ge k`$, it proves $`d\ge B_k(p)`$.

## Attaining the first minimum

Take $`H=\mathbb F_p^k`$. For every subgroup $`K`$ of codimension $`j`$ assign

```math
 p^{1+\binom{j}{2}-j}
```

copies of the orbit $`H/K`$ to $`X`$ for even $`j`$ and to $`Y`$ for odd $`j`$. All exponents are nonnegative. For a subgroup $`P`$ of codimension $`a`$, the fixed-count difference is $`p`$ times the value at $`z=-1`$ of

```math
 \sum_{P\le K\le H}p^{\binom{j}{2}}z^j
 =\prod_{i=0}^{a-1}(1+p^i z),\qquad j=\mathrm{codim}_H K .
```

To prove the identity, count subspaces of the dual of $`H/P`$ by dimension. A fixed hyperplane contributes each of its $`j`$-spaces and $`p^{a-1-j}`$ extensions meeting it in that space, giving the last product factor by induction. See also the [lattice calculation](frontier-degrees.md).

The difference is $`p`$ at $`H`$ and zero everywhere else. Hence restrictions to every proper subgroup are isomorphic by the fixed-count argument. A basis of $`H`$ separates the fibers. Taking $`P=0`$ and $`z=1`$ gives their combined size $`2B_k(p)`$.

## Transitive fibers with central commutators

We now prove the second bound independently. Single-loop agreement makes the kernels of the two actions equal. Their intersection is trivial in the joint image, so both actions are faithful. Write $`X=G/A`$ and $`Y=G/B`$, with left cosets, and $`Z=Z(G)`$. A central element fixing one point fixes the whole transitive fiber. Thus $`A\cap Z=B\cap Z=1`$.

Every element of $`A`$ fixes some point in $`Y`$, hence is conjugate into $`B`$, and conversely. Since $`G/Z`$ is abelian, the two stabilizers have the same image $`V`$ there. They are abelian and lift each $`v\in V`$ uniquely as $`a(v),b(v)`$. Write

```math
 b(v)=a(v)T(v),\qquad
 C_g(v)=g a(v) g^{-1}a(v)^{-1}.
```

Here $`T`$ and every $`C_g`$ are homomorphisms from $`V`$ to $`Z`$, and $`g\mapsto C_g`$ is a homomorphism, by centrality of the commutators. Use additive notation inside $`Z`$.

Take the minimal distinguishing subgroup $`H`$ from above. Since $`X^H`$ is nonempty, we may conjugate $`H`$ into $`A`$, writing it as $`a(E)`$ for $`E\le V`$. Put $`S=\{C_g|_E:g\in G\}`$ and restrict $`T`$ to $`E`$ as well. A coset $`gA`$ is fixed by $`H`$ exactly when $`C_g|_E=0`$. A coset $`gB`$ is fixed exactly when $`C_g|_E=-T`$. If both equations are soluble the counts are equal, since the homomorphism has equal-size fibers and $`|A|=|B|`$. Thus $`T\notin S`$, while on each proper subgroup of $`E`$ some element of $`S`$ agrees with $`T`$.

It follows that $`E`$ is a group of prime-power order, say a $`q`$-group. Otherwise each primary component is proper. Add the separate matches after multiplying each by an integer equal to one modulo the order of its component and zero modulo all the others. This would give $`T\in S`$.

### A linear problem forced by any such action

Let $`U=E/qE`$, $`W=\{z\in Z:qz=0\}`$ and $`e=\dim_{\mathbb F_q}U=r(E)\ge k`$. Indeed generators must span the quotient, and lifts of a spanning set generate because a finite abelian $`q`$-group equal to its own $`q`$-multiple is zero. Regard $`\mathrm{Hom}_{\mathbb F_q}(U,W)`$ as maps from $`E`$ to $`Z`$ and set

```math
 F=(T+S)\cap\mathrm{Hom}_{\mathbb F_q}(U,W).
```

For every hyperplane of $`U`$, match $`T`$ on its preimage in $`E`$. The difference factors through a quotient of order $`q`$, giving a member of $`F`$ killing that hyperplane. This makes $`F`$ a nonempty affine subspace avoiding zero. Its direction is a vector subspace because $`q`$ is prime.

Choose a linear functional equal to one on $`F`$. By the nondegenerate matrix trace pairing it has the form $`D\mapsto\mathrm{tr}(RD)`$ for some $`R:W\to U`$. This $`R`$ is onto. Otherwise choose a hyperplane containing its image and $`D\in F`$ killing that hyperplane. Then $`\mathrm{tr}(RD)=\mathrm{tr}(DR)=0`$.

Let $`M`$ be the linear span of $`RF`$ in $`\mathrm{End}(U)`$. Its trace orthogonal complement has no matrix with a nonzero eigenvalue over $`\mathbb F_q`$. Indeed for such a matrix $`B'`$, take a left eigenvector $`\lambda`$ with eigenvalue $`b\ne0`$. Some $`RD`$ kills $`\ker\lambda`$, so $`RD=u\lambda`$ with $`\lambda u=1`$ by its trace. Then $`\mathrm{tr}(B'RD)=\lambda B'u=b`$.

### Dimension bound

A linear space $`\mathcal L`$ of endomorphisms in dimension $`e`$ with no nonzero eigenvalue in the field has dimension at most $`e(e-1)/2`$. This is the [trivial-spectrum bound of Quinlan and de Seguins Pazzis](https://maths.nuigalway.ie/~rquinlan/talks/galway.pdf#page=3). Here is a proof over our finite field.

There is a nonzero $`x`$ such that $`\mathcal L`$ contains no nonzero map with image in its line. Otherwise choose $`xf_x\in\mathcal L`$ with $`f_x`$ a nonzero row for every nonzero $`x`$. Draw a directed edge $`x\to y`$ when $`f_x(y)\ne0`$. Every vertex has a successor. A shortest directed cycle $`x_i`$ has no additional edges among its vertices, since each would shorten it. The rows $`f_{x_i}`$ therefore show the cycle vectors are independent. The operator

```math
 \sum_i \frac{x_i f_{x_i}}{f_{x_i}(x_{i+1})}
```

fixes their nonzero sum, a contradiction. For the resulting $`x`$, evaluation $`\mathcal L\to U`$ has rank at most $`e-1`$ since its image omits $`x`$. Its kernel acts injectively as a space of operators on the quotient by the line of $`x`$, by the choice of $`x`$. These quotient operators still have no nonzero eigenvalue by block triangularity. Induct from dimension zero.

Consequently $`\dim M\ge e(e+1)/2`$ and $`\dim F\ge\dim M-1`$, since taking the linear span of an affine image adds at most one dimension. Surjectivity of $`R`$ gives $`|Z|\ge q^e`$. The kernel of $`G\to S`$ contains $`AZ`$ since $`A`$ is abelian. Thus

```math
 d=[G:A]\ \ge\ |Z||S|\ \ge\ q^e |F|
 \ \ge\ q^{e(e+3)/2-1}\ \ge\ D_k(p),
```

where $`q\ge p`$ since $`E`$ comes from a subgroup of $`G`$.

### Equality

The [upper triangular construction over a prime field](frontier-five.md#step-1-a-finite-experiment-over-a-prime-field) has group elements $`(v,w,B)`$ with $`v,w\in\mathbb F_p^k`$ and $`B`$ upper triangular of trace zero. The product adds the three coordinates with the extra term $`Bv'`$ in the second. Hence all commutators lie in the central second coordinate. The fibers consist of $`(C,u)`$ with $`C`$ upper triangular of prescribed trace and $`u\in\mathbb F_p^k`$. Their transitive action is

```math
 (C,u)\longmapsto(C+B,u+w-(C+B)v).
```

The degree is $`D_k(p)`$. For fewer than $`k`$ tests take a nonzero row $`\lambda`$ vanishing on all tested $`v`$ and its first nonzero index $`i`$. Adding $`e_i\lambda/\lambda_i`$ to $`C`$ matches trace zero with trace one. The $`k`$ tests $`(e_i,0,0)`$ force $`C=0`$ at a common fixed point, possible on exactly one side. This proves sharpness for every prime.

## Prior work and checks

For $`k=2`$ the elementary abelian example occurs in [Webster's work on small linearly equivalent sets, Proposition 2.7](https://arxiv.org/pdf/math/0610205#page=11). The general fixed-count method belongs to the theory of Burnside rings and [Brauer relations](https://ems.press/journals/jems/articles/12387). The quotient calculation refines the usual grouping by index in [probabilistic generation](https://msp.org/pjm/2004/215-1/pjm-v215-n1-p02-s.pdf) by retaining the individual image subgroup. [Szechtman's shear construction](https://doi.org/10.1090/S0002-9939-03-06974-0) and [Quinlan's interpolation problem](https://www.sciencedirect.com/science/article/pii/S0024379510006142) are direct precedents for the sharp transitive examples. The lower bound here first reduces arbitrary transitive actions with central commutators to a matrix problem over a prime field, including stabilizers of larger exponent. These connections do not establish priority for either minimum.

Run `python research/frontier/loop_cost.py` from the repository root. It checks subgroup sums and quotient identities in small finite groups, the unrestricted binary witnesses through five loops and ternary witnesses through three and the prime-field matrix witnesses in small dimensions. The proofs above have no enumeration cutoff.
