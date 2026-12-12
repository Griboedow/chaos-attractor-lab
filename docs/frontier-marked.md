# Can every observed cycle agree on two different attractors?

[Try the joint loop test](https://griboedow.github.io/research/chaos-attractor-lab/docs/frontier-marked.html#experiment) · [Lean proof of the threshold](frontier-marked-lean.md) · [Exact enumeration](../research/frontier/marked.py) · [The cost of consistent tracking](frontier-tracking.md)

Yes. Give every periodic orbit its exact record, its least period and its entire analytic return map in local sensor coordinates. **All of these data can agree on two nonhomeomorphic attractors.** The sensor sees every tangent direction. It loses only a finite choice of sheet.

There is an experiment which separates them. Start over a single reading, carry each possible state around a loop of readings, and note the permutation on return. Repeat from that same reading for several loops **with the same labels**. The first example has 16 sheets. Each loop individually matches. Two specific loops together leave **four states** unchanged on one side and **none** on the other. These are geometric transports along paths in the space of readings. They require more than passively recording another orbit.

In the interactive test a button selects a binary vector. A tile represents a matrix and all its vector labels. With the zero return shift a matrix passes if it sends every selected vector to zero. With the last-bit shift it must copy the final bit into the final coordinate and clear all others.

## The threshold

For every integer $`k\ge2`$ the construction below gives two real analytic maps on open Euclidean domains, each with a unique nonempty compact invariant set attracting a neighborhood. Both attractors are connected, topologically exact and flat in their intrinsic metrics. Every family of fewer than $`k`$ loops agrees up to **one** relabeling, including every word in these loops and their inverses. Some $`k`$ loops separate the spaces.

| Required loops | States over one reading | Dimension of attractor | Ambient dimension | Common fixed states for the basis test |
| ---: | ---: | ---: | ---: | ---: |
| 2 | 16 | 24 | 48 | 4 versus 0 |
| 3 | 256 | 275 | 550 | 8 versus 0 |
| 4 | 8,192 | 8,231 | 16,462 | 16 versus 0 |

In the [nine-dimensional pair](frontier-holonomy.md), marking a constant record with its period already separates the two spaces. Here even a bijection of **all states** preserving the records and the dynamics exists by choice. No measurable assignment can do this almost everywhere for the natural volume law. The [mapping degree formula](frontier-degrees.md) gives the first possible nonzero degree of a continuous map from one space to the other, starting at 64. The [tracking theorem](frontier-tracking.md) gives the best stationary prediction probability and the rate at which finite rules can approach consistency.

## Sheets and shifts

Work over $`V=\mathbb F_2^k`$. Let $`U`$ be the space of upper triangular matrices of size $`k`$, $`s=k(k+1)/2`$ and $`K`$ the trace-zero subspace of $`U`$. For $`t=0,1`$ put

```math
 \Omega_t=\{(C,u): C\in U,\ \mathrm{tr}(C)=t,\ u\in V\},
 \qquad D=|\Omega_t|=2^{s-1+k}.
```

Write a shift as $`g=(v,w,B)\in G=V\times V\times K`$. Use the following product and left action.

```math
\begin{aligned}
 (v,w,B)(a,b,A)&=(v+a,w+b+Ba,B+A),\\
 g(C,u)&=(C+B,u+w+(C+B)v).
\end{aligned}
```

This is the semidirect product for the shears $`(a,b)\mapsto(a,b+Ba)`$. Substitution gives the stated action. Each sheet set is transitive by taking $`v=0`$. Write $`T_0=0`$, $`T_1=e_ke_k^\top`$. The stabilizer of $`(T_t,0)`$ is

```math
 H_t=\{(v,T_tv,0):v\in V\}.
```

For fewer than $`k`$ shifts there is a nonzero row $`\lambda`$ killing their vectors $`v`$. Take its first nonzero position $`i`$. Then $`L=e_i\lambda`$ is upper triangular of trace one. Adding $`L`$ to $`C`$ changes the type and commutes with every selected shift since $`Lv=0`$. For the $`k`$ shifts $`(e_i,0,0)`$ a common fixed sheet requires $`C=0`$. Exactly $`2^k`$ choices of $`u`$ remain at type zero and none at type one. This argument and compatibility with arbitrary words are [checked in Lean](frontier-marked-lean.md).

## Which experiments succeed?

Here is a decision rule for **any number of arbitrary shifts**. Form the subgroup $`P`$ they generate. The two actions differ up to simultaneous relabeling exactly when $`P`$ contains

```math
 H_C=\{(v,Cv,0):v\in V\}
```

for at least one upper triangular $`C`$, of either trace. Indeed such a subgroup has common fixed sheets of only one type. Conversely the stabilizer in $`G`$ of any sheet is precisely such a graph. A subgroup fixing any sheet therefore lies in a graph. If proper in that graph, its projected vectors span a proper subspace and the earlier relabeling applies. In the absence of a full graph, the fixed counts agree for every subgroup of $`P`$. These counts determine the finite $`P`$-set. To see this, recover the multiplicities of transitive orbits $`P/Q`$ in decreasing order of stabilizer size, up to conjugacy. Only larger stabilizers and conjugates of $`Q`$ contribute to its fixed count, and the coefficient for $`P/Q`$ is positive.

For exactly $`k`$ shifts the projected vectors must form a basis. The $`B`$ coordinate is additive, hence it is then a linear function of the projected vector on $`P`$. Containing a graph forces this function to vanish. All the shifts now belong to the abelian subgroup with $`B=0`$, and the unique matrix taking each $`v`$ to its $`w`$ must be upper triangular. The exact fraction of ordered uniform experiments that separate the pair is

```math
 \frac{2^s\prod_{i=0}^{k-1}(2^k-2^i)}{|G|^k},
 \qquad |G|=2^{2k+s-1}.
```

At $`k=2`$ only 48 of 4,096 pairs succeed. If one chooses $`w=B=0`$ in advance, six of the sixteen ordered pairs of binary vectors succeed. Taking the two basis vectors always works.

## A free action on a flat torus

To realize these permutations as actual transports we need a common space with a free action. Use three groups of circle coordinates on a rectangular torus $`X`$.

* There is one unit-period coordinate $`x`$ per element of $`\Omega_0`$. The group permutes these axes by its action on $`\Omega_0`$.
* For each $`1\le i\le k`$ and each row $`r`$ supported in positions $`i,\ldots,k`$, use one period-two coordinate $`y_{i,r}`$. There are $`m=2^{k+1}-2`$ of them.
* Take $`s-1`$ period-two coordinates $`z`$, using any fixed binary basis of $`K`$.

For $`B_i`$ the row of $`B`$ at position $`i`$, the other two actions are

```math
 (g y)_{i,r}=y_{i,r+B_i}+w_i+rv\pmod 2,
 \qquad gz=z+B\pmod 2.
```

Composition contributes $`B_i a`$ to the shift, as required by the product. A fixed point forces $`B=0`$ by the last coordinates. Then $`r=0`$ forces $`w=0`$, and the first row forces $`v=0`$. This proves freeness. All transformations are isometries. The dimension is $`n=D+m+s-1`$.

Let $`M_t=X/H_t`$ and let $`Y=X/G`$ be the reading space. The observations $`p_t:M_t\to Y`$ are local isometries of degree $`D`$. The model for $`M_t`$ over $`Y`$ is the diagonal quotient $`(X\times\Omega_t)/G`$, by sending $`[x,gH_t]`$ to the $`H_t`$-class of $`g^{-1}x`$ (here $`x`$ denotes a whole point of $`X`$). A path from $`x`$ to $`g^{-1}x`$ projects to a based loop with permutation $`g`$. Connectedness supplies every such path.

## Why the spaces cannot be homeomorphic

The difference in the two coverings alone would not prove this. We recover an obstruction from the abstract fundamental group of each total space.

The universal cover is $`\mathbb R^n`$. In its deck group $`\Gamma_t`$, the subgroup of pure translations is the lattice $`\Lambda_t`$. The quotient is $`H_t`$, since its permutation action on the axes is faithful. Indeed $`B`$ and $`w`$ of an element fixing all labels in $`\Omega_0`$ vanish by testing $`C=0`$. A diagonal matrix with ones in any chosen pair of positions then detects any nonzero $`v`$. The pure translations are exactly the elements with finite conjugacy class. A nonidentity linear part produces infinitely many conjugates by translation along multiples of a lattice vector it moves. Thus both the lattice and the action on it by conjugation are intrinsic.

The lattice splits as the integer permutation lattice on the $`D`$ axes and $`m+s-1`$ trivial axes. Indeed a pure translation comes from the identity of $`H_t`$, hence from the original rectangular lattice. Put $`H=\Gamma_t/\Lambda_t`$ and use the finite abelian group

```math
 Q_t=\Lambda_t^H / N_H\Lambda_t,\qquad
 N_H=\sum_{h\in H}h.
```

On one orbit of axes the invariant lattice is generated by the sum of those axes. The norm of one axis equals that sum times the size of its stabilizer. Each orbit therefore contributes a cyclic group of order the stabilizer size. In particular $`\dim_{\mathbb F_2}(2^{k-1}Q_t)`$ counts singleton orbits. On the permuted axes $`H_0`$ fixes $`2^k`$ labels and $`H_1`$ fixes none, since the required matrix would have to be $`T_t`$ in $`\Omega_0`$. The other axes contribute equally. The fundamental groups cannot be isomorphic. The [integral step is formalized in Lean](frontier-marked-lean.md).

At $`k=2`$ the two norm quotients are respectively $`(\mathbb Z/4)^{12}\oplus(\mathbb Z/2)^2`$ and $`(\mathbb Z/4)^8\oplus(\mathbb Z/2)^8`$. Even the ranks of the rational fixed lattices agree. The integral action retains the difference.

## Analytic maps and the sensor

Take any odd integer $`d\ge3`$. On $`X`$ use multiplication by $`d`$. It commutes with every shift because the translations have order two. For a neighborhood add one radial coordinate per circle, each in $`(-1/4,1/4)`$. Permute them by the linear part of the corresponding shift. Write $`\widehat X`$ for this product and use

```math
 \widehat F(q,\rho)=(dq,\rho/d).
```

It descends to both domains $`\widehat X/H_t`$ and the common sensor space $`\widehat X/G`$. The observation is the natural projection. It is an analytic covering with everywhere invertible derivative in local coordinates. For a finite vector of real readings one may first encode the original circles and radii as complex polar pairs with radii $`1+\rho_j`$, writing their real coordinates as $`E`$. Output all coefficients in $`a,b`$ of

```math
 \prod_{g\in G}\big(a+\langle b,E(g(q,\rho))\rangle\big).
```

The linear factors recover the orbit uniquely. Their distinctness also makes the derivative injective. For a vanishing first variation reduce the differentiated product modulo each individual factor. All other factors are nonzero in this polynomial domain, so that factor's variation must be divisible by the factor. The variation has no $`a`$ term and is linear, hence vanishes. The local observation charts may equivalently use the intrinsic quotient coordinates.

**Euclidean domains.** Under $`H_t`$ only the $`x`$ polar pairs are permuted. The other angles form a real space modulo a full translation lattice $`L_t`$ containing the original period lattice, with quotient by that period lattice equal to $`H_t`$. Use coordinates $`b`$ in a basis of $`L_t`$, so these angles have unit periods after quotienting. The commuting involutions acting on the complex vector $`Z`$ of $`x`$ polar pairs have a common orthonormal eigenbasis. Write $`W_j`$ for its coordinates. Integer shifts $`l`$ of $`b`$ multiply $`W_j`$ by $`(-1)^{a_j\cdot l}`$ for suitable binary rows $`a_j`$. Take as Euclidean coordinates the complex numbers

```math
 (1+\rho_i^{\,b})e^{2\pi\mathrm i b_i},
 \qquad e^{\pi\mathrm i a_j\cdot b}W_j .
```

Here the base radii are carried in their original order, one for each new base coordinate. A local choice of angles recovers every variable, and changing the lift acts exactly by the required identification. These coordinates embed the quotient as an open subset of $`\mathbb R^{2n}`$ by analytic charts with analytic inverses.

**Attraction and uniqueness.** The zero section attracts at rate $`d^{-1}`$ in the product metric. Every compact set with $`F(A)=A`$ lies there by the maximum of the radial norm. On the section, every nonempty open set eventually covers it because an expanded ball covers the rectangular torus. Thus any compact invariant set attracting a neighborhood contains the whole section. For pointwise attraction the same follows by taking a dense orbit with dense tails in the neighborhood, available by exactness and the Baire theorem. The entropy is $`n\log d`$. Indeed the Lipschitz bound and a mesh of size proportional to $`d^{-j}`$ bound the entropy above. At sufficiently small fixed resolution the separation of two nearby points multiplies by $`d`$ while they stay close, by a uniform injectivity radius. Hence every length-$`j`$ dynamical ball has volume at most a constant times $`d^{-n(j-1)}`$, giving the opposite bound.

## Every orbit with its own record

A base point determines a bijection from its fiber to the fiber over the next point. In the frame of a lift $`q`$ followed by $`dq`$ the labels remain constant. If a reading has least period $`a`$, write $`d^a q=gq`$. Its lifted return is the permutation of $`g^{-1}`$. This permutation agrees up to conjugacy between the two spaces by the one-shift lemma. Every length-$`b`$ cycle of this permutation gives a length-$`ab`$ lifted cycle, with exactly the same repeated record. The local return germ in sensor coordinates is the corresponding iterate of the common map. This includes the normal directions and all derivative data in these charts.

In fact the whole directed orbit graphs match over the readings. In each weakly connected component of the base map there is at most one directed cycle. Match one fiber on that cycle by the return conjugacy, then propagate along edges in either direction by the fiber bijections. In the absence of a cycle choose one fiber arbitrarily and propagate in the same way. All finite paths are consistent since the only possible constraint comes from the cycle. This uses choice over the components. The same proof applies to the whole neighborhood. It supplies no regularity.

Uniform volume on the torus projects to invariant normalized volume on each section and the same law on readings at all times. Every Laplace spectrum on forms agrees as well. On each finite-dimensional eigenspace upstairs the multiplicity downstairs is the trace of the average over $`H_t`$. Corresponding elements $`(v,T_tv,0)`$ are conjugate across the two subgroups. For $`v\ne0`$ take an odd-trace upper triangular $`L`$ killing $`v`$ and conjugate by $`(0,0,T_1+L)`$. The zero vector gives the identity. Thus the traces agree term by term.

## Relation to earlier work

The group mechanism has a direct precedent. [Szechtman, *n-Inner Automorphisms of Finite Groups* (2003)](https://doi.org/10.1090/S0002-9939-03-06974-0) uses matrix shears of a doubled vector space. [Quinlan's account](https://maths.nuigalway.ie/~rquinlan/talks/galway.pdf) describes the connection with interpolation on proper subspaces and the [matrix dimension problem](https://www.sciencedirect.com/science/article/pii/S0024379510006142). Elementwise matching of subgroups is more than sufficient for [Sunada's covering argument](https://doi.org/10.2307/1971195). [Lauret, Miatello and Rossetti (2013)](https://ems.press/journals/rmi/articles/11950) give strongly isospectral flat examples with distinct cohomology rings.

The purpose here is to realize the threshold in analytic attracting systems, establish an intrinsic obstruction using the integral lattice, classify all joint loop tests, and quantify consistent tracking. No claim of priority for these combinations is needed for the proofs.

Run `python research/frontier/marked.py` from the repository root. It checks the full multiplication action at size two, counts all ordered pairs of probes and computes the stabilizer distributions through size five. The proof covers all sizes.
