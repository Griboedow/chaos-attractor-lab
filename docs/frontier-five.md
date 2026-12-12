# Five dimensions, one signal and arbitrarily many hidden choices

[One scalar sensor](frontier-twelve.md) · [Integral and spectral comparisons](frontier-transplant.md) · [Flows in ordinary space](frontier-three.md) · [Prior work and scope](frontier-priority.md) · [Finite checks](../research/frontier/five.py)

A particle moves along geodesics in a closed negatively curved three-dimensional space. Its position and unit direction give five coordinates. A scalar field depending only on position can recover all five locally from twelve readings. **Even an infinite, exact record in both directions of time can leave arbitrarily many topologically different systems possible.**

The number of coordinates stays five. The complexity grows in the number of sheets of a covering. A loop test transports **every** possible state around a closed path of readings and records the permutation on return. A joint test uses the same labels for all the permutations. Such paths are controlled geometric probes, beyond passively observing one more trajectory.

## Theorem

Fix integers $`k\ge2,\ N\ge2,\ m\ge0`$. There exist at least $`N`$ pairwise nonhomeomorphic, connected, five-dimensional attracting manifolds of real analytic flows. Their dynamics have full-support mixing probability measures, positive entropy, and two expanding directions. They have the following properties simultaneously.

1. A common observed flow and a single scalar sensor on its position space give the same possible records and the same stationary law at all times. Twelve suitably timed readings embed the observed phase space. The delay map upstairs has rank five everywhere on each attractor.
2. Every periodic record, with its possible least periods, multiplicities and entire local return germs in common charts, agrees. The intrinsic Laplace spectra on forms in all degrees agree.
3. **Every** list of fewer than $`k`$ based loops admits a single matching of the sheets for the entire list, including all words and inverses. Each pair can be separated by $`k`$ loops. For a family of at least three, the exact number for a single nonadaptive list identifying every member is $`k+1`$.
4. In any stationary coupling between distinct types over the same signal with normalized Liouville first marginal, even given the full first trajectory, the probability of correctly predicting the simultaneous second state is at most $`1/p`$, for a prime $`p\ge 2^m`$. This is attained. The minimum conditional Shannon entropy is $`\log_2 p`$ bits for the whole trajectory. There is no measurable tracking map commuting with time over the signal, even almost everywhere.

For fixed $`k`$ the observed manifold, its flow, the sensor and its sampling times may stay fixed while $`N,m`$ increase. For every sufficiently large prime $`p`$ the construction gives **all $`p`$ types at once**. For a single given sensor history the number of states within each type is larger than $`p`$. The prediction bound concerns how one entire system can be matched to another.

## Step 1. A finite experiment over a prime field

Let $`V=\mathbb F_p^k`$, let $`U`$ consist of upper triangular matrices of size $`k`$, let $`s=k(k+1)/2`$ and put $`K=\ker(\mathrm{tr}:U\to\mathbb F_p)`$. Define

```math
\begin{aligned}
 G&=V\times V\times K,\\
 (v,w,B)(a,b,A)&=(v+a,w+b+Ba,B+A),\\
 \Omega_t&=\{(C,u)\in U\times V:\mathrm{tr}(C)=t\},\\
 (v,w,B)(C,u)&=(C+B,u+w-(C+B)v).
\end{aligned}
```

The product is the semidirect product by shears. Substitution verifies the action, including the minus sign for odd primes. Each action is transitive, by taking $`v=0`$, of degree $`D=p^{s-1+k}`$. At $`(C,u)`$ the stabilizer is $`H_C=\{(v,Cv,0):v\in V\}`$. Use $`T_t=t e_1 e_1^\top`$ and $`H_t=H_{T_t}`$ for the distinguished stabilizers. This extends the [binary sheet model](frontier-marked.md). The degree is [optimal](frontier-loop-cost.md) for transitive monodromy of class two with least prime divisor $`p`$.

If the $`v`$ components in a test span a proper subspace, choose a nonzero row $`\lambda`$ killing them. Let $`i`$ be the first nonzero position. For types $`t,t'`$ the common change of labels is

```math
 (C,u)\longmapsto(C+L,u),\qquad
 L=(t'-t)e_i\lambda/\lambda_i .
```

This matrix is upper triangular with trace $`t'-t`$ and kills every tested vector. The change commutes with every selected shift, hence with the entire subgroup they generate. The $`k`$ elements $`(e_i,T_te_i,0)`$ force $`C=T_t`$ for a common fixed state. They leave $`p^k`$ possibilities in type $`t`$ and none elsewhere.

### Why identifying the whole family takes one more probe

For exactly $`k`$ shifts only the case of independent vectors remains. On the subgroup $`P`$ they generate, the matrix coordinate $`B`$ is then a linear function of $`v`$, since both are additive. If that function is nonzero, every subgroup of $`P`$ fixing any label lies over its proper kernel. Hence its fixed counts agree on all types, by the change above. If the function vanishes identically, $`P`$ is the graph of a linear map from $`v`$ to $`w`$. Every proper subgroup again has matching fixed counts. The full graph can fix a label in at most one type, according to the matrix and its trace.

Fixed counts for **all subgroups** determine a finite permutation action. Recover the multiplicity of each orbit $`P/Q`$ in decreasing order of stabilizer size, up to conjugacy. Only larger stabilizers and conjugates of $`Q`$ contribute to its fixed count and the diagonal coefficient is positive. Thus $`k`$ loops split the types into at most two classes, one of them a singleton if a split occurs. With $`k+1`$ tests take $`(e_i,0,0)`$ and $`(0,e_1,0)`$. Their words include every distinguishing list above by taking powers of the last test. This uses the prime field. It establishes both bounds, independent of geometry.

## Step 2. A fixed hyperbolic base for all large primes

We give details of the choice of base. A collection of abstractly different coverings need not have different total spaces.

Use [Belolipetsky and Lubotzky, *Finite Groups and Hyperbolic Manifolds*](https://arxiv.org/pdf/math/0406607), Proposition 4.1, the **trivial finite group** case at the end of the proof of Theorem 3.1, and Remark 5.3. We need the following consequence in dimension three. There is a torsion-free orientation-preserving cocompact lattice $`\Theta`$ whose full commensurator $`\Gamma`$ has finite index over it, with

```math
 N_\Gamma(\Theta)=\Theta,\qquad
 \Theta\twoheadrightarrow F_r,\quad r\ge 2k+s-1.
```

Here the commensurator consists of isometries conjugating the lattice to a commensurable one. To see the rank assertion in the cited proof, use their notation. They start with a maximal nonarithmetic lattice $`\Gamma`$ equal to the full commensurator and a finite-index normal subgroup $`\Delta`$ with a nonabelian free quotient $`\Delta/M`$. Their trivial-group construction chooses $`A/M`$ of arbitrarily large finite index in that free quotient, with $`N_\Gamma(A)=AC`$. They set $`\Theta=AC`$, with $`C`$ normal in the containing group $`D`$, $`C\cap\Delta=M`$, $`\Theta\cap\Delta=A`$, and prove $`N_\Gamma(\Theta)=\Theta`$. Thus $`\Theta/C\simeq A/M`$, whose rank grows by the finite-index formula for free groups. Proposition 4.1 and Remark 5.3 give freedom from torsion and orientation preservation. Commensurators agree under finite index. This is an existence argument, with no numerical estimate of the base volume.

Fix this $`\Theta`$ once and write $`c=[\Gamma:\Theta]`$. For any odd prime $`p>c`$, map $`\Theta`$ onto $`G`$ by sending free generators to the coordinate bases of the three factors, with any spare generators sent to the identity. Denote the map by $`\eta`$, its kernel by $`J`$, and put $`\Theta_t=\eta^{-1}(H_t)`$. The closed hyperbolic manifolds of curvature $`-1`$ are

```math
 X=J\backslash\mathbb H^3\longrightarrow M_t=\Theta_t\backslash\mathbb H^3
 \longrightarrow M=\Theta\backslash\mathbb H^3 .
```

If two intermediate manifolds were isometric, a lift $`\gamma`$ would conjugate $`\Theta_t`$ onto $`\Theta_{t'}`$. Such a $`\gamma`$ belongs to $`\Gamma`$. Then $`\Theta\cap\gamma\Theta\gamma^{-1}`$ contains $`\Theta_{t'}`$, so its index in $`\Theta`$ divides $`D`$, a power of $`p`$. That index is at most $`c`$, hence one. Equal covolumes give equality of the lattices. The normalizer condition puts $`\gamma`$ in $`\Theta`$. This would make $`H_t,H_{t'}`$ conjugate in $`G`$, impossible by the joint test for $`t\ne t'`$.

By [Mostow rigidity](https://people.dm.unipi.it/martelli/Geometric_topology.pdf) (section 13.3 in the linked text), the fundamental groups of these manifolds are pairwise nonisomorphic. Passing to each unit tangent bundle $`SM_t`$ leaves the fundamental group unchanged since the fiber is a simply connected two-sphere. This proves intrinsic topological separation of the five-dimensional attractors.

## Step 3. Flow and attraction

Let $`\phi^t`$ denote unit speed geodesic flow on any of these unit tangent bundles. On the six-dimensional manifold $`SM_t\times\mathbb R`$ take the flow

```math
 (v,r)\longmapsto(\phi^\tau v,e^{-2\tau}r).
```

The zero section is invariant with equality and attracts all bounded sets uniformly. Its inclusion in any compact invariant set attracting a neighborhood of it follows from surjectivity. In fact it is the only nonempty compact invariant set attracting a neighborhood in this domain. Boundedness in negative time forces any compact invariant set into the zero section. Every relatively open subset there contains a point with dense forward tails by full-support ergodicity. An attracting closed subset must therefore be the whole section.

The geodesic flow is Anosov and mixing for normalized Liouville volume by the classical negative-curvature theorem, also on the connected regular cover $`SX`$. See [Wilkinson, lectures on negative curvature](https://math.uchicago.edu/~wilkinso/papers/GDRFinalDraft6-4-2026.pdf), section 2.4, and [Liverani, *On contact Anosov flows*](https://annals.math.princeton.edu/wp-content/uploads/annals-v159-n3-p06.pdf). The perpendicular Jacobi equation in a parallel frame is $`Y''=Y`$. The two perpendicular directions each contribute exponents $`+1,-1`$. Together with the flow direction and the transverse scalar the list is $`1,1,0,-1,-1,-2`$. The entropy per unit time for Liouville volume is two by the smooth entropy formula. The same number bounds every invariant probability from above by the positive exponent bound, so is also the topological entropy on the compact attractor.

The projection $`SM_t\to SM`$ is a covering of degree $`D`$. Every group element is realized by a loop of readings since $`SX`$ is connected. The inverse convention for based transport is harmless by reversing the paths. The loop bound concerns genuine paths in $`SM`$, including after embedding it in the space of delay records. For $`k=1`$ a pairwise difference of single loops would contradict the requested agreement of all marked geodesics: every nontrivial free homotopy class on $`M`$ has a closed geodesic (possibly an iterate, for which matching the primitive permutation matches every power) and the sphere fiber leaves the fundamental group unchanged. The theorem covers any requested lower bound of zero or one by taking $`k=2`$.

### Every trajectory and every periodic return

Use the [position sensor theorem](frontier-twelve.md) on $`M`$, then pull that field back to all covers. This is generic on the **base**. Arbitrary independent perturbations upstairs need not preserve the agreement. The sensor is on the attractor. The normal coordinate can be recorded separately in neighborhoods. Observing the full base state already leaves every lift possible. The projected flow preserves the same normalized measure, so all stationary finite-dimensional distributions agree.

For a base periodic orbit of least period $`T`$, its permutation on a fiber is a single group action. The sheet change intertwines it across types. Each cycle of length $`j`$ produces exactly one lifted orbit of least period $`jT`$. By local projection to the base its return germ is the same time map there, or the same Poincaré map on a lifted section. This includes the normal coordinate. For nonperiodic orbits choose a labeling once over one point and transport it in both time directions. Together these choices match all trajectories, with no measurability guarantee. Pullbacks of base operators, including Laplacians in the intrinsic Sasaki metrics, are treated in the [transplantation argument](frontier-transplant.md).

## Step 4. Exact information loss

Use any two types $`t\ne t'`$. A stationary coupling means an invariant probability for the simultaneous flow, supported on equal sensor records and with normalized Liouville first marginal. Equal records force equal base states. A pair can be represented by $`(q,a)`$ with $`q\in SX`$ and $`a\in\Omega_{t'}`$, up to the diagonal action of $`H_t`$. The first state is the class of $`q`$, the second the label $`a`$ in that frame. Time acts on $`q`$ alone.

Lift the law uniformly over these representatives. Time permutes representatives bijectively and the $`SX`$ marginal is normalized Liouville measure. Conditioning on any positive-mass label gives an invariant probability. Its mixture over labels equals the ergodic marginal, so each conditional law equals that marginal. The lifted law therefore factors as volume times an $`H_t`$-invariant label distribution. Every such distribution descends and yields the correct second volume marginal as well.

At $`(C,u)`$ the possible shifts by $`H_t`$ form $`\mathrm{im}(T_t-C)`$. The orbit size is $`p^{\mathrm{rank}(T_t-C)}`$. The trace difference forces rank at least one, attained at $`C=T_{t'}`$. Thus every conditional atom has mass at most $`1/p`$. The uniform law on a smallest orbit attains both bounds using a measurable choice of frame, available from finitely many local sections. The two-sided first trajectory contains exactly the same information as the first state since the flow is invertible. This proves the claimed bit cost and excludes a measurable graph joining. Given only the recovered base state, all $`D`$ labels are equally likely under volume, so that different prediction task has success $`1/D`$.

## What is verified

The geometric existence argument uses the stated external theorems. The [finite checker](../research/frontier/five.py) verifies the signed actions, orbit sizes and tests at small primes, including the difference between pairwise and simultaneous identification. The [previous Lean development](frontier-marked-lean.md) concerns the binary case. The results here are mathematical proofs with finite consistency tests. The realization in [three Euclidean coordinates](frontier-three.md) uses different topology and dynamics.
