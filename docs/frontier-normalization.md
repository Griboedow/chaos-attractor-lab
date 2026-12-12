# The boundary between finite and infinite ambiguity

[Observability](frontier-observability.md) · [Classification for covers](frontier-finite.md) · [Thin attractors](frontier-thin.md) · [Integer checks](../research/frontier/normalization.py)

Suppose that every periodic signal comes with the **set** of least periods of its possible physical realizations. How many different attractors can explain the data? The answer changes even when every signal has at most two realizations.

| Observation | Consequence |
| --- | --- |
| The full recording distinguishes sufficiently close states | Only finitely many models up to conjugacy over the recordings. The number of states giving one recording may vary. |
| At most two states per recording, almost surely only one, with the same marked sets of periods | Countably many pairwise nonhomeomorphic mixing hyperbolic attractors can fit the data. A common finite window of equally spaced readings already gives the full information in the signal. |

In the second row there is a model in which **every** signal has exactly one realization. Each alternative has extra pairs. They occur on a dense set of probability zero. Even the stationary signal law, a prescribed positive entropy and a prescribed Hausdorff dimension strictly between two and three can agree in all models. The multiplicities of some periodic orbits do change.

## 1. Models and data

Take a compact, locally maximal hyperbolic set $`X`$ of a smooth flow $`\phi`$, with no equilibria and with a dense forward orbit. A model includes a continuous surjection $`\pi:X\to Y`$ onto a compact metric flow with $`\pi\phi_t=\psi_t\pi`$. Think of $`\pi(x)`$ as the scalar recording at all real times with its time origin retained, in the topology of uniform convergence on compact time intervals. The shift of recordings is then $`\psi`$. We require no hyperbolicity of $`Y`$. Two models are equivalent if a time-preserving conjugacy carries each state to one with the same recording.

Suppose first that $`\pi`$ is locally injective on the set. This holds, for example, if near every point some finite set of delay measurements has full ambient differential rank. The particular delays may depend on the point. By compactness, distinct points in any one fiber are at least a common $`s>0`$ apart. The converse follows by taking small balls. The fibers are finite and bounded in size. The observed flow has no fixed points since their finite fibers could contain only equilibria.

A periodic recording of least period $`T`$ gives a permutation by flowing for time $`T`$ in its fiber. The possible least periods divided by $`T`$ are precisely the lengths of its cycles. We may record just the **order**, the least common multiple of the lengths. This is equivalent to asking at which multiples of $`T`$ every state returns to itself.

**Theorem.** Fix the observed flow, one reference model and a nonempty open subset of the observed flow. Compare locally injective models for which the marked orders agree with the reference on all periodic orbits meeting this open subset.

**Normalization.** There is a common compact metric flow $`B`$ and a locally injective factor $`r:B\to Y`$, one-to-one over a dense invariant open set. Every model factors as

```math
 X_i \ \xrightarrow{\ p_i\ }\ B\ \xrightarrow{\ r\ }\ Y
```

where $`p_i`$ is a connected finite cover of degree $`d_i=\min_y|\pi_i^{-1}(y)|`$. This factorization is canonical over $`Y`$ and needs **no** agreement of periods.

**Finiteness.** With the marked orders fixed as above, a single finite group $`G`$ of permutations of $`d_0`$ letters controls all possibilities, where zero denotes the reference model. Different equivalence classes give different conjugacy classes of core-free subgroups $`H\le G`$. Here core-free means that the intersection of all conjugates is trivial. In particular

```math
 |\pi_i^{-1}(y)|=[G:H]\,|r^{-1}(y)|,\qquad
 [G:H]\le |G|\le d_0! .
```

**Exhaustion.** The classification is exact for connected finite covers of $`B`$ composed with $`r`$. Every core-free subgroup works for orders. To require the same sets of periods instead, retain precisely the classes for which every group element acting on $`G/H`$ has the same set of cycle lengths as in the reference. These tests force agreement on **all** periodic signals, even those outside the open subset or with extra preimages. The maximal degree for orders is attained by the regular action in the abstract covering class. No realization in a specified ambient dimension is asserted for an arbitrary subgroup.

In particular, when the reference is one-to-one over even **one** recording, all locally injective competitors with the same marked orders are equivalent to it. This conclusion applies even if some other recordings have many realizations.

## 2. The canonical intermediate flow

Let $`d`$ be the minimum fiber size of one model. The set $`U`$ of recordings with this size is invariant and open. Indeed limits of fibers cannot lose points by coalescence because of the separation $`s`$. At a minimum fiber take disjoint neighborhoods of the $`d`$ states, each of diameter less than $`s`$. All nearby preimages must be inside these neighborhoods by compactness, with one in each by minimality. The local inverses are continuous, again by compactness using smaller neighborhoods. In particular the entire fiber depends continuously on the recording in $`U`$ for Hausdorff distance.

The subset $`D\subset Y`$ of recordings with dense positive and negative tails is dense and lies in every such $`U`$. Indeed the image of a dense forward orbit is dense. Every tail is dense since time maps are onto. Dense visits between any two open sets at arbitrarily late positive times follow, and reversing the two sets gives the corresponding negative visits. Apply the Baire theorem to visits to a countable base in both time directions. Each dense orbit meets $`U`$ and then lies in it. The same argument on each $`X_i`$ shows that $`\pi_i^{-1}D`$ is dense.

For $`y\in D`$ write $`A_i(y)=\pi_i^{-1}(y)`$. Take the closure $`B_i`$ of these sets in the Hausdorff metric on nonempty compact subsets of $`X_i`$. Each limit consists of exactly $`d_i`$ points in a single fiber, by compactness and separation. The flow on subsets is continuous. Mapping each limit to the common recording of its members is a continuous factor.

### A uniform comparison

For **any** two models $`i,j`$, including $`i=j`$, we claim that

```math
 x,x'\in \pi_i^{-1}D,\quad
 d_{X_i}(x,x')\longrightarrow0
 \quad\Longrightarrow\quad
 d_{\rm H}\big(A_j(\pi_i x),A_j(\pi_i x')\big)\longrightarrow0 .
```

Here are the details. Fix a small $`\epsilon>0`$ with $`2\epsilon\lt s_j`$. On the compact set of pairs of points in $`X_j`$ at distance between $`\epsilon`$ and $`2\epsilon`$ the distance between their recordings has a positive minimum if the set is nonempty. Thus for some $`\delta>0`$ recordings closer than $`\delta`$ preclude these intermediate distances. As long as two recordings stay this close, any lifts starting closer than $`\epsilon`$ stay closer than $`\epsilon`$ in either time direction by continuity.

Decrease $`\delta`$ so that within $`\delta`$ of a fixed smaller open patch inside $`U_j`$ the two fibers can be matched within $`\epsilon`$ whenever one recording is in the patch and the other within $`\delta`$ of it. This follows by the local inverses around a single minimum fiber.

For sufficiently close $`x,x'`$, take a point $`w`$ in the local product of the unstable plaque of the first and the stable plaque of the second, allowing a small time shift. Its negative half-orbit stays close to that of $`x`$, and its positive half-orbit stays close to that of $`x'`$, closely enough that both comparisons project within $`\delta`$. This is the [local product structure of hyperbolic sets](https://www.ms.u-tokyo.ac.jp/publication/docs/lecturenotes16-hasselblatt.pdf#page=300). Local maximality keeps $`w`$ in the set. The uniformly small time correction is absorbed by uniform continuity of short flow segments.

In the past, $`\pi_i x`$ visits the chosen patch. At that time the fiber in model $`j`$ for the recording of $`w`$ has exactly $`d_j`$ points and matches that for $`x`$ within $`\epsilon`$. Follow this matching forward to time zero. By the excluded intermediate distances every pair stays close. In the future use a visit by $`\pi_i x'`$ and follow the matching backward. Both comparisons use the same whole fiber for $`w`$ at zero, even though its recording need not be in $`D`$. This gives the bound $`2\epsilon`$ and proves the claim.

### Extension and uniqueness

When $`i=j`$ the comparison extends $`x\mapsto A_i(\pi_i x)`$ uniquely to a continuous surjection $`p_i:X_i\to B_i`$. Its fiber over $`A`$ is exactly $`A`$. Indeed approximate $`x`$ from $`\pi_i^{-1}D`$ to see $`x\in p_i(x)`$. Conversely any $`x\in A`$ is a limit of members of the approximating sets, giving $`p_i(x)=A`$. Thus $`p_i`$ is a finite covering by the constant count and uniform separation. Its total space is connected as the closure of a single flow orbit.

For general $`i,j`$ the comparison shows that $`A_i(y)\mapsto A_j(y)`$ is uniformly continuous. Choose close representatives whenever two sets are close. Interchanging the indices gives the same for the inverse. The unique extensions are inverse homeomorphisms intertwining the flows and the maps to $`Y`$. They are compatible for every triple of models by density. Identify these spaces as $`B`$.

The induced map $`r:B\to Y`$ is locally injective. For example, two different blocks in one original fiber are disjoint and at Hausdorff distance at least $`s_i`$. It is one-to-one over $`U_i`$ and indeed the minimum locus $`U_i`$ is the same in all models. Denote it by $`U`$. Because $`r`$ is one-to-one over $`D`$, every conjugacy over the recordings must also be over $`B`$, by continuity from the dense subset. More generally, if $`\pi_i`$ is factored through another finite covering followed by a map one-to-one over $`D`$, sending each intermediate point to its whole covering fiber identifies that intermediate space with $`B`$. Here we use compactness, continuity of covering fibers, and density of $`\pi_i^{-1}D`$.

**An intrinsic interpretation.** In this hyperbolic setting local injectivity of a finite-to-one recording is equivalent to the absence of distinct states with the same recording that approach one another asymptotically in either time direction. One direction is uniform separation. For the other, the observed flow has a positive lower bound for nonzero periods. Otherwise take a converging subsequence of points with periods tending to zero. Approximating each real time by multiples of those periods shows that the limit is fixed.

Choose a small time tolerance strictly below this lower bound. By expansivity of the hyperbolic flow, any distinct equal-record pair must reach some fixed positive separation in forward or backward time. Otherwise the two points would differ by a time shift smaller than the tolerance, impossible for equal recordings. If local injectivity fails, start with distinct equal-record pairs approaching one another. Follow each until it first reaches a small fixed separation, passing to a subsequence with the same time direction. These first hitting times tend to infinity in absolute value by uniform continuity on bounded intervals. The limiting pair at the hitting times has equal recordings, is distinct, and stays close on an entire half-line. Take the separation strictly below the expansivity threshold chosen above. Every accumulation pair at the infinite end of the half-line then stays within that threshold for all real times and has equal recordings. It must lie on the diagonal. Compactness gives convergence of the distance to zero in this direction.

## 3. From marked periods to the complete list

We verify the steps needed to use the [finite group classification](frontier-finite.md#finiteness-and-a-common-group) even when neither $`Y`$ nor $`B`$ was given as a hyperbolic set.

First, the flow on $`B`$ is expansive with the time-change convention. To compare two sufficiently close orbits with an increasing reparametrization fixing zero, choose nearby lifts through the reference covering $`p_0`$. They remain close for all times by the same excluded intermediate distances, now for $`p_0`$. Expansivity upstairs gives a small time shift, which projects down. This also applies without reparametrization.

Next consider loop chains on $`B`$ built of forward segments of duration between one and two followed by short jumps. Fix the base point over a recording in $`U`$ and in the specified open test set. Such a point exists by density. Repeat a nonempty loop chain in both directions. Lift its segments to $`X_0`$, matching lifts by proximity at every jump, including when moving backward. Matching is uniform for small jumps by compactness of the finite cover. One circuit can change the lift. The resulting infinite chain nevertheless has arbitrarily small jumps as the original tolerance decreases. The [flow shadowing theorem](https://www.ms.u-tokyo.ac.jp/publication/docs/lecturenotes16-hasselblatt.pdf#page=268) gives a tracing orbit upstairs with time change arbitrarily close to unit speed. It projects to a tracing orbit $`\phi^B_{\tau(t)}z`$ on $`B`$.

For chain period $`L`$, the traces at $`t`$ and $`t+L`$ stay uniformly close. Expansivity on $`B`$ gives $`\phi^B_{\tau(L)}z=\phi^B_a z`$ with $`|a|`$ small, taking $`\tau(0)=0`$. This closes after **one circuit** with positive time $`\tau(L)-a`$. The periodic orbit meets $`r^{-1}(U)`$ above the test set. Its recording has the same primitive period, since the intermediate point there is uniquely determined by the recording. On any fixed finite list of covers of $`B`$, closeness of segments, composition of sufficiently short matches, and the short final correction identify the chain permutations with those of this return. The [detailed transport argument](frontier-finite.md#why-periodic-tests-constrain-every-sufficiently-small-jump) uses only local covering charts. Taking powers of the primitive return uses only its order or its set of cycle lengths, respectively.

It follows that the [chain group and frame construction](frontier-finite.md#realizing-every-admissible-subgroup) applies verbatim on $`B`$. In brief, the permutations of sufficiently small loop chains on a reference fiber stabilize to a group $`G`$. In a comparison of two covers with identical marked orders, the permutation is the identity on the reference exactly when it is on the other cover, by the preceding closing proof. The joint group is therefore the graph of an isomorphism. The competing action of $`G`$ is faithful. Connectedness makes the action transitive since orbits of labels transport to open-and-closed parts of the cover. Equivariant bijections transport to isomorphisms by appending common return chains. Conversely the reachable reference frames form a connected principal $`G`$-cover, and quotienting by $`H`$ gives the desired action on $`G/H`$. A connected finite cover here is itself transitive. Indeed sufficiently small chains connect any two lifts by transitivity of the chain permutations and existence of base chains in both directions. Close such a chain by appending a return, then shadow down on $`B`$ and match a lift along the finite chain. This produces a true positive-time passage between any two prescribed open sets upstairs.

For completeness, consider an arbitrary periodic signal of primitive period $`T`$, possibly outside $`U`$. Decompose its $`r`$-fiber into cycles of lengths $`a_1,\ldots,a_m`$ under time $`T`$. The return after $`a_jT`$ at one point of the $`j`$th cycle gives a group element $`g_j`$ in a reachable frame. The possible normalized periods and the order on the whole fiber are

```math
 \bigcup_{j=1}^m a_j\,\mathrm{Lengths}(g_j\mid G/H),
 \qquad
 \mathrm{lcm}_{1\le j\le m}\big(a_j\,\mathrm{ord}(g_j)\big).
```

The second formula uses faithfulness. These expressions prove the claimed extension to every signal, and the same reasoning works for cycle multisets if multiplicities are specified. The observed exceptional identifications do not require new subgroup tests.

## 4. A counterexample with at most two states per recording

**Theorem.** For any $`2\lt d\lt3`$ and $`h>0`$ there is a countable family $`\mathcal A_n`$, $`n=0,1,\ldots`$, of connected mixing hyperbolic attractors of smooth autonomous flows in ordinary three-space, all with Hausdorff and box dimension $`d`$ and entropy $`h`$ per time unit. A smooth scalar observation on each has these properties.

- A fixed finite list of equally spaced samples determines the complete past and future signal. All models give the same possible signals and the same stationary law under their mixing physical probabilities.
- Every recording has one or two realizations, with just one almost surely. Model zero has exactly one everywhere. In every other model the two-state recordings are dense.
- Every periodic signal of least period $`T`$ lifts only to orbits of least period $`T`$, including at all exceptional recordings. Thus all marked orders are one. The smooth Poincaré return maps and time germs agree up to a common local coordinate change for each comparison, ignoring multiplicity.
- The first rational Čech Betti number of $`\mathcal A_n`$ is $`4+n`$. In particular these attractors are pairwise nonhomeomorphic.

The models can share one smooth field and one smooth scalar function by placing them in a locally finite collection of disjoint balls. No bounded common trapping region is required. The construction splits selected unstable leaves into pairs without changing the period of any signal.

### The family of surface maps

Use the [pillowcase model](frontier-plykin.md#a-pure-lift-of-a-hyperbolic-mapping-class) on the torus modulo negation, with the torus automorphism

```math
 M=\begin{pmatrix}113&4\\28&1\end{pmatrix}^{r},
 \qquad \lambda=(57+\sqrt{57^2-1})^r,\qquad \mu=1/\lambda .
```

Choose the positive integer $`r`$ large enough that for $`\kappa=\lambda^{-1/(d-2)}`$ the ratio $`\theta=\kappa/\mu`$ is at most $`1/2`$.

All four half-lattice points are fixed. Choose one primitive torus orbit for each odd prime period $`p`$. Indeed the number of fixed points of $`M^p`$ is $`|\det(M^p-I)|=\lambda^p+\mu^p-2`$, larger than the fixed point count of $`M`$. Each chosen orbit is disjoint from its negative. Otherwise negation on the orbit would be a cyclic shift of order dividing two, hence the identity by oddness, forcing half-lattice points. It therefore descends with the same period and **positive** return on the two local stable directions.

Let $`E_n`$ on the torus contain the four half-lattice points and the first $`n`$ selected orbits together with their negatives. Make every point of $`E_n`$ a source for the appropriate iterate. We refine the [torus construction](frontier-plykin.md#making-an-attracting-set-on-the-sphere) so the *exact* stable derivative at all attracted states is $`\kappa`$. This also controls the full local return maps.

Use linear eigencoordinates $`(s,u)`$, stable first. Write $`D_a`$ for the union of open disks of radius $`a`$ about the centers. Use the cited torus modification $`F`$ with scale $`\epsilon`$ at every center, with disjoint supports and identical weights on each orbit and its negative. In coordinates relative to the successive centers, $`F`$ acts by scalar dilation $`\lambda`$ on $`D_{\epsilon/4}`$, moves points from their linear images along stable lines only and has everywhere positive stable derivative. Let $`F_*`$ be the same modification with scale so small that its supports are contained in $`D_\epsilon`$. On $`D_{\epsilon/4}`$ its stable component has the sign of $`s`$, by strict monotonicity and vanishing on $`s=0`$.

Use the [smoothed midpoint map](frontier-plykin.md#prescribing-the-hausdorff-dimension) $`\bar J`$ for these centers. It has nonnegative stable derivative, is the identity near $`\overline{D_\epsilon}`$ and has zero stable derivative outside $`D_{3\epsilon}`$. The construction uses only disjoint charts, density of stable lines and a finite nonempty invariant set of centers. On the plane combine the natural lifts by

```math
 F_n=(1-\theta)F\circ\bar J+\theta F_*.
```

Each summand before weighting differs from $`M`$ by bounded, lattice-periodic, odd stable displacement, so this expression descends and commutes with negation. It has positive stable derivative and the same unstable coordinate as $`M`$, hence is a diffeomorphism by degree one. Near the centers it is scalar dilation by $`\lambda`$ in the indicated charts, so it descends smoothly to the sphere also at the four branch points.

Choose $`\epsilon`$ small enough for all these chart comparisons including the images on $`D_{\epsilon/4}`$. On this disk the image radius measured from the next center is at least $`(1-\theta)\lambda`$ times the original radius. The boundary maps outside radius $`3\epsilon`$ since $`\lambda>24`$. As the map is a homeomorphism taking center to center, the whole inverse image of the corresponding closed disk of radius $`3\epsilon`$ lies inside the disk of radius $`\epsilon/4`$. There the inverse contracts radial distance and eventually reaches the region of scalar dilation. Consequently for $`K=\mathbb T^2\setminus D_\epsilon`$,

```math
 F_n(K)\subset\mathbb T^2\setminus\overline{D_{3\epsilon}},
 \qquad
 \partial_s (F_n)_s=\theta\mu=\kappa
 \quad\text{outside }D_{3\epsilon}.
```

Thus $`K_n=\bigcap_{j\ge0}F_n^jK`$ is a connected hyperbolic page attractor by the [triangular derivative argument](frontier-plykin.md#making-an-attracting-set-on-the-sphere). Its complement consists of backward source basins.

Recall from the [bounded collapse proof](frontier-thin-model.md#a-bounded-collapse-to-the-affine-system) that

```math
 H_n=\lim_{j\to\infty}M^jF_n^{-j},\qquad H_nF_n=MH_n .
```

Each $`H_n`$ has a lift to the plane of the form $`(s,u)\mapsto (h_n(s,u),u)`$, commuting with lattice translations. Indeed choose the lift of $`F_n`$ differing from $`M`$ by bounded stable displacement. The telescoping differences for the lifted limit are bounded by a constant times $`\mu^j`$, so the limiting stable displacement is continuous and bounded. On a given horizontal line $`u=\text{constant}`$ the collapse is a nondecreasing surjection, with point or closed interval fibers.

The nondegenerate interval fibers occur precisely over the unstable lines through lifts of $`E_n`$. Their interiors are in backward source basins and their two endpoints in the lift of $`K_n`$. To recall why every point of such a line is covered by this description, a sufficiently large negative iterate under $`M`$ takes the target into an unstable diameter of a sufficiently small source disk on which the map is scalar dilation. There the collapse is projection along the stable direction, and the interval in the disk has positive length. Transport forward by $`F_n`$. Conversely any nondegenerate interval fiber meets a backward basin, since backward iterates of an entire stable interval in $`K_n`$ would have unbounded length within bounded fibers. The basin in this fiber is a single open interval by pulling two basin points back into source disks with the same projected value. All these assertions hold also on the lifted plane. Distinct lifts of marked points have different unstable lines by irrational slope and rationality of the centers.

### Retain the old splits and forget the new ones

We will retain the splits at the original four centers by mapping to the **first modified attractor**. This choice will allow smooth scalar observations in all the models.

For $`x\in K_n`$ work upstairs in the plane and let $`q=H_n x`$. If $`H_0^{-1}(q)`$ is a singleton, take it as the image of $`x`$. Otherwise $`q`$ lies on an old unstable line and both collapses have interval fibers. Match the left endpoint to the left endpoint, and the right to the right in stable order. This prescription commutes with lattice translations and negation. It intertwines $`F_n`$ and $`F_0`$ by monotonicity on stable lines and the collapse equations.

Here is a continuity check at an old split, where an arbitrary choice of inverse would fail. Suppose $`x_i\to x`$ on the lifted attracting set and $`q_i=H_n x_i\to q`$. All images in model zero are bounded by the displacement bound, and any limit lies in $`K_0`$ over $`q`$. If both endpoints occur over $`q`$, choose in each model an interior point of the collapsed interval. On a neighborhood of each chosen point the collapse is exactly $`(s,u)\mapsto (s_q,u)`$, with $`s_q`$ the stable coordinate of $`q`$. This follows by going backward to a disk of scalar dilation, projecting there and applying $`M`$ forward. In particular for every nearby $`u`$ the chosen stable coordinate stays strictly inside an interval collapsed to that old line.

If $`x`$ is the left endpoint, all sufficiently late $`x_i`$ are to the left of the chosen interior coordinate in model $`n`$. Thus $`s_{q_i}\le s_q`$. For strict inequality their images lie to the left of the interior coordinate in model zero by monotonicity. For equality they are the left endpoints over the old line and the matching rule gives the same conclusion. Thus the limit must be the left endpoint. The right endpoint follows with the inequalities reversed.

Pass to the quotient by negation. Write $`L_n=K_n/\{\pm1\}`$, $`f_n`$ for the return on it and $`P_n:L_n\to L_0`$ for the map just obtained. The action on each $`K_n`$ is free since all half-lattice points have been removed. The map $`P_n`$ is onto, one-to-one except over the extra unstable lines, and two-to-one there. Indeed old lines have their endpoints matched separately and the two endpoints over each new line map to a singleton, with the negative target represented on the negative line. These new lines are dense and avoid the old lines. Their images in $`L_0`$ are still dense because over a dense set of torus values the collapse restricted to $`K_0`$ has single preimages dense in $`K_0`$, as in the [bounded collapse proof](frontier-thin-model.md#a-bounded-collapse-to-the-affine-system). Every open set in $`K_0`$ therefore contains the whole restricted preimage of some open set of the torus.

The only periodic values on an extra unstable line are the marked points themselves. In fact backward iteration approaches a finite orbit, so a periodic value must belong to it. This argument also applies modulo negation after doubling the period. For a selected prime period the positive stable return fixes the two endpoints separately. Thus all periodic states retain exactly their least periods under $`P_n`$. Each new marked orbit does create two periodic lifts in place of one, so equality of periodic multiplicities is expressly excluded.

Finally, **local transverse coordinates survive the map**. In compatible local lifted charts the $`u`$ coordinate of the image of $`x`$ is that of $`x`$ itself. In any fixed pair of charts the formula holds up to sign and an additive constant in a neighborhood of a given pair of points, by the continuous lifted map. This observation will let us construct smooth sensors without assuming that $`P_n`$ is smooth.

### Exact dimension and matching smooth return germs

The [mixing and entropy argument](frontier-thin-model.md#a-bounded-collapse-to-the-affine-system) applies directly. Indeed the collapse has dense singleton preimages on $`K_n`$ by approaching an endpoint from outside its interval on a stable line, avoiding the countably many intersections with the marked unstable lines. Every nonempty relatively open set contains the full preimage of some open set. Mixing of the linear torus map then gives mixing on $`K_n`$ and on its free quotient $`L_n`$. Entropy is $`\log\lambda`$ by bounded finite fibers. The [surface dimension formula](frontier-thin-model.md#choosing-the-dimension) with constant stable derivative gives both Hausdorff and box dimension

```math
 1+\frac{\log\lambda}{-\log\kappa}=d-1 .
```

A periodic point of section period $`m`$ on the quotient returns upstairs either to its representative or to the negative. This sign $`\sigma`$ agrees with that for its image in model zero by equivariance, preservation of least period and freeness of negation. In centered local charts the return germ therefore has form

```math
 (s,u)\longmapsto (a s+v(u),b u),
 \qquad a=\sigma\kappa^m,\quad b=\sigma\lambda^m,
 \qquad v(0)=0 .
```

Here the formula holds on an ambient neighborhood by the exact derivative outside the closed enlarged disks. The change $`(s,u)\mapsto(s+q(u),u)`$ with

```math
 q(u)=-\sum_{j\ge1}a^{j-1} v(b^{-j}u)
```

is smooth since the series converges locally with all derivatives. It gives the diagonal linear return by $`q(bu)=a q(u)-v(u)`$. Thus even the smooth Poincaré map germs agree up to conjugacy at all corresponding periodic orbits, with no restriction on resonances. Changing the roof below does not change the section maps.

### A common smooth code for the section

A smooth function constructed on an ambient neighborhood of one page need not pull back smoothly under the endpoint identification. We build a finite family $`g_1,\ldots,g_m`$ separating points of $`L_0`$ such that **each** $`g_iP_n`$ has a smooth ambient extension in every model. Here juxtaposition denotes composition.

Cover $`L_0`$ by finitely many local product boxes with coordinates $`(c,u)`$. The label $`c`$ ranges over a compact zero-dimensional subset of a stable transversal, and $`u`$ over an interval. Indeed local unstable plaques are graphs over $`u`$ by the triangular derivative and the stable transversal has no intervals by the [dimension argument](frontier-thin-model.md#choosing-the-dimension). One can restrict to a clopen subset of the transversal and a common open $`u`$ interval in each chart. Use a smooth nonnegative bump $`b(u)`$ of compact support in that interval in each box, with the positive parts covering $`L_0`$. This is possible by choosing such a box and bump at every point and taking a finite subcover. Extend all functions in a box by zero outside it.

Include $`b(u)`$ and $`u b(u)`$. Take a countable separating family of clopen subsets $`C_j`$ of the box transversal, and set $`b_j=b(u)\mathbf 1_{C_j}(c)`$. Every one of these functions locally depends smoothly on $`u`$ alone, including off the support. The same holds on $`L_n`$ after composition with $`P_n`$ by the transverse coordinate property. Local smooth extensions combine by a smooth partition of unity to give smooth ambient functions on each compactified page.

For each box also include the one function

```math
 g=\sum_{j\ge1}a_j b_j.
```

Choose positive $`a_j`$ recursively, with $`a_{j+1}\le a_j/4`$. When choosing $`a_j`$, make the norms through order $`j`$ of the corresponding weighted smooth extensions at most $`2^{-j}`$ for $`0\le n\le j`$. Only finitely many bounds are imposed at each step. For each fixed $`n`$ the resulting extension series converges smoothly. At a point where $`b>0`$, division by $`b`$ recovers $`u`$ and the label code. Two different labels differ at a first separating index whose contribution dominates the remaining tail. The three functions per box thus separate all points. Rescale the finite list so that absolute values on the compact set are at most one.

### Mixing, dimension and a stationary signal law

Use the [suspension and change of clock](frontier-thin-model.md#the-clock-and-the-sensor) on these pages. They are mixing hyperbolic page attractors by the collapse construction. The roof on the first page will be $`R=1+\alpha b`$, where $`b`$ is an additional nonnegative box bump as above, supported away from one periodic orbit and positive at a point of a second. Choose $`\alpha>0`$ small to keep $`1\le R\lt1.1`$ and make the two resulting flow periods incommensurable. Use $`R P_n`$ on all the other page attractors. These roofs admit smooth extensions remaining close to one by the same local box property, using nonnegative partitions of unity and the same bounds on the local bumps. All roofs agree in value on corresponding states. There is a time-preserving factor of each suspended attractor $`\mathcal A_n`$ onto $`\mathcal A_0`$ by keeping the elapsed time since the last section.

These roof extensions also give matching smooth return-time germs together with the Poincaré map germs. Near each point of the attracting set the contributing local roof formulas all depend on the unstable coordinate alone in compatible charts. They agree on an unstable plaque covering an interval of that coordinate, and hence agree on a whole smaller chart. Use a finite partition with supports inside the chart domains so that only formulas defined at the point occur sufficiently near it. It follows that the extended roofs depend locally on that coordinate alone and agree across the models in aligned lifted charts. Successive unstable displacements are multiplied by $`\lambda`$ in lifted charts, and the linearizing changes leave that coordinate fixed. Summing the roof values along an entire return proves the assertion.

All models retain the two incommensurable periods. Thus the suspensions are topologically mixing hyperbolic attractors, with mixing physical probabilities, by the [hyperbolicity and mixing argument](frontier-thin-model.md#the-clock-and-the-sensor). Suspension adds one to the section dimensions. Entropy per unit time is positive and finite by the bounded roof and positive section entropy, and equal across the models since the flow factors have degree bounded by two, using the [finite-fiber entropy argument](frontier-plykin.md#dense-periodic-points-and-transitivity) for the time-one maps. A common constant change of speed therefore gives the prescribed entropy.

To see equality of the stationary laws under these factors, first consider the torus sections. The physical page measure on $`K_n`$ projects by $`H_n`$ to Haar probability on the torus. Here is a justification avoiding any absolute continuity assumption on $`H_n`$. The set of points generic for Haar probability under $`M`$ has full area by ergodicity and is saturated by stable lines, since positive iterates of two points on one line approach each other. The collapse preserves each such line, so the preimage of this generic set is the same full-area set. Intersect with the positive-area basin of the physical page probability. Evaluating time averages of continuous functions composed with $`H_n`$ gives the assertion. Equivalently one can work directly with the physical measures downstairs and continuous tests invariant under negation, lifting the positive-area basin to the torus. The physical measure existence used here is the usual [Bowen–Ruelle theorem for basic attractors](https://www.ihes.fr/~ruelle/PUBLICATIONS/%5B42%5D.pdf).

The inverse of the collapse restricted to $`K_0`$ is single-valued away from the four old unstable lines, which have Haar measure zero. Thus projection to $`L_0`$ by $`P_n`$ gives its physical page probability, uniquely fixed by the Haar projection. In particular the additional lines have measure zero. For a suspension the normalized product of the page probability and elapsed time on the roof intervals is physical, by integrating a continuous test over each passage and dividing the time averages by the mean roof. The equal pulled-back roofs give the same projection in the suspensions.

### Reading the whole state of model zero with a finite scalar window

For the unscaled clock put a fixed smooth pulse of height one at every section crossing, supported within $`1/16`$ of the crossing and strictly decreasing with absolute elapsed time in the interior of its support. Inside $`(1/4,3/4)`$ after each crossing place $`m`$ fixed disjoint smooth bumps of height one with nonempty open plateaus. Multiply the $`i`$th bump by $`g_i/4`$ on the first page, and by $`(g_i P_n)/4`$ in model $`n`$. Use the smooth extensions. The crossing pulse is smooth across the seam since it uses signed time relative to that seam, and the other pulses vanish there.

Take a regular sample grid on $`[0,3]`$ with sufficiently small common spacing. There is a crossing in $`[1/4,1.35]`$, and the spacing can ensure two consecutive readings above $`1/2`$ near this crossing. Any such consecutive pair inside $`[1/8, 3/2]`$ comes from one crossing. It gives the two distances to that crossing by strict monotonicity, fixing its exact time by subtraction of their squares. The sampling step is also smaller than each plateau width. Hence all the amplitudes after that crossing are read in this window. These recover a unique point on $`L_0`$. Flowing back for the known time identifies the initial state in model zero. All recordings are pullbacks of this single observation. Under the final constant speed multiplier divide the grid times by that multiplier.

The resulting scalar window gives exactly the announced fiber counts. In particular the two-state exceptional fibers cannot be uniformly separated in the alternative models. Such uniform separation would make the observation locally injective and its one-state locus open, contradicting density of the two-state locus.

### Realization and topology

On each sphere page, the centers in the quotient consist of the four fixed points and $`n`$ additional periodic orbits. The roof construction is smoothly equivalent as a manifold to the unit suspension by smoothly stretching the interior of each unit time interval by the required extra duration, leaving the endpoint derivatives equal to one. The [embedding by a moving punctured sphere](frontier-plykin.md#embedding-the-suspensions) only needs one fixed puncture at infinity. The other punctures can be permuted. Their traces give one deleted closed braid component per periodic orbit of punctures. Together with the braid axis there are $`4+n`$ components in the three-sphere. Smooth cutoffs near a compact trapping region extend both flow and sensor to all of ordinary space. For the simultaneous realization, take supports inside mutually disjoint balls escaping to infinity. The sum is smooth and complete because each orbit stays in a bounded ball or is stationary.

By the [nested trapping neighborhood argument](frontier-plykin.md#embedding-the-suspensions) the Čech cohomology of the compact attracting set is the ordinary cohomology of this link exterior. The first rational rank is $`4+n`$, for example by Alexander duality. Equivalently the first homology of the punctured sphere has one peripheral generator per puncture and one relation given by their sum. Abelianizing the mapping torus identifies generators along puncture cycles and adds one independent circle class. This proves pairwise nonhomeomorphism.

Thus one or two realizations per recording is already enough for infinitely many topologies when local injectivity is lost. Countability is the [absolute upper bound](frontier-finite.md#why-there-is-no-continuum-in-this-hyperbolic-class) for homeomorphism types in the class under consideration.

## 5. Precedents and scope

In discrete time [Todd Fisher, Theorems 1.2–1.4](https://arxiv.org/pdf/0910.0237#page=2) gives canonical resolving extensions for finitely presented systems and a universal property for almost Smale systems. See also [Ian Putnam on lifting factor maps](https://web.uvic.ca/~ifputnam/r/0101main.pdf). The comparison of full fibers here works directly for flows. Its target need not be assumed expansive. In fact the proof mapping $`X_i`$ to $`B_j`$ only needs local injectivity of model $`j`$, provided the starting model $`i`$ still has a dense orbit and the same hyperbolic local product structure. Any such model maps continuously to the canonical intermediate flow of a locally injective reference by extension from the dense tails. Local injectivity of the competitor is what turns its own map to that intermediate flow into a finite covering.

Splitting unstable leaves has a substantial history. See [Barge and Martensen](https://arxiv.org/pdf/1002.1485), including their appendix, and the sources in the [smooth realization](frontier-thin-model.md). Here the splitting is combined with a common smooth scalar code, exact contraction and preservation of the marked period sets. The counterexample does not decide finiteness with arbitrary finite fibers and **multiplicities** fixed. No claim of historical priority is made.

Run `python research/frontier/normalization.py`. The [checker](../research/frontier/normalization.py) compares 2,880 block permutations with the two return formulas and verifies rational orbit witnesses and homology ranks for the first eight odd prime periods with matrix exponent one. The proofs of normalization, smooth realization and the results for arbitrary parameters do not rely on these finite examples.
