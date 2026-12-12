# Can infinitely many shapes share one record?

[Results](frontier-hidden.md) · [Arbitrary finite families](frontier-thin.md) · [Seven-sheet example](frontier-plykin.md) · [Finite checks](../research/frontier/hidden_types.py)

Yes, even with one fixed observed flow, one fixed scalar sensor downstairs, one common Hausdorff dimension, the same entropy and the same stationary signal law. But retaining just the **set of possible least periods over each observed periodic orbit** changes the answer for connected finite covers. No multiplicities, derivatives or statistical tests are needed for this finiteness.

For the [seven-sheet example](frontier-three.md) there are exactly two possible connected covering models up to isomorphism over the observation, even if the competitor's number of sheets is unspecified. For the [prime-field thin family](frontier-thin.md) there are exactly $`p`$. The observation and periodic data in these statements are fixed in advance.

## What is fixed

Let $`B`$ be a compact connected locally maximal hyperbolic set of a smooth flow $`\phi`$, with no equilibria in $`B`$ and a dense forward orbit there. The observed state may be represented by an embedding into a space of scalar delay records. Consider connected finite covering spaces of $`B`$ carrying lifts of its flow. Path lifting fixes the dynamics uniquely given the covering. Isomorphism over $`B`$ means a homeomorphism commuting with projection and consequently with time. No smooth conjugacy of arbitrary ambient extensions is claimed.

Above a primitive base orbit of period $`T`$ record the set of integers $`j`$ for which a lift has least period $`jT`$. This is precisely the set of cycle lengths of its return permutation. A weaker record gives the least common multiple of this set, the **order** of the permutation. This specifies which iterates return every lift to itself. For instance, a transposition and a product of two disjoint transpositions on four letters have the same order but different sets of cycle lengths.

**Classification theorem.** Fix a connected reference cover of degree $`D`$. A finite group $`G`$ of permutations of its fiber, defined below, gives the following classification up to isomorphism over $`B`$.

- For the same marked orders, the possibilities are exactly the conjugacy classes of subgroups $`H\le G`$ with $`\bigcap_{g\in G}gHg^{-1}=\{1\}`$. The degree is $`[G:H]`$. In particular the maximum degree is $`|G|\le D!`$ and is attained.
- For the same marked sets of cycle lengths, retain precisely the classes for which every $`g\in G`$ has the same set of cycle lengths on $`G/H`$ as on the reference fiber.

The general classification concerns abstract connected finite covers. The two families below realize every class surviving the second test by an attracting set in three-space.

The finite-cover hypothesis holds for a continuous locally injective observation of a compact space onto $`B`$ with a constant positive number of preimages. Indeed one can take pairwise disjoint compact neighborhoods of injectivity about the preimages of any point. Compactness excludes preimages outside their interiors for all nearby readings. Constancy forces one in each and yields continuous local inverses.

## Why periodic tests constrain every sufficiently small jump

For a fixed finite collection of finite covers, a short jump between nearby base states canonically matches each lift to its nearby lift over the new state. Use compatible metrics on the compact covers. Distinct lifts within a fiber are uniformly separated, by compactness and local injectivity. On a finite cover of the base by smaller neighborhoods with closures inside evenly covered charts, local sections are uniformly continuous on these closures. Matching in any one of these charts therefore moves all lifts by uniformly vanishing distances as the jump bound tends to zero. Separation gives uniqueness, agreement between charts and composition for any triple of sufficiently close states. This construction needs no local path connectedness of $`B`$.

Use chains made of forward orbit segments of duration between one and two, followed by jumps of size strictly less than $`\delta`$. Arbitrary longer segments can be subdivided. A loop chain starts and ends at a fixed state $`b`$. Transport around it uses the flow on segments and the canonical matches on jumps.

**Closing fact.** For sufficiently small $`\delta`$, the permutations of any nonempty loop chain on our finite list of covers are, up to matching the starting fibers, those of a common closed base trajectory, possibly traversed more than once.

Repeat the chain periodically with period $`T\ge1`$, the total duration of its segments. Jumps are at least one unit of time apart, so the error over any unit interval tends uniformly to zero with $`\delta`$. Use shadowing and expansivity for hyperbolic flows [Fisher and Hasselblatt, Theorem 5.3.2 and Corollary 5.3.4, also Theorem 5.3.10 and Remark 5.3.12](https://www.ms.u-tokyo.ac.jp/publication/docs/lecturenotes16-hasselblatt.pdf#page=268). There is a shadowing orbit $`\phi^{\tau(t)}y`$ with $`\tau(0)=0`$ and $`\mathrm{Lip}(\tau-\mathrm{id})\le\epsilon`$, where both $`\epsilon`$ and the tracing error tend uniformly to zero. Local maximality puts the entire orbit in $`B`$.

For all real $`t`$, the trajectories from $`y`$ and $`\phi^{\tau(T)}y`$, at times $`\tau(t)`$ and $`\tau(t+T)-\tau(T)`$ respectively, trace the same chain point. Both time maps are increasing homeomorphisms fixing zero. Expansivity gives $`\phi^{\tau(T)}y=\phi^s y`$ with $`|s|`$ arbitrarily small for sufficiently small $`\delta`$. Thus $`\tau(T)-s`$ is a positive return time since $`\tau(T)\ge(1-\epsilon)T`$. This compares **one** circuit, even if the shadowing orbit traverses its primitive period several times.

Match the initial lifts of the two paths by proximity. On a continuous segment this matching persists because local sheet indices cannot change along two sufficiently close paths. At jumps use the composition rule for nearby triples, including the small closing correction at the end. Thus one circuit of the chain and the indicated return induce corresponding permutations. This proves the fact simultaneously for the fixed list. In particular identity of a chain permutation is detected by the period data above.

## Finiteness and a common group

Fix one reference covering with fiber $`F`$ at $`b`$. Let $`G_\delta`$ consist of all permutations of $`F`$ obtained from loop chains at tolerance $`\delta`$. It is a subgroup because concatenation is allowed and a finite permutation semigroup containing the identity contains inverses. Include the empty chain. As $`\delta`$ decreases the group can shrink only finitely many times, so it stabilizes to a finite group $`G`$.

For any competitor with the same marked permutation orders take $`\delta`$ sufficiently small for both coverings, stabilization on the reference, and the closing fact. A chain acts trivially on one fiber exactly when it acts trivially on the other, since a power of a permutation is the identity precisely at multiples of its order. Thus the group of joint chain permutations projects injectively onto each of its two images, by the kernel test. It is the graph of an isomorphism of the two images. In particular the competing fiber is a faithful $`G`$-set. This assignment persists at any smaller tolerance because all reference elements still occur.

We give details on how much the action determines.

- There are chains between any two points in either direction at every positive tolerance. Follow the first point for one time unit. Jump to a nearby point of a dense forward orbit, follow it for at least one unit until it is near the second point and jump there. Every forward tail is dense since each time map carries the set onto itself.
- Any orbit of labels at $`b`$ transports to a well-defined subset in each fiber. To compare two paths to a point, append a common return chain. The resulting loop permutations preserve the orbit. These subsets are relatively open and closed in the total space, because the last small jump can be varied continuously in local sheet coordinates with strict slack in its size. At the starting point one may use a nonempty return chain. Connectedness therefore makes the action transitive.
- A $`G`$-equivariant bijection of the fibers of two competitors transports in exactly the same way, using a common smaller tolerance for both and the reference. Appending a common return gives independence of path. Varying the last jump gives continuity and the inverse is constructed likewise. This is an isomorphism of covers. Conversely every isomorphism preserves all sufficiently close matches by uniform continuity and hence intertwines the actions.

Every transitive $`G`$-set has the form $`G/H`$, with stabilizer $`H`$ unique up to conjugacy. The action is faithful exactly when the intersection of all conjugates of $`H`$ is trivial. If the full **sets** of periods agree, every element of $`G`$ in the two actions also has the same set of cycle lengths. Apply the closing fact to a nonempty representing chain. Raising cycles of length $`j`$ to a power $`n`$ gives length $`j/\gcd(j,n)`$, so the sets determine those for every iterate. The identity element passes the test automatically.

## Realizing every admissible subgroup

Write $`F_x`$ for the reference fiber at $`x`$. Form the finite covering whose fiber at $`x`$ consists of all bijections $`F\to F_x`$, called frames. Each lifted flow segment and each short match transports the entire frame. For a small tolerance at which the group has stabilized, take the frames reachable by chains from the identity frame at $`b`$.

If a chain to $`x`$ gives the frame $`A_x`$, the reachable frames there are exactly $`A_xG`$ under composition on the right. Indeed any other such frame $`A'_x`$ satisfies

```math
 A_x^{-1}A'_x=(CA_x)^{-1}(CA'_x)\in G
```

by appending the same return transport $`C:F_x\to F`$. Conversely one may prepend any loop. The reachable frames thus form a principal $`G`$-cover $`P`$ of $`B`$. To see local triviality, vary the last jump of a nonempty chain in local sheet coordinates and use the entire right orbit of its frame. At $`b`$ there is a nonempty return chain and a power of its permutation is the identity. In particular $`P`$ is open and closed in the frame bundle, and invariant under the lifted flow by continuity along trajectories.

The subset $`P`$ is unchanged at every smaller tolerance, by inclusion and the constant fiber size $`|G|`$. It is connected. A separation into two nonempty open and closed parts would give a positive distance between them by compactness. Segments stay in a single part and sufficiently short matches cannot cross the gap. This contradicts reachability from one frame at arbitrarily small tolerances.

For a subgroup $`H\le G`$, the quotient $`P/H`$ is a connected finite cover with fiber $`G/H`$ at $`b`$. A loop with reference permutation $`g`$ acts on this fiber by left multiplication by $`g`$, since it transports every frame by postcomposition. The matches descend to the quotient by uniqueness for sufficiently short jumps.

Finally take any actual periodic return with reference permutation $`\Pi`$ on $`F_x`$. Flow invariance of $`P`$ gives $`\Pi A_x\in A_xG`$, so $`g=A_x^{-1}\Pi A_x`$ belongs to $`G`$. The return in the quotient acts on $`A_xG/H`$ as $`g`$ acts on $`G/H`$. In every faithful action its order is precisely the order of $`g`$. Its set of cycle lengths agrees with the reference whenever the second test holds. This proves sufficiency in both classifications. Taking $`H=\{1\}`$ gives the maximum degree for marked orders. In this regular action a nonidentity element has no fixed letter, so even the maximum-degree cover can fail the second test.

## Identifying the group in the two examples

In the examples below the displayed effective group of the regular covering is exactly $`G`$. All chain transports commute with the regular deck action by uniqueness of the short matches and descend to the intermediate actions. For any regular lift of $`b`$ there are arbitrarily fine chains in the transitive regular cover to each of its deck translates. Their projections are loop chains at $`b`$, and the prescribed transports follow by uniqueness of short matches. The resulting permutations therefore give the full regular action, since a permutation commuting with the deck group is determined by the image of one lift. The reference actions are faithful. In the triangular case a kernel element must have $`B=0`$, and $`w=Cv`$ for every $`C`$ of the prescribed trace. The differences include all trace-zero diagonals, with no common nonzero kernel when $`k\ge2`$. The Fano point representation is faithful by linearity.

## Exact classification of the triangular family

Consider the [upper triangular actions](frontier-five.md#step-1-a-finite-experiment-over-a-prime-field). In any competing transitive action write $`H`$ for a stabilizer. The union of its conjugates is determined exactly by which elements have a cycle of length one. In the reference action the union is

```math
 \{(v,Cv,0): v\in\mathbb F_p^k,\ C\text{ upper triangular of the reference trace}\}.
```

Therefore $`H`$ lies in the additive subgroup with last coordinate zero. Projection to $`v`$ is injective there on $`H`$ because the union contains no nonidentity element with $`v=0`$. This projection is also surjective on $`H`$ since conjugation preserves $`v`$ and every $`v`$ occurs. Thus $`H`$ is the graph of a linear transformation $`T`$ over the prime field. Testing $`v=e_j`$ shows that its $`j`$th column is supported on rows one through $`j`$, so $`T`$ is upper triangular. Conjugation by the shear coordinate adds an arbitrary trace-zero upper triangular matrix to $`T`$. The only remaining invariant is its trace. All $`p`$ traces occur, realize the required data, and give pairwise nonhomeomorphic attractors by the [thin construction](frontier-thin.md). This proves exhaustion.

## Exact classification of the seven-sheet pair

Here $`G=\mathrm{GL}(3,2)`$, of order 168. A competing stabilizer $`H`$ has elements of orders three and four but no element of order seven, by the same fixed-point test. Indeed a point stabilizer in the reference is isomorphic to the affine group on four points over $`\mathbb F_2`$ in dimension two, hence to $`S_4`$. Conjugate elements have the same order.

Consider the action of $`H`$ on the ordinary seven vectors. Its order is prime to seven by Cauchy's theorem. The action is intransitive, so it has an orbit of size at most three. A singleton fixes a vector. An orbit of size two fixes their nonzero sum. An orbit of size three either fixes its nonzero sum or consists of all nonzero vectors of an invariant plane. Hence $`H`$ is contained in a point or line stabilizer, each isomorphic to $`S_4`$. Its order is divisible by twelve. Index two is impossible since the only index-two subgroup of $`S_4`$ is $`A_4`$, which has no element of order four. Thus $`H`$ is exactly one of those stabilizers. The [two examples](frontier-plykin.md) exhaust the possibilities. The [checker](../research/frontier/hidden_types.py) also enumerates the subgroups directly.

## Dropping the marked periods gives infinitely many

Keep the common base of the [Plykin construction](frontier-plykin.md), with the original constant roof and a chosen Hausdorff dimension $`2\lt d\lt3`$. For every $`n\ge1`$ pull its suspension back by the cyclic degree-$`n`$ cover of the clock. Equivalently use the $`n`$th iterate of the page map with roof $`n`$. The original scalar sensor on the base pulls back unchanged, so the set of scalar histories, their stationary law under the uniform lifts of the physical probability, and the local sample rank are identical for all $`n`$. The page attractor is mixing by the [singleton-fiber argument](frontier-plykin.md#prescribing-the-hausdorff-dimension), so its iterates are transitive. The suspension is transitive. The page physical measure is mixing by the mixing hyperbolic basic-set theorem, so its powers preserve ergodicity and the physical suspension law projects to the same base law. Alternatively the lifted physical law is deck invariant by uniqueness and projects to the base physical law by local diffeomorphism.

All the suspended trapping exteriors embed in ordinary space by the same punctured-sphere construction, since the iterates still fix the chosen outer puncture. The covers are local smooth identifications in neighborhoods of the compact sets. They preserve Hausdorff and box dimensions and have equal entropy per unit time by the bounded-fiber argument. The interiors of the trapping exteriors are cyclic covers of a hyperbolic surface bundle, because the underlying punctured-sphere class is pseudo-Anosov. Their complete hyperbolic volumes are $`n`$ times the base volume. By [finite-volume rigidity and the neighborhood argument](frontier-thin.md#5-from-the-exteriors-to-the-compact-attracting-sets) the compact attractors are pairwise nonhomeomorphic. The examples may use separate smooth ambient fields.

A primitive projected orbit that goes around the clock $`j`$ times needs $`n/\gcd(n,j)`$ circuits to close upstairs. One orbit with $`j=1`$ distinguishes all degrees. Indeed the [torus matrix](frontier-plykin.md#a-pure-lift-of-a-hyperbolic-mapping-class) has $`|\det(M-I)|=112`$ fixed points, all rational. Only four are marked. The other fixed points lie off the unstable lines of the marks since the slope is irrational. Each has a singleton preimage under the semiconjugacy on the torus attractor, hence gives a fixed point there and on the quotient page. The dimension adjustment preserves these fixed points by hyperbolic continuation.

## Why there is no continuum in this hyperbolic class

There are at most countably many homeomorphism types of locally maximal nonsingular hyperbolic sets of smooth flows in three-space, even allowing different vector fields. Cut off the fields away from the compact sets and work on the three-sphere. Use a countable family of compact neighborhoods made of finite unions of closed coordinate balls from a countable basis. Each locally maximal set is the maximal invariant set inside one such neighborhood and lies in its interior.

Fix such a neighborhood $`K`$ for a flow $`\Phi`$ with maximal invariant set $`\Lambda`$. By [Fisher and Hasselblatt, Theorems 5.4.1 and 5.4.5](https://www.ms.u-tokyo.ac.jp/publication/docs/lecturenotes16-hasselblatt.pdf#page=280), every sufficiently $`C^1`$-close flow $`\Psi`$ has a continuation embedding $`h_\Psi`$ of $`\Lambda`$ close to inclusion, taking orbits onto orbits up to time change. Its image lies in $`N`$, the maximal invariant set of $`\Psi`$ in $`K`$.

To check surjectivity, first note that $`N`$ stays in any prescribed neighborhood of $`\Lambda`$ for sufficiently small perturbations. Otherwise compactness and continuous dependence on every bounded time interval would give an entire $`\Phi`$-orbit in $`K`$ with a point outside that neighborhood. Apply Theorem 5.4.1 to $`\Psi`$ on $`N`$ with the inclusion as approximate map and target flow $`\Phi`$. The error is bounded by the difference of the vector fields. The resulting near-identity map $`u`$ takes orbits to orbits in $`\Lambda`$, since its image stays inside $`K`$. Apply the same theorem with target $`\Psi`$. Both the inclusion and $`h_\Psi\circ u`$ are close to inclusion and intertwine the flows up to time changes. Transverse uniqueness puts each $`x\in N`$ on the orbit of $`h_\Psi(u(x))`$. Hence $`N=h_\Psi(\Lambda)`$.

The space of $`C^1`$ vector fields on the compact sphere is second countable, as seen by recording their coefficients and first derivatives in finitely many compact charts. Disjoint nonempty open subsets for different types are countable. Taking the countable union over neighborhoods proves the bound. The cyclic examples attain it.

This last argument does not apply to arbitrary nonhyperbolic systems. The earlier finite bound uses the covering and periodic hypotheses even within the hyperbolic class. For related periodic cocycle comparisons see [Boyle and Schmieding](https://arxiv.org/abs/1503.02050). Here the first reduction uses only the orders of the periodic permutations. The explicit two classifications use their sets of cycle lengths.
