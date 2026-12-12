# Arbitrarily many indistinguishable attracting domains in three-space

[Three-dimensional results](frontier-three.md) · [Finite actions](frontier-five.md) · [Embedding lemma](frontier-drill.md) · [Smooth realization](frontier-smooth.md) · [Link complements](frontier-links.md) · [Verifier](../research/frontier/many.py)

A single autonomous smooth vector field on $`\mathbb R^3`$ can have arbitrarily many connected, pairwise nonhomeomorphic, transitive attractors with **exactly the same scalar records**. In this construction the attractors have interior. This permits a test using actual loops inside the observed set. For the [thin hyperbolic pair](frontier-plykin.md) the distinction by two loops takes place in its neighborhoods.

## Theorem

Fix $`k\ge2`$ and a prime $`p`$. There are $`p`$ compact domains $`M_s`$, indexed by $`s\in\mathbb F_p`$, in disjoint balls in three-space, and a common compact observed three-manifold $`M`$ with boundary. There is a smooth nonsingular flow on $`M`$. Each domain is a smooth covering of $`M`$ of degree

```math
 D=p^{k(k+3)/2-1}.
```

There is one complete smooth autonomous field on three-space and one smooth real observation function with the following properties on the domains.

- Each domain attracts a neighborhood, with equality under the flow, a dense forward orbit, positive topological entropy and a full-support ergodic physical probability of positive entropy. There is no smaller closed set attracting it. The domains are pairwise nonhomeomorphic even if the flow, clocks, coverings and surrounding space are forgotten.
- Five equally spaced scalar readings recover the observed state and give rank three upstairs. The complete sets of records, stationary laws for the stated probabilities, entropy, Lyapunov spectra for those laws and periodic records with their least periods, multiplicities and smooth return germs agree. Germs on the boundary are taken from the inside.
- A loop transports all states in a fiber. For every list of fewer than $`k`$ based loops in the observed domain, the permutations agree under simultaneous relabeling. The exact threshold for any chosen pair is $`k`$. It is $`k+1`$ for identifying all types at once when $`p>2`$.
- In stationary couplings of distinct types over equal signals with the stated first marginal, the best probability of predicting the second state from the whole first trajectory is $`1/p`$. The smallest remaining conditional entropy is $`\log_2 p`$ bits.

Thus any requested number $`N`$ of domains and lower bound $`m`$ on hidden bits are available by choosing $`p\ge\max(N,2^m)`$. One can keep any $`N`$ of the examples. The observed domain here depends on the family. The [five-dimensional version](frontier-five.md) allows a fixed observed space for all sufficiently large primes.

## A common clock and an embedding for every cover

Use the group $`G`$, actions $`\Omega_s`$, stabilizers $`H_s`$ and matrices $`T_t`$ of the [finite construction](frontier-five.md#step-1-a-finite-experiment-over-a-prime-field). Take a disk $`P`$ with $`r=2k+k(k+1)/2-1`$ holes and a surjection $`\pi_1(P)\to G`$ using generators of the three coordinate factors. The induced connected pages are denoted by $`F_s`$. Use also the connected regular page for the kernel. Cross everything with a circle of length one. Time around this circle initially has trivial sheet transport. All subsequent covers are restrictions of these product covers.

First drill the $`b=p(1+D(r-1))`$ strands of the [simultaneous drilling lemma](frontier-drill.md), leaving a free disk in the page for starting positions. This makes all $`p`$ intermediate exteriors embeddable in three-space. No embedding of the regular cover is required. All extra strands will be pure braids downstairs. After filling their tubes the initial braid is recovered. At a fixed time the punctured page still maps onto $`G`$, so all the covers stay connected.

An embedding alone does not distinguish the compact exteriors. We now arrange for their topology to record simultaneous fixed counts. The construction uses only the maps on first rational homology from their boundary tori.

## A topological test without labels

For a compact three-manifold $`Y`$ with torus boundary components $`T`$, let

```math
 W_T=\mathrm{im}\big(H_1(T;\mathbb Q)\to H_1(Y;\mathbb Q)\big),\qquad
 n(\ell)=\#\{T:\ell\subseteq W_T\},
```

where $`\ell`$ is a one-dimensional rational subspace. Repetitions of a subspace count once per boundary component. A homeomorphism preserves all these incidences. In particular we may count the lines in any specified multiplicity range, without marking any tori or choosing a clock.

For every $`0\le t<p`$ put

```math
 B=D(r+1+b+2p+1),\qquad R_t=(B+1)3^t .
```

Start the next strands at distinct positions in the free disk. Reserve a stationary auxiliary position $`q`$ and a separate reference point. For each test $`t`$ take a stationary tag and a stationary blue strand, then $`R_t`$ red strands and $`R_t`$ green strands. The colors are instructions for constructing the manifold. They are forgotten in the invariant. There are at most $`B`$ boundary components upstairs other than red and green, counting also the auxiliary strand.

Give each moving strand its own interval, with the original braid motions at separate times. Closing a motion smoothly can be done by making it stationary near the ends. For a turn about a target choose an access path, make a small signed turn in a disk containing only that target, then retrace the path. All motions avoid the other positions, the reference point and $`q`$. Identify sheets over the starting disk using its trivialization.

1. Every red or green strand makes one positive turn around its own tag, with access inside the disk.
2. Every green strand also makes $`k`$ positive turns about its own blue strand inside the disk.
3. It then makes one **negative** turn about the same blue strand along each of $`k`$ access paths. Choose their sheet transports to be
   $`g_{tj}=(e_j,T_t e_j,0)`$, for $`1\le j\le k`$.

The last paths exist by surjectivity, since removing finitely many positions still permits representatives for all the original page generators. A path may cross its own trace at a different time. Use the inverse loop when required by a choice of left action. Each whole turn with its return is trivial in the filled page. Thus every new strand lifts separately over each of the $`D`$ sheets.

## Why the test reads a joint fixed count

First include $`q`$ as a vertical strand. Fix one intermediate cover and let $`i\in\Omega_s`$ denote a sheet. Write $`z_i`$ for the vertical reference class over it. Write $`a_{ti}, b_{ti}`$ for the positive meridians of the tag and blue components, and $`u`$ for the individual meridian of a red or green component. Orient meridians by positive page turns. The images of its boundary homology are exactly

```math
 \begin{aligned}
 W_{\rm red}&=\langle u,\ z_i+a_{ti}\rangle,\\
 W_{\rm green}&=\langle u,\ z_i+a_{ti}+ k b_{ti}
                      -\sum_{j=1}^k b_{t,g_{tj}i}\rangle .
 \end{aligned}
```

Here is a verification including the effects of the earlier drilling.

**Meridians.** Starting with the original drilled exterior, adding the new tubes gives a map on first homology by filling them again. Its kernel is freely spanned over the rationals by their meridians. Indeed by excision and the relative homology sequence the only relations are the algebraic intersections of closed two-cycles with the new cores. After inclusion into $`F_s\times S^1`$, every such core is homologous to a vertical circle. Every absolute two-class there is a sum of page loop times circle classes since the page has boundary. Each can miss a given vertical circle, so all these intersection numbers vanish. This proof works for every subset of the new components. Filling all but one therefore reads a single meridian coefficient in the kernel.

**Longitudes.** Push a component slightly off itself, with time degree one. On filling all new components this gives $`z_i`$. Indeed the access and return cancel, the turns contract and the stationary positions over the disk can be joined while avoiding the original braid. During the added motions the original strands are stationary. Thus the difference from $`z_i`$ is a combination of new meridians. Its own meridian coefficient is irrelevant and can be subtracted on the boundary torus. Keeping just one stationary puncture at a time gives precisely the displayed signed turns. To test a different red or green component, fill the tags and blues. All the moving paths then contract, first shrinking the little circles, then retracing the access paths. This contraction works for all the red and green strands together as a braid, since only one downstairs strand moves at a time. Lifting the contraction handles even two different lifts of that same moving strand. It fixes the reference and the old braid. This gives zero coefficient for every other red or green meridian.

**Intersections.** Two different colored components (red or green) cannot share a nonzero class of time degree zero, by independence of their meridians. Any common line therefore has a unique representative of time degree one. To compare tag coefficients, fill everything except a single stationary tag, **including** the original braid among the fillings. This leaves a product of a once more punctured page with a circle, where all reference circles are homologous and the tag meridian is nonzero. A common line requires the identical test and sheet $`(t,i)`$. Keeping just one blue component at a time then tests equality of all the displayed blue coefficients. Within the same test and sheet the displayed $`z_i`$ is literally the same. Equal coefficients suffice and the common line is unique. In particular the red and green lines coincide precisely when **all** $`g_{tj}i=i`$. The coefficients are rational even when the sheet arithmetic is in characteristic two.

## Changing the return map while preserving the test

Now apply the [point-pushing lemma](frontier-drill.md#one-more-strand-makes-the-monodromy-pseudo-anosov) to the auxiliary strand with the old page representation into $`G`$. This makes the punctured-page monodromy pseudo-Anosov. No other strand moves during the final interval. In the manifold with all other strands drilled but this one filled, each new lifted auxiliary core differs from its old vertical core by a cycle bounding an integral two-chain in the interior.

For precision, compare any two rational combinations of classes on the old boundary tori. If their difference bounded a two-chain before the push, use that chain in the filled manifold. Its intersections with every old auxiliary core are zero. The change in intersection with each new core is, up to sign, intersection of the boundary of the chain with a two-chain joining the cores. This vanishes since the boundary lies on the old tori and the joining chain is interior. By excision, zero intersection with every core says exactly that this relative two-class comes from a two-chain in the new exterior with the same boundary up to homology there. Equivalently, puncture the chain at its transverse intersections and pair the resulting opposite meridians on each tube. This argument also works in reverse. Hence the kernel of the map from the direct sum of the old boundary homologies is unchanged. The entire incidence calculation for the red and green planes survives, without needing to identify reference curves after the push.

A line shared by more than $`B+1`$ boundary images must be shared by at least two colored components. For the test and sheet just determined it occurs on either $`R_t`$ or $`2R_t`$ colored components, with at most $`B`$ extra appearances. All intervals starting at $`R_t`$ and $`2R_t`$ of width $`B`$ are pairwise disjoint. Consequently the following is an **unmarked homeomorphism invariant** of the resulting domain.

```math
 \#\{\ell: 2R_t\le n(\ell)\le 2R_t+B\}
 =\#\mathrm{Fix}_{\Omega_s}(g_{t1},\ldots,g_{tk})
 =\begin{cases}p^k &s=t,\\ 0&s\ne t.\end{cases}
```

This proves pairwise separation. Only the finite counts and the integer intervals are tested by [the checker](../research/frontier/many.py). This highly redundant construction is an existence proof. The [seven-sheet example](frontier-solid.md) is much smaller.

## Realization and data

Apply the [smooth realization lemma](frontier-smooth.md) downstairs, transporting the coverings through the bundle identification. It supplies smooth suspensions with roof one on compact domains, a full-support invariant ergodic law of positive entropy [equivalent to volume in the interior](frontier-smooth.md#physical-laws-for-a-prescribed-finite-family) on the connected regular cover invariant under the deck group, and the same conclusions by projection to the intermediate and base domains. Each embedding extends to an exterior collar where an added inward velocity, flat at the boundary, attracts uniformly. Cut off outside a slightly larger collar. After translations and rescalings the supports are disjoint, so the sum of the fields realizes all examples in one complete system. Full support and ergodicity give dense forward tails in each domain. They exclude any smaller compact invariant set attracting a relative neighborhood there.

A smooth [five-reading sensor](frontier-solid.md#six-angle-readings-or-five-scalar-readings) works because the common page downstairs is planar. It uses step $`1/4`$ with a designed scalar correction to a clock. Alternatively a generic short equally spaced [seven-reading sensor](frontier-twelve.md#seven-readings-for-a-nonsingular-flow-in-three-dimensions) embeds the nonsingular observed flow's compact state domain via delays. Pull back this field and use smooth extension across each boundary and disjoint cutoffs to obtain a single scalar function on three-space. Its restriction to the domains comes from one and the same base function. Any fiber has exactly $`D`$ states, including at the boundary. All lifted delay maps have rank three.

The [single-loop and coupling proofs](frontier-five.md#step-4-exact-information-loss) apply with the regular suspension in place of the geodesic flow. More explicitly, above a base orbit of least period $`T`$, every permutation cycle of length $`j`$ gives one orbit of least period $`jT`$. The pulled-back flow has identical germs in covering charts, including all derivatives. The label laws in a stationary coupling are constant on the $`H_s`$-orbits by ergodicity upstairs. The smallest orbit on a different type has size $`p`$. And the full page group is realized by based loops in the observed domain, so both exact thresholds follow.

The Lyapunov exponents coincide by local conjugacy with uniformly bounded differentials and inverse differentials on the compact covers. The entropy per unit time is the same on all levels. A finite fiber carries at most the logarithm of its cardinality in extra partition information for a whole orbit segment. The relative entropy rate is zero by the relative entropy formula. Apply this to time one and use the variational principle and the uniform lift of each invariant probability for topological entropy. Positive metric entropy forces a positive and a negative exponent by the entropy inequality in both time directions. The flow direction has exponent zero. This last assertion concerns the specified ergodic laws. The physical laws describe almost all starts in the interiors. The exterior collars approach the boundary and need not share those statistics.
