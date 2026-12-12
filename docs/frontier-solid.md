# Two chaotic solids with exactly the same angle readings

[Three-dimensional experiment](frontier-three.md) · [Common covers and topology](frontier-plykin.md) · [Integer checks](../research/frontier/solid.py) · [Stationary prediction](frontier-tracking.md)

Two smooth autonomous vector fields on $`\mathbb R^3`$ have compact attracting sets $`M_P,M_L`$ that are **not homeomorphic**. Each has interior, a dense orbit, dense periodic orbits and entropy $`\log(57+\sqrt{3248})`$ per unit time. The same physical sensor in both systems reads a single number,

```math
 h(X,Y,Z)=\frac{X}{\sqrt{X^2+Y^2}} .
```

Both sets lie away from the sensor axis. Every possible continuous-time record on the first occurs on the second and conversely. This includes the assignment of primitive periods to the records, with multiplicities. Six measurements spaced $`1/5`$ time units apart recover the full state in a common three-dimensional quotient. A different scalar function works with five readings. We also give a generic seven-sample argument. Each such state has seven lifts in each solid, even given the entire past and future record. In particular the measurement locally resolves all three directions. The choice of angle requires a coordinated placement of the two systems.

Under a specified full-support invariant law on the first system, any stationary coupling preserving the readings has probability at most **one third** of correctly predicting the second state from the first by any measurable rule. Equality is possible.

These are solid neighborhood attractors. The [thin construction](frontier-plykin.md) addresses a different requirement on the geometry. The flow on the solid has neutral boundary dynamics and is not uniformly hyperbolic. The direct construction uses a transported law. A [second realization](#a-physical-law-on-the-interiors) gives a physical law on each interior.

## The common topological input

Start with the sphere minus four points, presented as the torus modulo $`z\mapsto-z`$ with the four images of half-lattice points removed. Use the positive hyperbolic automorphism

```math
 A=\begin{pmatrix}1&4\\0&1\end{pmatrix}
 \begin{pmatrix}1&0\\28&1\end{pmatrix}
 =\begin{pmatrix}113&4\\28&1\end{pmatrix},
 \qquad \lambda=57+\sqrt{3248}.
```

The [point and line covers](frontier-plykin.md#the-two-seven-sheeted-covers) use the action of $`G=\mathrm{GL}(3,2)`$ on the seven points and seven lines of the Fano plane. We use the same marking of the punctures and the same lift of the product of twists, through its isotopy to the action of $`A`$. The two twists have powers 2 and $`-14`$. They lift to the regular cover as well, commuting with $`G`$, since the exponents are multiples of the corresponding orders 2 and 7. Equivalently, on each annulus lift a twist through a cyclic cover of degree $`e`$ using its exponent divided by $`e`$. This lift is the identity off the twist annuli.

Here are the facts about the resulting punctured pages used below.

* Both seven-sheeted pages are planar and have sixteen ends apiece. The lifted maps fix all ends individually. The regular page is connected. These statements persist along the lifted isotopy.
* Compactify each end by a circle, allowing boundary points to move within their circles. The pure mapping classes give [embedded mapping tori](frontier-plykin.md#embedding-the-suspensions). The [cup product test](frontier-plykin.md#the-cup-product-test) counts 85 and 517 nonzero degree-one classes with multiplication of rank one over $`\mathbb F_2`$. Thus the resulting compact three-manifolds have different cohomology rings. This calculation depends only on the mapping classes of the punctured pages. Their interiors determine the cohomology rings since removing boundary collars is a homotopy equivalence.

The only change in this article is how the dynamics approach the ends. We retain the entire compact page as a section of the attractor.

## A smooth slowdown with a direct conjugacy proof

The idea of slowing a hyperbolic map near distinguished points is classical, as in [Gerber and Katok](https://doi.org/10.24033/asens.1424). Here a moving family of centers gives a short proof of the particular conjugacy we need.

Use real expanding and contracting eigen-coordinates, retaining the original torus lattice $`\Lambda`$ in those coordinates. Put $`D=\mathrm{diag}(\log\lambda,-\log\lambda)`$, so $`e^D=A`$ in this basis. For $`0\le t\le1`$ mark all centers $`c=e^{tD}p`$ with $`p\in\tfrac12\Lambda`$. Center separations have a uniform positive lower bound. Choose a smooth nondecreasing function $`\psi(s)`$ for $`s\ge0`$ that equals $`s`$ near zero and reaches one within a radius so small that the support disks of the corrections below are disjoint at each time. Use the time-one map $`F`$ of

```math
 \dot z=D\,L_t(z),\qquad
 L_t(z)=z+\sum_c(\psi(|z-c|^2)-1)(z-c).
```

The sum is locally finite. The smooth vector field has at most linear growth. Centers follow their prescribed paths. Translating an initial point by $`p\in\tfrac12\Lambda`$ translates its trajectory by $`e^{tD}p`$ by uniqueness. The field is odd. Thus $`F`$ descends to an odd torus diffeomorphism fixing the four half-lattice classes, since $`A`$ reduces to the identity modulo two. Replacing $`\psi`$ by $`(1-s)+s\psi`$ for $`0\le s\le1`$ gives an isotopy $`F_s`$ relative to those four points, with $`F_0=A`$.

For two distinct solutions write $`\Delta=z-z'`$, $`Q(\Delta)=\Delta_1^2-\Delta_2^2`$. Then

```math
 \frac{d}{dt}Q(\Delta)
 =2\log\lambda\,\langle \Delta,L_t(z)-L_t(z')\rangle>0 .
```

The Jacobian of $`L_t`$ is the identity off the disks. Inside it is $`\psi I+2\psi'(z-c)(z-c)^\top`$, positive definite except possibly at the center. Integrate along the segment joining the points. This works throughout the isotopy. The gain in $`Q`$ over one step is uniformly positive for initial differences in any fixed compact annulus by continuity and simultaneous lattice translation. Consequently two distinct lifted points cannot stay a bounded distance apart at all integer times. Otherwise the bounded increasing sequence of $`Q`$ values would have differences tending to zero at both ends, forcing the point separations to tend to zero in both directions. Strict increase precludes this.

For completeness construct the conjugacy in the plane. Write $`z_j=F_s^j z`$ and $`e_j=z_{j+1}-Az_j`$. The errors are bounded uniformly by lattice periodicity and compactness of the parameter interval. There is a unique bounded correction satisfying $`u_{j+1}=Au_j-e_j`$,

```math
 u_j^+=\sum_{l\ge0}\lambda^{-l-1}e_{j+l}^+,
 \qquad
 u_j^-=-\sum_{l\ge1}\lambda^{1-l} e_{j-l}^- ,
```

where the superscripts denote expanding and contracting coordinates. These series converge uniformly. Hence $`H_s(z)=z+u_0`$ is continuous in the point and parameter and satisfies $`H_sF_s=AH_s`$. It is odd, fixes the half-lattice and commutes with its translations. It is injective by the separation argument. It is onto by applying Brouwer's theorem to $`z\mapsto y-(H_s(z)-z)`$ on a sufficiently large ball about $`y`$. Bounded displacement makes it proper, so it is a homeomorphism.

The path $`H_s`$ starts at the identity and descends to the punctured sphere. Lift this path starting at the identity on the regular cover. It commutes there with every deck transformation by uniqueness of path lifting. Conjugation of the chosen lift of $`A`$ by these lifted homeomorphisms gives precisely the isotopy lift of $`F_s`$, again by uniqueness. We have therefore retained the linear dynamics up to topological conjugacy on the open pages of all three covers. No extension of this conjugacy to the added circles is required.

## Adding the boundary and the attracting side

Near a center the displacement $`w=z-c`$ satisfies $`\dot w=D|w|^2w`$ for sufficiently small initial radius throughout the unit step. Write $`w=r(\cos\alpha,\sin\alpha)`$ and set $`r=\exp(-1/R)`$ with $`R>0`$. On the quotient use angle modulo $`\pi`$. In these coordinates the equations are

```math
 \dot R=R^2 e^{-2/R}\log\lambda\cos(2\alpha),
 \qquad
 \dot\alpha=-e^{-2/R}\log\lambda\sin(2\alpha).
```

Both right sides extend smoothly and vanish to all orders at $`R=0`$. The base map extends by the identity. On a degree-$`e`$ annular lift the angle has period $`e\pi`$. The return extends by a rotation through an integer multiple of $`\pi`$, with an infinitely flat remainder. Indeed the lift of the local equation itself approaches the identity, and any other lift differs by a constant deck rotation. On the regular cover these formulas commute with the deck action also at the boundary.

Add a collar $`-\eta\le R\le0`$ to each end. Use the same boundary rotation there and the time-one radial map of

```math
 \dot R=\exp(-1/R^2-1/(R+\eta)^2)
 \qquad(-\eta\lt R\lt0)
```

with zero endpoint values. This glues smoothly with all derivatives. It extends the base and lifted maps compatibly, with the original covering degrees unchanged. The compact inner page $`R\ge0`$ is invariant with equality and attracts an open neighborhood uniformly. For any fixed $`0<a<\eta`$, the initial interval $`[-a,0]`$ maps to $`[R_n(-a),0]`$, where $`R_n(-a)`$ increases to zero. The image of the enlarged page cut at $`-a`$ is strictly inside it. The nested forward images intersect precisely in the inner page.

Suspend each enlarged map with roof one, identifying $`(x,1)`$ with $`(F(x),0)`$ in the appropriate page. The vector field in these charts is $`\partial_t`$. The suspension of the inner page is a compact invariant set attracting a neighborhood uniformly. This follows by the same return argument, with the intermediate times bounded by one and the flow uniformly continuous on a compact collar. The resulting two attractors are the three-manifolds described above.

## Dynamics on the solids

We detail the invariant law because transitivity need not follow from lifting a transitive system through a finite cover.

First use the linear dynamics on the punctured pages, including the regular one. Fill the missing points by conical points for the flat path metric. The path metric has compact completion, and the lifted map extends continuously there. Give the open page its normalized pullback of flat area, which the map preserves. This law is ergodic by the following [Hopf argument](https://people.math.harvard.edu/~ctm/home/text/class/harvard/275/24/html/base/ergodic/course.pdf). In a regular rectangle in the expanding and contracting directions take any continuous function on the completion. Almost everywhere its forward and backward Birkhoff averages exist and agree. Along a contracting segment the forward images have lengths tending to zero, since every iterate of that open-page segment remains in the open page and contracts by $`\lambda^{-1}`$. Forward averages therefore agree wherever defined on that segment. The analogous backward statement holds along expanding segments. Fubini's theorem now makes the common average constant almost everywhere on the rectangle. Connectedness and positive-area overlaps give a single constant across the page. A countable dense family of continuous functions suffices for ergodicity.

Transport this probability by the open-page conjugacy and give the added circles measure zero. It has full support even on the compact page. Its suspension with uniform time is ergodic under the full flow, since a flow-invariant function is constant in time along the fibers and its restriction to a section is return-invariant. Typical forward orbits visit every member of a countable open basis. Periodic points are dense as well. Rational torus points outside the half-lattice are periodic, and a return to a point below permutes a finite fiber above it. The dense set survives conjugation and suspension.

The entropy is exact. The linear torus map has topological entropy $`\log\lambda`$, for example by covering a fundamental region with rectangles of fixed small contracting width and expanding width proportional to $`\lambda^{-n}`$ for $`n`$ iterates. Conversely, for resolution small enough that lifting consecutive close points never changes the nearest lattice translate, a dynamical ball has area at most a constant times $`\lambda^{-n}`$.

Here is the entropy comparison used in passing to the solids. For a continuous semiconjugacy of compact systems suppose that for each finite open cover of the upstairs space there is a uniform bound $`q`$ on the number of length-$`n`$ names needed to cover any single fiber, independent of $`n`$. A name denotes one intersection of the successive inverse images of members of the cover. For fixed $`n`$, by compactness each such union also covers the preimage of a neighborhood of the base point. Choose a finite cover of the base by these neighborhoods. Iterating in blocks of $`n`$ costs at most a factor $`q`$ per block beyond the covering numbers for the base under its $`n`$-th power. Thus the upstairs entropy for this open cover is at most the downstairs entropy plus $`(\log q)/n`$. Let $`n`$ grow and use the converse inequality for a factor.

Apply this first to the quotient of the torus by sign, then to the slowed map on the filled sphere by conjugacy. The projection from each compact blown-up page to that sphere has finite fibers of uniformly bounded size except over the four centers. There the fibers are finite unions of boundary circles on which the maps act by rotations in angle coordinates. The required uniform bound follows by covering those circles by short arcs using a Lebesgue number. Finally the time-one map of each suspension is a finite-to-one factor of the product of the page map with the identity on the closed unit interval. The interval adds zero entropy. This proves the claimed entropy per unit time.

The transitive interior also shows uniqueness within the attracting neighborhood in the following sense. No proper closed subset of either solid attracts a neighborhood of itself. Any such neighborhood meets the interior in an open set containing a point with dense forward tails.

## One physical sensor in ordinary three-space

Embed each enlarged suspension by the [planar braid construction](frontier-plykin.md#embedding-the-suspensions), with its time coordinate $`\theta=t\bmod1`$ as azimuth in turns around the vertical axis. This placement works also for the base suspension $`B`$. Indeed the outer boundary is preserved. Cap each interior hole by a disk, extending the boundary rotation by the same rotation on the disk. In the collar coordinates the deviation from that rotation is flat at the seam. Use an isotopy of the resulting orientation-preserving disk map to the identity to place the page at successive angles. Choose the isotopy constant near the two endpoints so the suspension charts are smooth at the seam. Use a solid torus of revolution away from the axis.

We will alter each placement by the same small phase correction from the base. Write $`p`$ for the relevant projection to $`B`$, $`T`$ for the base time-$`1/13`$ map, and $`f`$ for a small smooth real function on $`B`$. At each point upstairs rotate its Euclidean position about the axis by $`f\circ p`$ turns. For sufficiently small $`C^1`$ norm this is still an embedding by openness of embeddings of a compact manifold. Both sensors now read the pullback of

```math
 g(q)=\cos(2\pi(\theta(q)+f(q))).
```

The observer in physical space always uses the same cosine of azimuth. The adjustment is to the placement of the flows. Choose the systems in disjoint annular regions if both are to coexist in a single vector field. Push the suspension vector fields forward and cut them off smoothly near the outer collar boundaries, keeping them unchanged on a closed neighborhood of the attractors. Extend by zero to all of $`\mathbb R^3`$. A cutoff away from the two annular regions can likewise make the sensor globally smooth. Statements about observations concern the attractors, not the artificial stationary region outside the cutoffs.

### Why seven samples suffice

Use for $`f`$ the restrictions of polynomials of total degree at most thirteen in the original embedded base coordinates. Almost every coefficient vector in a sufficiently small ball works. The argument is a finite-dimensional version of [delay embedding](https://math.gmu.edu/~tsauer/pre/embedology.pdf) with the cosine constraint imposed.

Take $`\|f\|_\infty<1/104`$. The seven sample positions $`q,Tq,\ldots,T^6q`$ have phases separated modulo one by at least $`1/13`$ before correction. At most one corrected phase can be critical for cosine, since distinct phase differences before correction have distance at least $`1/26`$ from any multiple of a half turn.

Suppose two distinct states $`q,q'`$ of the base give the same seven samples.

* If the two lists of sample positions intersect then $`q'=T^j q`$ for $`0<|j|\le6`$. At equal times the corrected phases cannot agree modulo one since their original difference is $`j/13`$. Equality of cosines therefore requires the two phases to sum to zero modulo one at every time. The uncorrected sum advances by $`2/13`$ per sample, and the change of its correction has magnitude below $`4/104`$. This is impossible.
* Otherwise all fourteen positions are distinct. For each of the $`2^7`$ sign choices the seven equalities are linear congruences in the corrected phases. Their derivatives with respect to the polynomial coefficients have rank seven. Indeed arbitrary values can be prescribed at fourteen points by interpolation on a linear coordinate separating the points. The state pairs have dimension six. The joint solution set in coefficients and pairs therefore projects to a null set of coefficients, by the dimension bound for smooth images. Work in phase charts and take a countable union, including separate boundary strata.

For immersion use a unit tangent vector at a base point. The point and vector together have dimension five. Vanishing of the seven measurement derivatives requires vanishing of the corrected phase derivatives at some six positions since at most one cosine is critical. The six tangent vectors transported there are all nonzero. The six conditions are independent in the coefficients. To prescribe a gradient at one of the six positions use a linear function vanishing there times the squared product of five affine factors, each vanishing at a different other position and normalized to one at the chosen point. This polynomial has degree eleven and zero gradient at the other positions. The same projection argument gives a null set for each choice of six. At the boundary this uses the full tangent space of the smooth manifold with boundary.

Thus the delay map embeds the compact base and is locally invertible onto its image in smooth coordinates. Upstairs the delay map is its composition with a seven-sheeted local diffeomorphism. The proof gives an open set of working phase corrections. It makes no claim that unrelated perturbations of the two physical systems preserve their exact equality of records.

## Six angle readings or five scalar readings

There is also a direct design with fewer samples. It works for any of the compact roof-one suspensions here whose **base page is planar**. Choose smooth planar coordinates $`x=(x_1,x_2)`$ embedding that page in the unit disk, including its boundary. Use phase $`t\in[0,1]`$ in turns. The formulas vanish in their page dependence near both seams, so they allow any smooth return.

Use one of these two rows, with $`\delta=1/q`$ and $`0<\epsilon\le10^{-4}`$.

| Readings | $`q`$ | $`a`$ | Scalar function |
| --- | ---: | ---: | --- |
| Six, cosine of azimuth | 5 | $`1/20`$ | $`\cos(2\pi(t+\epsilon u(x,t)))`$ |
| Five, additive | 4 | $`1/8`$ | $`\cos(2\pi t)+\epsilon u(x,t)`$ |

Take $`q+1`$ equally spaced samples, including both endpoints of one unit of time. Choose a smooth cutoff $`0\le w\le1`$ equal to one on $`[a,a+2\delta]`$ and supported in $`[a-\delta/10,a+2\delta+\delta/10]`$. Set

```math
 u(x,t)=w(t)\left(x_1\cos\frac{\pi(t-a)}{2\delta}
                   +x_2\sin\frac{\pi(t-a)}{2\delta}\right).
```

**Recovering the phase.** With $`u=0`$, the first two samples are a linear map of the unit-circle point $`(\cos(2\pi t),\sin(2\pi t))`$. Its smaller singular value is $`\sqrt{1-|\cos(2\pi\delta)|}\ge1/\sqrt2`$. Each reading changes by at most $`2\pi\epsilon`$. Equal sample vectors therefore imply a chord distance at most $`8\pi\epsilon`$, or a phase distance at most $`2\pi\epsilon<0.001`$ turns.

Enlarge the support interval by $`0.001`$ at both ends. For one of these phases, all grid positions outside the enlarged interval are pure cosine samples for **both** phases. The $`q`$ distinct grid phases have spacing $`\delta`$. The enlarged interval has length less than $`3\delta`$, so it meets at most three consecutive grid positions. For $`q=5`$ there are two consecutive pure slots in cyclic order. They recover the phase exactly by the same two-row linear inversion. This also works for $`q=4`$ unless three positions meet the enlarged interval. In that case the first of those three lies in $`[0.099,0.151]`$. The remaining pure slot is in $`[0.849,0.901]`$, where cosine is strictly monotone with nonzero derivative even after allowing the other phase's displacement. One slot now suffices.

**Recovering the page point.** There is a grid phase in $`[a,a+\delta)`$. The samples include this phase and its successor consecutively in real time, since $`q+1`$ samples include all $`q`$ directed edges of the cyclic grid. The pair lies in $`[a,a+2\delta]`$, away from the seam, so both sample the same page point. For the additive formula subtract the clock term. For the angle formula invert cosine on the first half turn, possible since the support lies in $`[0.03,0.47]`$ before the small correction. The two recovered linear projections have orthogonal unit directions. They determine the point. Applying the known inverse flow recovers the initial state.

These inversions are smooth locally. The chosen pure slots have a strict margin from the support and the chosen active pair has nonzero weights in a neighborhood. If necessary divide by the known weights there. This gives rank three also at the boundary. Compactness gives a smooth embedding of the base by its sample vector. Every lifted sample map then has rank three.

In the six-reading construction take $`f=\epsilon u`$ in the [azimuth placement](#one-physical-sensor-in-ordinary-three-space), reducing $`\epsilon`$ if necessary to keep the embeddings. Both solids then use exactly the same ambient cosine of azimuth. In the five-reading construction pull the scalar function back by each covering. On disjoint embedded compact domains these functions extend to one smooth ambient function by collars and cutoffs. In particular the [many-domain examples](frontier-many.md) use planar coordinates only downstairs. No assumption on the genus or the azimuth of the embedded covers enters that version. These sample counts are sufficient. We make no minimality claim.

## What agrees and what separates

Each of these sample vectors embeds the base solid in the delay-coordinate space. Equality of records is therefore exactly equality of the initial base state. Identical future and past records follow by the common dynamics. Both maps to the base are coverings, including at the boundary, with the angular lifts described above. Thus any finite or infinite record on one side also occurs on the other.

A primitive closed orbit of the base has a monodromy element $`g\in G`$ after a frame is chosen in the regular cover. Its permutation on points and its permutation on lines have identical cycle types. Indeed the numbers of fixed nonzero vectors and covectors of each power agree by equality of the ranks of a matrix and its transpose, and fixed counts for all powers recover cycle lengths by divisor subtraction. Each cycle of length $`d`$ gives one lifted primitive orbit whose period and record are multiplied and repeated by $`d`$, respectively. This comparison is made separately over each base orbit, including the closed boundary trajectories. It matches actual trajectories even when there are infinitely many of a given period. Poincaré map germs agree in common local coordinates by the covering projection, also on the exterior side of the boundary since the collars are lifted compatibly. In particular corresponding multipliers agree.

Transport around **two** loops from one base state gives a different answer. Take the first two [peripheral generators](frontier-plykin.md#the-two-seven-sheeted-covers) in a page based at a common interior point. In the point action three labels return unchanged under both loops. In the line action only one does. Hence one simultaneous relabeling cannot exist. These paths lie in the observed attracting set itself, and the delay embedding transports them to loops in the space of readings. They are controlled continuations, rather than individual forward trajectories. The distinction from [thin hyperbolic sets](frontier-three-limit.md) is essential.

## Optimal joint prediction

Fix the invariant probability on the point solid constructed above. Consider any stationary joint law of states on the two solids supported on pairs with equal readings at all times. Let $`X`$ be the regular suspension over the base solid and $`H`$ the stabilizer of a point in $`G`$. Let $`\mathcal L`$ be the set of seven lines. Then pairs with equal records are the diagonal quotient

```math
 (X\times\mathcal L)/H .
```

Here a point of $`X`$ determines a frame on the common fiber and $`H`$ changes the frame without changing the first state. The flow upstairs changes only the $`X`$ coordinate. The ergodic full-support law on $`X`$ projects to the prescribed law on the first solid. It is $`G`$-invariant by the flat construction and the equivariant conjugacy.

Lift the joint law by choosing a representative uniformly in each $`H`$-orbit. This preserves stationarity since the flow transports these finite orbits bijectively. The resulting $`X`$ marginal equals the specified regular law by uniqueness of the uniform lift. Conditioning on the unchanging line label decomposes this ergodic marginal into invariant probabilities. All positive-weight conditionals must therefore equal that marginal. The lifted joint law is a product with an $`H`$-invariant distribution of line labels. Conversely all these products give admissible joint laws. Each projects on the line side to the same full-support probability, the projection of the regular law.

There are exactly two $`H`$-orbits on lines, the three through the chosen point and the four missing it. Transitivity on each follows by extending a basis for a flag or a direct sum. Conditional on the exact first state the label probabilities are thus constant on each of these orbits, in any measurable frame. Such frames exist by choosing the first of finitely many local sections on a finite cover by charts. Every atom has mass at most $`1/3`$. The bound is attained by choosing the uniform distribution on the incident lines and predicting one in a measurable frame. The minimum conditional Shannon entropy is $`\log_2 3`$ bits. Knowing the first trajectory for all real times gives no improvement because the first state already determines it. Conditional on the common reading record alone each system has seven equally likely states.

The bound assumes stationarity for the continuous flow. It does not assert independence between successive times, a positive entropy rate for the ambiguity, or impossibility of a nonmeasurable orbit-by-orbit choice.

## A physical law on the interiors

For a version in which almost every initial state for volume **inside** each solid samples the prescribed law, use the [simultaneous smooth realization](frontier-smooth.md#physical-laws-for-a-prescribed-finite-family) in place of the moving-center slowdown. Include the regular cover as well as both seven-sheeted ones before doing the smoothing. Its hypothesis holds for four ends. The displayed matrix induces a pseudo-Anosov map on the marked sphere with four one-prong ends, by descending its two invariant measured linear foliations through the sign quotient.

Transport the same lifts through the compact-page isotopy, keeping the same topology and peripheral monodromies. The projected smooth probabilities of that construction are deck invariant on the regular page, ergodic for the lifted returns and equivalent to volume on the suspended interiors. They have positive metric entropy. The angle placement, sampling proofs and optimal prediction argument apply again to these flows. The two new systems match each other. Equality to the individual signal values of the original slowdown is not asserted. Exterior collar points approach boundary cycles.

## Reproduction and scope

Run these commands from the repository root.

```sh
python research/frontier/plykin.py
python research/frontier/solid.py
```

The first checks the common finite topology and transport calculations. The [second](../research/frontier/solid.py) verifies the matrix arithmetic, all stabilizer orbits, the phase separations, sample dimensions and pulse windows. The arguments for smooth realization, transitivity, generic polynomial choice and stationary prediction are mathematical proofs. No particular numerical drawing, polynomial coefficient vector or typical floating-point orbit is used.

The construction uses established ingredients, including smooth models of pseudo-Anosov maps, finite covers with equal single-loop data and delay embeddings. Its specific conclusions depend on the shared annular placement, the topology of these two covers and the common lifted dynamics. No general assertion about arbitrary sensors or priority for the combination is implied.
