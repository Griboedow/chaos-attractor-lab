# Two hyperbolic attractors in three-space that agree on every marked cycle

[Three-dimensional results](frontier-three.md) · [Exact verifier](../research/frontier/plykin.py) · [Higher thresholds](frontier-five.md) · [Position measurements](frontier-twelve.md) · [Dimensional limits](frontier-three-limit.md)

There are two smooth autonomous flows on $`\mathbb R^3`$ with compact connected topologically transitive hyperbolic attractors. Both attractors have topological dimension two and empty interior. Their common Hausdorff dimension can be prescribed arbitrarily in $`(2,3)`$. They are **not homeomorphic**. A scalar sensor on each gives the same set of entire signals, even with the least period and the smooth return germ of every periodic orbit attached. Seven samples recover a point in the common three-dimensional observation space locally and globally there, leaving seven possible lifts.

The experiment has a sharp two-loop threshold in the surrounding observation region. One loop can always be matched. Around two particular loops **three** sheets come back unchanged in the first system and **one** in the second. The intrinsic topological test uses multiplication in cohomology. The two counts are **85 and 517**. This difference survives arbitrary homeomorphisms of the attractors, even ones that disregard both sensors and time.

The return maps are lifts of one modified torus map. An explicit group calculation gives the two covering actions. A separate geometric argument makes both suspensions fit into ordinary three-space. Claims about records concern the indicated attractors and their common local model. We impose no matching condition on the arbitrary extensions outside that model.

## The two seven-sheeted covers

Let $`S`$ be the oriented sphere punctured at four points. Take positively oriented peripheral generators in consecutive order with product one. Use the standard adjacent pair curves $`a,b`$ around the first two and middle two punctures, respectively, meeting twice. With suitable paths from a common basepoint the corresponding peripheral products are $`AB,BC`$. In all permutation products the rightmost factor acts first.

Use nonzero binary columns indexed by $`x_1+2x_2+4x_3`$. The entries below give the images of columns 1 through 7.

| Peripheral transformation | 1 | 2 | 3 | 4 | 5 | 6 | 7 | Order |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| A | 1 | 2 | 3 | 6 | 7 | 4 | 5 | 2 |
| B | 1 | 2 | 3 | 7 | 6 | 5 | 4 | 2 |
| C | 4 | 3 | 7 | 1 | 5 | 2 | 6 | 4 |
| D | 4 | 6 | 2 | 5 | 1 | 3 | 7 | 3 |

These are linear and generate $`G=\mathrm{GL}(3,2)`$, of order 168. Their product is one, with $`AB`$ of order two and $`BC`$ of order seven. The [verifier](../research/frontier/plykin.py) checks all these facts by integer arithmetic. The first action is on points, the second on lines, represented by nonzero covectors under $`g^{-\mathsf T}`$. Both are transitive.

The two covers $`S_P,S_L`$ are punctured spheres. In either action the peripheral permutations have 5, 5, 3 and 3 cycles, so the cover has 16 punctures. Its Euler characteristic is $`7(2-4)=-14=2-16`$. This proves genus zero. Also use the connected regular cover $`S_G`$ given by the kernel of the representation. All three are unbranched on the punctured sphere.

Every element induces permutations of equal cycle type on points and lines. For every power the two fixed counts are equal by equality of the nullities of $`g^j-I`$ and $`g^{-j\mathsf T}-I`$. The counts for all powers recover cycle lengths by divisor subtraction. Yet $`A,B`$ together fix points 1, 2 and 3, while the two dual maps fix only covector 4. Thus no simultaneous relabeling works. Among the $`168^2`$ ordered pairs of group elements, 4,452 differ already in common fixed count.

## A pure lift of a hyperbolic mapping class

Take the mapping class

```math
 f=T_a^{2}T_b^{-14}.
```

Here the twists have the same handedness before applying the exponents. A twist to power $`n`$ in a narrow annulus lifts on an annulus of degree $`e`$ as a twist to power $`n/e`$ when $`e`$ divides $`n`$. Indeed the model adds $`n`$ turns times a transverse cutoff to the angular coordinate, and the covering multiplies angles by $`e`$. The lifts can therefore equal the identity off the twist annuli. This holds for the regular cover as well as both degree-seven covers. The regular lift commutes with the deck action, by the local formula or by checking one whole fiber outside the annuli. Each lifted map fixes every puncture.

Here is a concrete torus model. The quotient of $`\mathbb R^2/\mathbb Z^2`$ by $`z\mapsto-z`$ is the pillowcase sphere with four marked images of the half-lattice. Mark the points in order $`(0,0),(1/2,0),(1/2,1/2),(0,1/2)`$. Take $`a,b`$ from horizontal and vertical midlines, so each lifts to a pair of parallel circles. One twist about $`a`$ is represented upstairs by $`(x,y)\mapsto(x+\phi(y),y)`$ with $`\phi`$ odd, $`\phi(y+1)=\phi(y)+2`$, zero near 0 and one near $`1/2`$. Take one transition in each half, exchanged by negation. Interpolating $`\phi`$ to $`2y`$ fixes the four marked points modulo the lattice throughout. Rotation gives the perpendicular twist with shear $`-2x`$. Consequently the following matrix induces $`f`$ downstairs up to isotopy fixing the punctures.

```math
 M=
 \begin{pmatrix}1&4\\0&1\end{pmatrix}
 \begin{pmatrix}1&0\\28&1\end{pmatrix}
 =
 \begin{pmatrix}113&4\\28&1\end{pmatrix}.
```

We use the displayed product throughout. Its eigenvalues are $`\lambda=57+\sqrt{57^2-1}`$ and $`\mu=1/\lambda`$. Both eigendirections have irrational slope.

Any smooth representative on the punctured sphere obtained by an isotopy of these homeomorphisms lifts by lifting that isotopy starting at the chosen multitwists. The regular lift still commutes with the deck action by uniqueness of the lifted isotopy. The induced permutation of punctures remains trivial. In particular this applies to the following modification.

## Making an attracting set on the sphere

Choose linear eigencoordinates $`(s,u)`$ around each of the four fixed points upstairs, stable coordinate first. Modify $`M`$ in four disjoint small neighborhoods. In these coordinates the new map $`F`$ is

```math
 (s,u)\longmapsto
 \left(\mu s+(\lambda-\mu)\epsilon p(s/\epsilon)q(u/\epsilon),
       \lambda u\right).
```

Use smooth functions as follows.

* $`q`$ is even, takes values in $`[0,1]`$, equals one on $`[-1/4,1/4]`$ and vanishes outside $`(-1/2,1/2)`$.
* $`p`$ is odd, compactly supported, equal to the identity on $`[-1/4,1/4]`$, with $`p'\le0`$ for $`|s|\ge1/2`$ and $`p'>-\mu/(2(\lambda-\mu))`$ everywhere. To construct it on the positive half-line, integrate a nonnegative smooth cutoff of one supported below $`1/2`$, then taper the resulting constant smoothly to zero over a sufficiently long interval. Reflect oddly.

Fix the functions first and take $`\epsilon`$ so small that the supports and their images fit in the coordinate neighborhoods. The stable derivative is positive, as it is throughout interpolation of the added term from zero. Each map is a local diffeomorphism of degree one, hence a diffeomorphism. It commutes with negation. In a disk of radius $`\epsilon/4`$ the map is scalar expansion by $`\lambda`$. Use the square of the complex coordinate $`s+\mathrm i u`$ as the quotient coordinate there. The quotient map is smooth at the source, acting by multiplication by $`\lambda^2`$. Elsewhere the quotient on the punctured surface is a smooth local diffeomorphism.

Remove the four open eigencoordinate disks of radius $`\epsilon`$ from the torus, leaving a compact connected surface $`K`$. Since $`\lambda>4`$, each removed disk pulls back to the concentric disk of radius $`\epsilon/\lambda`$. Thus $`F(K)\subset\mathrm{int}(K)`$. On $`K`$ the stable derivative is at most $`\mu`$, because a positive contribution requires both scaled coordinates to have magnitude below $`1/2`$. The set

```math
 \Lambda=\bigcap_{j\ge0}F^j(K)
```

is compact, connected and attracts $`K`$ uniformly by nested compactness. Its complement consists of points tending to a source in reverse time. On $`\Lambda`$ the derivative in the fixed eigenbasis is upper triangular with diagonal $`(a(x),\lambda)`$, where $`0\lt a(x)\le\mu`$, and bounded off-diagonal entry $`b(x)`$. The stable line is constant and uniformly contracted. The unstable line has slope $`z`$ relative to the second axis given by

```math
 z(Fx)=\frac{a(x)z(x)+b(x)}{\lambda}.
```

This is a contraction on continuous slope functions in the supremum norm. The resulting bounded slope gives uniform expansion on the graph of that line. This proves hyperbolicity.

The base attractor is the quotient by negation. Taking its full inverse image in each of the three punctured covers gives compact hyperbolic attracting sets, with the corresponding lifted trapping surfaces. In the compactified covers the maps extend smoothly at every puncture. In a local degree-$`e`$ power chart the lift is a dilation by $`\lambda^{2/e}`$ followed by a fixed rotation. In particular every added point is a source.

## Dense periodic points and transitivity

The stable modification above has a direct semiconjugacy to $`M`$. Choose the lift $`\widetilde F(x)=Mx+v_s\psi(x)`$ with $`v_s`$ the stable eigenvector and $`\psi`$ bounded and periodic. The following limit is uniform because successive differences are bounded by $`\mu^j\|\psi\|_\infty\|v_s\|`$.

```math
 \widetilde h(x)=\lim_{j\to\infty}M^j\widetilde F^{-j}(x),
 \qquad \widetilde h\widetilde F=M\widetilde h .
```

It differs from the identity by a bounded periodic displacement along $`v_s`$. On each stable affine line it is a nondecreasing surjection, since every approximant is increasing there and the displacement is bounded. Fibers upstairs are uniformly bounded closed intervals, possibly singletons. Lattice equivariance gives one such interval modulo translations for each fiber downstairs. The half-lattice points are fixed by $`\widetilde h`$.

Here are details on the restrictions of the fibers to $`\Lambda`$.

1. No nondegenerate interval in a fiber can lie wholly in $`\Lambda`$. Its backward iterates would grow at least as $`\mu^{-j}`$ in lifted stable length, contradicting the uniform fiber bound.
2. Any point tending backwards to a source lies in the interior of a fiber along its stable line. Indeed some backward iterate lies in the source disk. There backward iterates are scalar contractions. The limit formula there gives projection along the stable axis onto the unstable line through the lifted source, and the original map takes stable intervals to stable intervals.
3. Within a fixed lifted fiber all points in the backward basins are on the same lifted branch of such a basin. To see this, take a backward iterate in a source disk centered at a half-lattice point $`p`$. The original fiber value lies on the affine unstable line through $`M^j p`$, by the limit formula. Two possible such centers on one unstable line must coincide, since its slope is irrational. Thus any two basin points in the fiber enter the same lifted source disk at a common sufficiently late backward iterate. The stable interval between them then lies in that disk by convexity and monotonicity.

Consequently basin points form a dense open interval in each nondegenerate fiber, with just its two endpoints left in $`\Lambda`$. Singleton fibers belong to $`\Lambda`$. Nontrivial fibers can occur only above the projected unstable lines of the four sources. These lines intersect each stable line in at most countably many points, so singleton fibers are dense in $`\Lambda`$ by approaching the endpoints along that line from the outside.

Rational torus points other than the four sources miss those unstable lines and are periodic for $`M`$. Their unique preimages are periodic for $`F`$ and dense in $`\Lambda`$. Indeed a neighborhood of a singleton preimage contains the entire inverse image of some neighborhood of its value by compactness. This proves periodic density without assuming the modification preserves ergodicity.

The trapped sets in the quotient and its covers also have dense periodic points. Over a periodic point, an iterate permutes a finite fiber. Each lifted trapping surface is connected, since removing disjoint end collars from a connected punctured surface preserves connectedness. Their nested intersections are connected. In each compactified surface the closure of the periodic points consists of the trapped set and the finitely many isolated sources, and is hyperbolic. The [spectral decomposition theorem of Smale](https://www2.math.ethz.ch/will-merry/files/Merry%20-%20Sixty%20Lectures%20of%20Dynamical%20Systems%20%282020%29.pdf) gives finitely many disjoint compact transitive pieces. A connected trapped set can meet only one piece, and a transitive piece cannot mix an isolated fixed source with other points. Hence each trapped set is transitive, including the one in the regular cover.

For completeness, $`\Lambda`$ has empty interior. Every nonempty open set would contain a stable interval whose backward images are contained in $`K`$ and grow without bound. Sufficiently long stable intervals meet a removed disk, uniformly in the initial point by minimality of the irrational linear flow and compactness. The stable slices of the attractor therefore contain no intervals and have topological dimension zero. The local product structure of a hyperbolic attractor gives a zero-dimensional transversal times an unstable interval. This dimension-one description persists under our local covering charts. Suspension adds one interval direction, giving topological dimension two and empty interior.

Every return map on these trapped sets has entropy $`\log\lambda`$. First the entropy of $`M`$ is $`\log\lambda`$, from the area of small dynamical balls with one contracting and one expanding coordinate. On the invariant set the map $`h`$ has at most two points in each fiber. Its target is the full torus. All the subsequent quotient and covering comparisons are also finite-to-one with bounded fiber sizes. To see why entropy is preserved, take an open cover upstairs and form its length-$`n`$ join. Each fiber is covered by at most $`D`$ join elements for a fixed degree bound $`D`$, and by compactness this selection covers the inverse image of a neighborhood of the base point. Choose a finite cover of the base by these neighborhoods. For $`m`$ blocks of length $`n`$, each word of this base cover under the $`n`$th iterate needs at most $`D^m`$ lifted words. The excess entropy is at most $`(\log D)/n`$. Let $`n`$ tend to infinity and use the opposite inequality for factors.

## Prescribing the Hausdorff dimension

One can require **any common Hausdorff dimension strictly between two and three** for the two suspended attractors. The entropy stays fixed. Here is a modification with quantitative bounds.

Choose $`0\lt\eta\le1/2`$ and take the taper in $`p`$ sufficiently long to make $`p'>-\eta\mu/(\lambda-\mu)`$. Take $`\epsilon`$ small after that choice. Denote the union of open disks of radius $`r`$ at the four centers by $`D_r`$, using the Euclidean metric in the eigenbasis. The disks remain disjoint up to radius $`3\epsilon`$. We have

```math
 K=\mathbb T^2\setminus D_\epsilon,\qquad
 F(K)\subset U=\mathbb T^2\setminus D_{3\epsilon},
 \qquad (1-\eta)\mu\lt a(x)\le\mu\quad(x\in K).
```

Indeed $`3/\lambda\lt1/4`$, so the larger disks pull back inside the smaller ones. We will precompose $`F`$ with a diffeomorphism preserving $`K`$ whose derivative along the stable line is a chosen constant $`\tau\in(0,1)`$ throughout $`U`$.

**Constructing the compression.** Work in the plane with all translates of the disks. On every affine stable line keep points of $`D_{2\epsilon}`$ fixed and collapse each component of the complement on that line to its midpoint. These complementary intervals have uniformly bounded length. In fact both rays from every point enter the open disks within a bounded time by irrationality of the direction and compactness of the torus. This defines a map

```math
 J(x)=x+w(x)v_s
```

with $`v_s`$ the unit stable vector. The bounded displacement $`w`$ is Borel. Outside the disks it is half the difference between the two first entry times, each defined by an infimum over positive rational times. It is lattice-periodic and odd. The map is nondecreasing along each stable line, including at the jumps where it leaves or enters an open disk.

Convolve $`w`$ with a smooth even probability kernel supported in a ball of radius $`\epsilon/4`$, writing the result as $`\bar w`$. The smooth map $`\bar J(x)=x+\bar w(x)v_s`$ is still nondecreasing on stable lines since it averages translates of $`J`$. It equals the identity near $`\overline{D_\epsilon}`$. Its stable derivative vanishes throughout $`U`$. Indeed for every shift in the kernel support a sufficiently short stable segment through a point of $`U`$ translates into a single complementary interval, where $`J`$ is constant. These three properties allow the smooth interpolation

```math
 G_\tau(x)=\tau x+(1-\tau)\bar J(x),
 \qquad F_\tau=F\circ G_\tau .
```

The stable derivative of $`G_\tau`$ is at least $`\tau`$ everywhere and exactly $`\tau`$ on $`U`$. Its unstable coordinate is unchanged. The map descends to an odd degree-one local diffeomorphism, hence a diffeomorphism, isotopic to the identity relative to the source disks by increasing $`\tau`$ to one. Thus $`G_\tau(K)=K`$ and $`F_\tau(K)=F(K)\subset U`$.

On $`\Lambda_\tau=\bigcap_{j\ge0}F_\tau^j(K)`$ the stable derivative satisfies

```math
 (1-\eta)\tau\mu\lt a_\tau(x)
 =\tau a(G_\tau x)\le\tau\mu .
```

All the arguments above apply to $`F_\tau`$. In particular the complement still enters the same source disks backwards, the unstable coordinate still expands by $`\lambda`$, and the lift differs from $`M`$ by a bounded stable displacement. In the fiber argument the expansion of *whole intervals contained in the invariant set* uses only the derivative bound on that set. There is no need for a uniform bound below one on the rest of $`K`$.

**Dimension calculation.** The torus set $`\Lambda_\tau`$ is a mixing hyperbolic basic set. For mixing, each nonempty relatively open set contains the full preimage in $`\Lambda_\tau`$ of some nonempty open set under the semiconjugacy, by the singleton-fiber argument. The linear map $`M`$ is mixing since each nonzero integral frequency escapes to infinity under iterations of $`M^{\mathsf T}`$. Orthogonality of characters gives mixing for Haar measure, which has full support. This proves topological mixing upstairs as well. Local maximality follows from the trapping region.

Use the surface dimension theorem as stated by [Díaz, Gelfert, Gröger and Jäger, Theorem 1.1 and Remark 1.2](https://users.fmi.uni-jena.de/~tjaeger/preprints/HyperbolicGraphs.pdf#page=3). Hausdorff and box dimensions agree and equal the sum of the stable and unstable slice dimensions. The unstable slice contains an interval. The stable dimension $`d_s`$ is the unique root of $`P(d_s\log a_\tau)=0`$, where $`P`$ denotes topological pressure on $`\Lambda_\tau`$. Pressure is monotone in the potential and on constants equals entropy plus that constant. The derivative bounds therefore give

```math
 \frac{\log\lambda}{\log(\lambda/((1-\eta)\tau))}
 \ \le\ d_s\ \le\
 \frac{\log\lambda}{\log(\lambda/\tau)} .
```

For fixed $`\eta`$ the dimensions vary continuously in $`\tau\in(0,1)`$ by the same surface result. The maps vary smoothly and the hyperbolic continuations are exactly the maximal invariant sets in the common isolating region $`K`$. The upper bound tends to zero as $`\tau`$ tends to zero. Given any target $`b\in(0,1)`$, first choose $`\eta`$ small enough that the lower bound at $`\tau=1`$ exceeds $`b`$. Then that bound still exceeds $`b`$ for some $`\tau\lt1`$. Continuity gives a parameter with $`d_s=b`$. No limiting diffeomorphism at zero is used.

Smooth finite covers and the free quotient preserve the dimensions by local bi-Lipschitz charts on these compact sets. Suspension adds one to both dimensions by the interval product in flow boxes. For Hausdorff dimension the lower bound follows by slicing a cover of the product at each time and integrating, and the upper bound follows from the box count. Thus the suspended dimension is exactly $`2+b`$ on both sides. All further constructions work for the chosen map with the same mapping class.

## Embedding the suspensions

Write $`g`$ for any of the punctured return maps in the construction. Use the smooth mapping torus

```math
 (S_*\times\mathbb R)/((x,t+1)\sim(gx,t)),
 \qquad \dot t=1 ,
```

where $`S_*`$ denotes the relevant punctured surface. The suspended trapped sets are transitive hyperbolic attractors of this flow with constant return time one. They have entropy $`\log\lambda`$ per unit time. In particular these are chaotic flows with a neutral time direction. The constant clock also gives a circle factor, so they are not mixing as flows.

For the base and the two degree-seven covers, the compactifications are spheres and **each puncture is fixed**. To see the embedding, choose one puncture as infinity. A compactified orientation-preserving smooth sphere map fixing infinity is smoothly isotopic to the identity through maps fixing infinity. This follows from the connectedness of the orientation-preserving diffeomorphism group of the sphere, correcting the path by rotations to hold infinity fixed. Equivalently one can work directly with the disk twists below. Make the isotopy constant near its endpoints. Using it to identify the moving spheres gives a diffeomorphism of the punctured suspension onto $`\mathbb R^2\times S^1`$ minus the traces of the other marked points. This is the interior of a solid torus with a closed pure braid deleted, hence an open subset of $`\mathbb R^3`$. The regular cover is only an auxiliary space and needs no such embedding.

A compact forward trapping neighborhood can be chosen by deleting small open solid tubes about the suspended sources in the compactified mapping torus. In local radial coordinates the return is dilation by $`c>1`$ and rotation, so a tube radius proportional to $`c^{-t}`$ in the phase-$`t`$ chart is compatible at the seam. The flow points strictly out of the tube on its boundary. All sufficiently small tubes work and can be taken as preimages of the base tubes. Denote the compact exterior by $`W`$. Its integer forward images shrink to the suspended attractor $`\mathcal A`$, since outside $`\mathcal A`$ each point tends backwards to a suspended source. A smooth compactly supported cutoff equal to one on a neighborhood of the embedded $`W`$ extends the vector field by zero to all of $`\mathbb R^3`$. This leaves the attracting set and its local dynamics unchanged.

We can read the topology of $`\mathcal A`$ from $`W`$. For any positive integer $`j`$, the inclusion $`\Phi_jW\hookrightarrow W`$ is a homotopy equivalence. A homotopy inverse is the forward flow for time $`j`$, since on either exterior the intermediate forward images stay inside it. The nested exteriors are cofinal among neighborhoods of the attractor, and their interiors have the same homotopy type by collars. By [continuity of Čech cohomology](https://webhomes.maths.ed.ac.uk/~v1ranick/papers/eilestee.pdf), including naturality of the cup product,

```math
 \check H^*(\mathcal A;\mathbb F_2)
 \cong H^*(W;\mathbb F_2)
 \cong H^*(\text{punctured mapping torus};\mathbb F_2)
```

as graded rings. The last equivalence retracts the deleted end collars. The same mapping torus ring can be computed using the explicit lifted multitwists. Isotopic monodromies give homeomorphic mapping tori by applying a path of homeomorphisms in the fibers. No smooth isotopy at a branched point is needed for this topological comparison.

## The cup product test

Use $`\mathbb F_2`$ throughout. Cut the surfaces along the preimages of $`a`$. The two sides of the base curve contain peripheral pairs $`(A,B)`$ and $`(C,D)`$. Thus the components over the sides correspond respectively to orbits of those pairs. Each cycle of $`AB`$ is an edge joining the two components containing its labels. Its lifted twist exponent is two divided by its cycle length. The weight of a vertex is the number of punctures in its component, one for each cycle of its two peripheral permutations. The graph is a tree because the lifted surface is planar.

Here are the component calculations. Each digit string lists a set of labels. The number in parentheses is its weight.

| Action | First side | Second side | Cycles of $`AB`$ |
| --- | --- | --- | --- |
| Points | 1 (2), 2 (2), 3 (2), 4567 (4) | 145 (3), 2367 (3) | 1, 2, 3, 45, 67 |
| Lines | 15 (3), 26 (2), 37 (3), 4 (2) | 134567 (4), 2 (2) | 15, 2, 37, 4, 6 |

Glue back all edges of even exponent. The two remaining odd edges leave three regions in a chain. On points the middle has weight four and the ends have weights five and seven. On lines the middle has weight ten and both ends have weight three. Every lift of the other twist, along $`b`$, has even exponent since $`BC`$ has order seven.

Choose a puncture in the middle as infinity. Regard the other 15 as a moving configuration in the plane during an isotopy realizing the multitwists. This gives a pure braid. In such a configuration the winding of the difference of two labeled points is an integer $`L_{ij}=L_{ji}`$, additive under concatenation. A twist enclosing a disk avoiding infinity adds one up to sign to each pair inside and zero to all other pairs. Indeed the isotopy rotates the disk once, up to a change of planar coordinates supported away from infinity. A path inside the disk has zero winding about an exterior point. Use a disk avoiding infinity for every lift, including the even powers, so the isotopies fix the end at infinity. Modulo two the matrix $`L`$ therefore has ones exactly between distinct points in the same outer region. The remaining labels are isolated.

To derive the cohomology ring, let $`t`$ be the time class. For each of the 15 strands let $`x_i`$ be the pullback of the circle generator by the angular direction from that strand to the moving test point. On a punctured page they form a basis in degree one. The mapping torus is a bundle over the circle, so the mapping torus exact sequence, or Leray–Hirsch with these classes, gives bases

```math
 H^1:\quad t,x_1,\ldots,x_{15},
 \qquad
 H^2:\quad y_i=t\smile x_i,\quad 1\le i\le15 .
```

Each square vanishes because these generators come from circles. Restrict to a thin torus around strand $`l`$ using a fixed planar framing. There $`x_l`$ is the meridian class and $`x_i`$ for $`i\ne l`$ restricts to $`L_{il}t`$. These tori distinguish the $`y_i`$ by evaluation, so

```math
 x_i\smile x_j=L_{ij}(y_i+y_j),\qquad i\ne j.
```

Count nonzero degree-one elements whose product map from degree one to degree two has rank one. This count is intrinsic to the graded ring. Write the multiplier as $`\alpha t+\sum c_i x_i`$ and the input as $`\beta t+\sum d_i x_i`$. On a complete block of labels $`B`$, including each singleton, output coordinate $`i\in B`$ is

```math
 \alpha d_i+\beta c_i+c_i\sum_{j\in B}d_j+d_i\sum_{j\in B}c_j.
```

Let $`r,s`$ be the two outer sizes and $`n=15-r-s`$ the number of isolated labels. If $`\alpha=1`$, the isolated coordinates alone give rank at least $`n\ge3`$. If $`\alpha=0`$, any outer block on which $`c`$ has odd weight gives rank at least its size minus one, hence at least two. Otherwise each active outer block contributes its own line, and a nonzero restriction to the isolated labels adds one more dimension via the $`\beta`$ column. Rank one therefore occurs exactly for a nonzero vector supported on the isolated labels or for a nonzero even-weight vector on just one outer block.

| Action | $`r,s,n`$ | Rank-one count |
| --- | --- | ---: |
| Points | 5, 7, 3 | $`(2^4-1)+(2^6-1)+(2^3-1)=85`$ |
| Lines | 3, 3, 9 | $`(2^2-1)+(2^2-1)+(2^9-1)=517`$ |

The different rings prove that the two suspended attractors are not homeomorphic. The argument applies to the actual compact sets by the nested-exterior calculation. The [verifier](../research/frontier/plykin.py) also row-reduces all 65,536 multipliers for each ring independently of this count.

## Identical observations and the two-loop experiment

The regular suspension covers the base suspension with group $`G`$. Taking point and line stabilizer quotients gives the two flows. Their projections to the base are seven-sheeted local diffeomorphisms on the indicated neighborhoods. These respect time exactly. The attractors are full inverse images of the base attractor, so every observed full trajectory occurs on both sides.

For a periodic point of the base flow of least period $`T`$, transport for time $`T`$ is an element of the regular covering group acting on the two fibers. Equal permutation cycle types give the same numbers of lifted cycles of each least period $`jT`$ over this **specific** orbit. In local base coordinates their smooth return germs are those of the same $`j`$th iterate, including the transverse direction in the contracting neighborhood. Thus even labeling every observed orbit with its least period and local return map cannot separate these systems.

The reading can be scalar. Here is a direct existence proof. On a slightly enlarged compact base trapping neighborhood choose a smooth real function $`h`$, and take the seven samples

```math
 D_h(x)=(h(x),h(Tx),\ldots,h(T^6x)),
 \qquad T=\Phi_{1/13}.
```

The suspension phase excludes periods one through twelve of $`T`$. For any two different states the seven equality conditions on the values of $`h`$ have independent differentials in the function parameter. Indeed the two strings have either disjoint sample positions, or one is shifted by a nonzero integer $`j`$ with $`|j|\le6`$. In the second case the indices occupy an interval of length at most twelve with no repetitions except the shared positions. Their equality edges join indices differing by $`j`$ and form a forest, so the incidence rows are independent. Similarly for any nonzero tangent vector the seven derivative evaluations can be varied independently by prescribing gradients at the seven distinct sample points.

One may work with restrictions of polynomials of degree at most thirteen in embedded base coordinates. Values at at most fourteen distinct points can be prescribed by products of affine linear factors. To prescribe a gradient at one of seven points, multiply a linear function vanishing there by the product of squared factors vanishing at the other six points, normalizing that product to one at the first point. Thus the incidence sets of failed tests are smooth of codimension seven in the joint space of coefficients and test configurations. The pair configurations have dimension six and unit tangent configurations dimension five. Their projections to coefficient space have measure zero by Sard's theorem, using a countable cover of coordinate neighborhoods. One can work on open collars before restricting to the compact set. Therefore almost every such coefficient choice gives an embedding there.

Read $`h`$ through each cover and extend smoothly with a cutoff. Seven samples recover all three local directions while forgetting precisely the discrete sheet. The [common azimuth implementation](frontier-solid.md#one-physical-sensor-in-ordinary-three-space) also works here. It uses only an embedded compact phase neighborhood and the same sampling separation, and permits the **same ambient sensor formula** after coordinated small changes of placement.

Around an arbitrary single based loop in the observation neighborhood the permutations agree up to relabeling. The two loops for $`A,B`$ distinguish them. Those loops can be carried into arbitrarily small neighborhoods of the base attractor by a common long positive time, with the same permutations up to fiber transport. A connecting path along the flow allows basepoints on the attractor. The delay embedding transports the tests to the space of seven-sample readings. These are geometric loop tests in neighborhoods. Requiring all paths to lie strictly on the thin invariant set changes the question, as the [intrinsic path obstruction](frontier-three-limit.md) shows.

## An exact statistical obstruction

On the compactified regular suspension the basic hyperbolic attractor carries an ergodic full-support physical probability by [Bowen and Ruelle](https://www.ihes.fr/~ruelle/PUBLICATIONS/%5B42%5D.pdf). Its basin has full volume in a trapping neighborhood. Hence this law is invariant under the deck group, since each deck map preserves volume null sets and commutes with the flow. Projecting it gives physical probabilities on both degree-seven attractors and the same law on readings. Local diffeomorphisms preserve the null-set assertions.

For any stationary joint law over the same readings with this first marginal, lift pairs uniformly to the regular cover in the first coordinate, retaining the line label for the second. More explicitly the pair space is the quotient of the regular attractor times the seven lines by the stabilizer of one point, acting diagonally. Time advances the regular state and leaves the line label fixed in this description. Uniform lifting therefore gives an invariant law with the regular physical measure as first marginal. Conditioning on each positive-mass label decomposes this ergodic marginal into invariant measures, so each must coincide with it. Consequently the lifted law is the product with a probability invariant under the point stabilizer.

The stabilizer has two orbits on lines, the three through the chosen point and the four avoiding it. This follows by sending an adapted basis to another adapted basis. Hence even given the full first trajectory the maximal probability of correctly predicting the simultaneous second state is **one third**, attained by choosing a uniform incident line in the lifted law and predicting one of the three in a measurable frame. The flow is invertible, so the first state already determines its entire path. This result is for stationary joint laws respecting the readings, as in the [general tracking argument](frontier-tracking.md).

## Scope and precedents

The point and line pair in the Fano plane is classical. See [Buser, Conway, Doyle and Semmler](https://math.dartmouth.edu/~doyle/docs/drum/drum.pdf) for its spectral use and [Sunada](https://doi.org/10.2307/1971195) for the general covering method. The construction of a Plykin attractor from an equivariant modification on the torus is also classical, as described in [Bonatti's notes](https://bonatti.perso.math.cnrs.fr/2017Provo.pdf). [Fisher and Hasselblatt, §6.3](https://www.ms.u-tokyo.ac.jp/publication/docs/lecturenotes16-hasselblatt.pdf#page=320) also describe the suspension inside a solid torus.

Here the chosen peripheral tuple, parity of the lifted twists and the cup-product obstruction tie these mechanisms to nonhomeomorphic hyperbolic attracting sets in three-space. The stable compression permits a prescribed dimension while keeping the entropy and covering data fixed. Searches combining Plykin attractors, Sunada covers, marked periods and prescribed dimension did not turn up this combination. This report makes no claim of historical priority.

Run `python research/frontier/plykin.py` from the repository root. The script checks the finite group, lift multiplicities, separating partitions and ring calculations. The smooth realization, transitivity, topology and sensor arguments above are mathematical proofs.
