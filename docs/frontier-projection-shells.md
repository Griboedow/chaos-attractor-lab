# Perforated shells with the same entropy and different genus

[Lab](../README.md) · [Native coordinates](#native-cartesian-coordinates) · [A single covering orbit](#a-single-covering-orbit) · [Map, sampler and checks](../research/frontier/projection_shells.py)

**Adding one aperture removes exactly two fixed points.** The 54 designed maps have connected chaotic attractors in three-dimensional space. Their genera run from 0 to 53. They have the same Hausdorff dimension two, the same topological entropy $`\log 81`$ per iterate and the same almost-everywhere Lyapunov exponents $`(\log9,\log9,-\log3)`$. No two of these attractors are homeomorphic.

Case $`k`$ has $`k`$ apertures between the exterior and the inner cavity. With one aperture the two surface layers form a sphere. Each additional aperture creates a handle. The map projects nearby points onto the shell, folds and redirects the surface coordinates, and contracts the signed transverse coordinate by a factor of three. Each attractor uniformly attracts an open neighborhood, is topologically exact, and has dense periodic orbits. For Lebesgue-almost every initial point in that neighborhood the omega-limit set is the whole shell.

| Selected case | Apertures | Genus | Fixed points |
| --- | ---: | ---: | ---: |
| Case 1 · One mouth | 1 | 0 | 165,890 |
| Case 2 · Double iris | 2 | 1 | 165,888 |
| Case 6 · Six windows | 6 | 5 | 165,880 |
| Case 21 · Loaded die | 21 | 20 | 165,850 |
| Case 30 · Crosslight | 30 | 29 | 165,832 |
| Case 36 · Reeds | 36 | 35 | 165,820 |
| Case 48 · Eightfold vents | 48 | 47 | 165,796 |
| Case 54 · Whorl | 54 | 53 | 165,784 |

The aperture pattern and angular distortions are prescribed. The claims concern this explicit construction. They do not assert historical priority or a mechanism in any of the archived RAAR experiments.

## Topology with a fixed number of cells

Begin with the boundary of $`[-6,6]^3`$ divided into unit squares. Each face has nine patches of side four. Select any $`k`$ patches, delete the open central square of side two in each, and keep the rims. The resulting punctured sphere is $`P`$. In material coordinates $`(q,\ell)`$, where $`q`$ is a cubical surface point and $`\ell`$ a layer coordinate, take

```math
S=\partial(P\times[0,1]).
```

Here the boundary is taken in the product of the original cube surface with the real line. Thus $`S`$ consists of two copies of $`P`$ and the walls $`\partial P\times[0,1]`$. It is a connected orientable closed surface. Its Euler characteristic is $`2(2-k)`$ by gluing the two copies along cylinders, so its genus is $`k-1`$.

Each aperture removes four squares per layer and adds eight wall squares. The total is always 1,728. Assign a vertex the parity of the sum of its four integer material coordinates. In each square draw the diagonal joining the odd vertices. The two right angles are at even vertices. Write $`N,E,V`$ for the triangle, edge and vertex counts.

```math
N=3456,\qquad E=3N/2=5184,\qquad V=N/2+4-2k=1732-2k.
```

This construction extends to arbitrarily high genus by taking a larger cube whose integer side is divisible by four. The numbers above and below use side twelve.

## The fold and the three vertex changes

Use the chart triangle $`\Delta=\{(u,v):0\le v\le u\le1\}`$ with ordered vertices $`A=(0,0),B=(1,0),C=(1,1)`$. Identify it isometrically with each material triangle, sending $`B`$ to its right angle. Either consistent choice of order for its two odd vertices works. The [implementation](../research/frontier/projection_shells.py) fixes the order.

Let $`m=9`$ and $`T_m(t)=1-|1-(mt\bmod 2)|`$. A preliminary map in every triangle is

```math
(u,v)\longmapsto
\big(\max(T_m(u),T_m(v)),\min(T_m(u),T_m(v))\big).
```

This divides the triangle into $`m^2`$ small right isosceles triangles. On each, the map is a similarity onto the entire original triangle with scale $`m`$. The vertex at $`(i/m,j/m)`$ has image $`A,B,C`$ according as $`(i\bmod 2)+(j\bmod 2)`$ is 0, 1 or 2. A small square is split by the diagonal joining the vertices of colors $`A`$ and $`C`$. On an original edge the rule reduces to $`T_m`$ in fractional edge length. The endpoints are fixed, and $`T_m(1-t)=1-T_m(t)`$ since $`m`$ is odd. The two edge formulas therefore agree, even with opposite parameter directions.

Now change exactly three interior vertex images in each original triangle.

| Grid vertex $`(i,j)`$ | Old image | Target edge crossed | Number of incident small triangles |
| --- | --- | --- | ---: |
| (4,2) | $`A`$ | $`BC`$ | 8 |
| (7,2) | $`B`$ | $`AC`$ | 4 |
| (7,5) | $`C`$ | $`AB`$ | 8 |

Replace the old image by the opposite vertex of the *neighboring* triangle across the indicated edge. Extend affinely on the small triangles. The union of small triangles incident to a vertex is its star. The three stars are disjoint, and none reaches an original edge. On the boundary of each star all vertices map to the two endpoints of the crossed edge. Thus each change preserves agreement there. Inside the star, affine maps on adjacent small triangles agree at both endpoints of their common edge, so agree along the entire edge. This proves continuity of the resulting surface map $`G`$.

On every small triangle in a changed star the new image is the entire neighboring triangle. A shared diagonal is a hypotenuse on both sides. A shared leg has the same right-angle endpoint on both sides by the parity convention. Thus the new affine maps are again similarities with scale nine in material coordinates. The valences in the table also follow by adding the incident angles, eight acute angles or four right angles.

## Attraction from the ambient space

A precise projection matters near the corners. The following explicit collar avoids any choice between tied nearest faces.

In an active patch let $`R`$ be the max-norm distance of the two patch coordinates from the patch center and set $`s=R-1`$. In all other patches put $`s=1`$. This scalar is continuous across patch boundaries. Define

```math
t=\min(s,\ell,1-\ell),\qquad
\chi(w)=\min(1,\max(0,2-8w)),\qquad
C_t(w)=w-t\chi(w).
```

The shell is precisely the level $`t=0`$. Work on $`|t|\le1/16`$. To find the projected point $`p`$, replace $`s`$ by $`C_t(s)`$ along the same ray from the patch center, leaving inactive patches unchanged. Replace the layer by

```math
\ell-t\chi(\ell)+t\chi(1-\ell).
```

Each scalar map is strictly increasing with slopes between $`1/2`$ and $`3/2`$. The radial rule is the identity for $`s\ge1/4`$. The layer rule has the same form as $`C_t`$ at the lower end and its reflection at the upper end. The minimum coordinate becomes zero, while the other boundary distances stay nonnegative. Thus $`p\in S`$ and the projection fixes $`S`$ pointwise.

Conversely, for given $`p\in S`$ and $`t\in[-1/16,1/16]`$, invert those increasing scalar maps. The minimum boundary distance is then exactly $`t`$, including points at the rim. Radial patch coordinates in use stay away from their center because $`R\ge15/16`$ in an active patch. Both directions are continuous and piecewise Lipschitz with bounded constants, including across the unchanged patch seams. This identifies the closed collar with $`S\times[-1/16,1/16]`$ by a bi-Lipschitz change of coordinates.

In collar coordinates the full map is

```math
(p,t)\longmapsto (G(p),t/3).
```

The central surface maps onto itself. The closed collar maps into its interior, and the distance to the surface decreases uniformly at a geometric rate up to the fixed chart constant. The whole nested intersection is exactly the surface. The next section identifies this neighborhood with a three-dimensional region in Euclidean space.

## Native Cartesian coordinates

The [design table and generator](../research/frontier/projection_shells.py) give all exact inputs. The six face masks are ordered $`+x,-x,+y,-y,+z,-z`$. On each face use the other two coordinates in cyclic order. The patch index is $`i+3j`$ with $`i,j=0,1,2`$ and patch centers $`(4i-4,4j-4)`$. A listed digit opens that patch. For cases outside the selected eight, take the first $`k`$ distinct entries of $`(17i+7)\bmod54`$, starting at $`i=0`$. Divide by nine for the face number and take the remainder for the patch.

First round the apertures in their face planes. On a ray in an active patch let $`e`$ be its Euclidean unit direction, $`R`$ the earlier square radius and $`a`$ the design aperture radius. Use the same ray with new Euclidean radius

```math
\begin{cases}
aR,&0\le R\le1,\\
a+(R-1)(2/\|e\|_\infty-a),&1\le R\le2.
\end{cases}
```

Since $`0<a<2`$, this is a strictly increasing bi-Lipschitz radial transformation fixing the patch boundary. The angular factors and their reciprocals are bounded and Lipschitz on the unit circle. Denote the rounded cube point by $`q'`$. Apply the tangent coordinatewise and normalize,

```math
d=(x,y,z)=\frac{\tan(\pi q'/24)}{\|\tan(\pi q'/24)\|_2}.
```

The inverse rescales to max norm one before applying the arctangent. All coefficients in the next formulas except the integer orders $`p,w`$ are the corresponding integer design fields divided by 100. In order they are thickness $`h`$, amplitude $`A`$, ripples $`B`$, fourth-order coefficient $`C`$, twist $`D`$, curl $`J`$ and shear $`L`$.

```math
\begin{aligned}
b&=w\pi z,\qquad \phi=Dz+J\sin b,\\
r&=(1+h(2\ell-1))\exp\left(
A\,\mathrm{Re}(x+\mathrm i y)^p+B\cos b+
C(x^4+y^4+z^4-0.6)\right),\\
X&=r(x\cos\phi-y\sin\phi),\qquad Y=r(y\cos\phi+x\sin\phi),\\
Z&=rz+L(X^2-Y^2).
\end{aligned}
```

Here the real part is taken **after** complex exponentiation. The state is $`(X,Y,Z)`$. The inverse removes the shear, reads the radius and latitude from the resulting vector, undoes the twist, and solves the scalar equation for $`\ell`$. The thickness is strictly positive and at most 0.4, and the radius stays positive throughout the collar. The resulting change of variables and its inverse are piecewise smooth with bounded derivatives on that collar. In particular these are native three-dimensional coordinates with an invertible chart. The Hausdorff dimension of the shell is two.

## Exactness, entropy and typical orbits

Let $`M_{ij}`$ be the number of small triangles in triangle $`i`$ mapping onto triangle $`j`$. Each row has 61 self-transitions and the three neighboring counts 8, 4 and 8 in the chart order. The matrix is symmetric by the matched edge types. Both row and column sums are 81. Its graph is connected by connectedness of the surface and has a loop at every vertex, so some matrix power is strictly positive.

A length-$`n`$ path specifying individual branches defines a closed triangular cylinder of diameter $`\sqrt2\,9^{-n}`$ in the starting material chart. Its $`n`$th image is the entire terminal triangle. Every nonempty relatively open set contains one such cylinder by refinement. A common additional number of iterations reaches every triangle by positivity of the matrix power. This proves topological exactness, hence mixing. Closing a path back to its starting triangle gives a contracting inverse composition and a periodic point there. The same refinement proves density of periodic points.

For the upper entropy bound use the $`N\,81^{n+j}`$ cylinders of length $`n+j`$. Their first $`n`$ images have diameters at most $`\sqrt2\,9^{-j}`$ in their respective material charts. Fixed large $`j`$ handles any prescribed resolution. For the lower bound choose in one triangle an unchanged interior small triangle $`J_0`$, for instance the one with integer grid vertices (5,3), (6,3), (6,4). For every length-$`n`$ loop starting with that branch, the inverse composition maps $`J_0`$ strictly into its own cylinder interior inside $`J_0`$. These compact images are pairwise disjoint. There are $`(M^{n-1})_{ii}`$ such loops. Concatenating them gives entropy at least $`n^{-1}\log (M^{n-1})_{ii}`$ whenever this count is positive. Since $`M/81`$ is primitive and doubly stochastic, its powers converge to the uniform matrix with entries $`1/N`$. The two bounds give exactly $`\log81`$.

Uniform material area gives equal mass to every original triangle. Conditional on a triangle, each of its 81 branches has probability $`1/81`$ and sends its normalized area to normalized area on the target. Column balance proves invariance. The itinerary process is the stationary finite-state Markov walk with these individual edges. It is ergodic by primitivity, and its cylinders generate the surface up to the null union of all edge preimages. Almost every surface orbit visits every open set and has this measure as its time-average distribution. The bi-Lipschitz collar and Fubini's theorem give the same conclusion for almost every ambient start, with the measure transported to the central Cartesian shell.

Away from the countable null union of chart seams, branch boundaries and their preimages, the tangent product in surface coordinates is $`9^n`$ times an orthogonal matrix. The third direction has factor $`3^{-n}`$. The initial and final coordinate derivatives and their inverses are uniformly bounded. They change the singular values by bounded factors, proving the stated three exponents.

## Counting periodic points without overcounting edges

For every positive integer $`n`$ the ambient fixed points of the $`n`$th iterate lie on the shell, by transverse contraction. Each length-$`n`$ closed branch path has one fixed point by the inverse contraction theorem. There are $`\mathrm{tr}(M^n)`$ such paths counted with starting phase.

An interior periodic point cannot land on a branch edge, since its next image would be on an original triangle edge and those edges are invariant. It is therefore counted once. On each original edge the $`n`$th iterate is $`T_{9^n}`$, with one fixed point per monotone piece. The interior partition vertices map to endpoints, so no fixed point is counted twice between pieces. There are $`9^n-2`$ fixed points strictly inside the edge. Each has exactly two paths, one from each adjacent triangle. Indeed every incident small triangle along the edge stays on its own side, and no such fixed point can hit a subdivision vertex.

Each original vertex is fixed and occurs once per incident original triangle, since there is just one small triangle at each original corner in that face. Summing over vertices gives $`3N`$ incidences. The duplicate corrections therefore yield

```math
\#\mathrm{Fix}(G^n)
=\mathrm{tr}(M^n)-E(9^n-2)-(3N-V)
=\mathrm{tr}(M^n)-E\,9^n+V.
```

At $`n=1`$ this becomes $`165892-2k`$. In particular the fixed-point count alone distinguishes all 54 dynamics. Equivalently the formal dynamical zeta function is

```math
\frac{(1-9z)^E}{(1-z)^V\det(I-zM)} .
```

## A single covering orbit

The directed graph with parallel edges for individual small triangles is connected and balanced. An Euler circuit traverses each of its $`3456\cdot81=279936`$ edges once. The periodic inverse construction gives a single orbit with that itinerary. A point on an original edge or vertex cannot follow any of the redirected interior stars, so the orbit stays off all branch boundaries. Its least period is exactly the circuit length since any smaller period would repeat a branch. It visits **every small triangle exactly once**. The resulting coverage radius in the material surface metric is at most $`\sqrt2/9`$. This finite-orbit statement is separate from the almost-everywhere result.

The sampler computes each address by 16 successive inverse contractions with integer numerators, starting from the corner $`(0,0)`$ at the far end of the word. Before floating conversion its chart error is at most $`\sqrt2/9^{16}`$. All intermediate chart numerators fit in signed 64-bit integers. Coordinates are then mapped to the native Cartesian chart with ordinary floating arithmetic. A requested smaller sample is a reproducible subsequence, for which the one-per-cell statement is not claimed.

Run from the repository root with Python and NumPy.

```sh
python research/frontier/projection_shells.py
python research/frontier/projection_shells.py --case 54 --diagnostics
```

The first command checks all 54 meshes, shared-edge rules, incidences, star sizes, fixed counts and Euler circuits. The second additionally compares sampled points with direct iterations and tests signed offsets on both sides. Those floating checks test the implementation. The exact proofs use the subdivision and chart formulas above.
