# Linked chaotic sections of one autonomous flow

[Lab](../README.md) · [Return formula](#realizing-the-return-in-eight-dimensions) · [Linking proof](#the-link-survives-the-infinite-intersection) · [Code](../research/frontier/flow_knots.py) · [Reproduction](#reproduction)

**Each of eight explicit smooth flows on $`\mathbb R^8`$ has two, three or four coexisting chaotic attractors with distinct entropies.** At one clock phase they lie in a common three-dimensional Euclidean slice. There no sphere can separate any two of their compact sections. The companion knots include trefoils and cinquefoils. Varying one winding gives infinitely many inequivalent section links while preserving each attractor's internal dynamics.

These are designed systems. The three-dimensional coordinates retain the entire attracting section. They omit the intermediate flight through the other coordinates. The linking claim is in that specific slice. A link in three-space need not stay linked when allowed to move in eight dimensions.

## What attracts

Call the section sets $`K_i`$ and their sweeps through one clock revolution $`\mathcal A_i`$. Every $`\mathcal A_i`$ is compact, connected, invariant with equality and uniformly attracts a neighborhood in **all eight coordinates**. The continuous flow has a dense orbit and dense periodic orbits on it. Almost every start in the attracting neighborhood has the whole set as its omega limit. In the table $`d`$ is the angular expansion factor of the corresponding section return.

| Basin | $`d`$ | Entropy per time unit | Section dimension | Flow dimension |
|---|---:|---|---|---|
| 1 | 2 | $`\log 2`$ | $`1+1/2`$ | $`2+1/2`$ |
| 2 | 3 | $`\log 3`$ | $`1+\log 3/\log 6`$ | $`2+\log 3/\log 6`$ |
| 3 | 5 | $`\log 5`$ | $`1+\log 5/\log 10`$ | $`2+\log 5/\log 10`$ |
| 4 | 7 | $`\log 7`$ | $`1+\log 7/\log 14`$ | $`2+\log 7/\log 14`$ |

Each case uses the first $`N`$ rows. The dimensions are Hausdorff dimensions. The union of the $`N`$ attractors attracts a neighborhood, but a single trajectory in one of their trapping regions cannot visit the other attractors. The section return on each component is mixing. The clock prevents mixing of the continuous flow.

## Section geometry

Use angles in radians. A row specifies the number $`N`$ of basins and a pair of coprime winding integers $`p\ge2,\ |q|\ge2`$. Index the components by $`i=0,\dots,N-1`$ in the equations and code. Define

```math
\begin{aligned}
\phi&=p\theta,\quad a=\frac{3}{2Np},\quad R=\frac{12}{5},\\
\xi_i(\theta,z)&=A\cos(h\phi)+\mathrm i B_0\sin(k\phi)\\
&\quad+\exp\!\left[\mathrm i\left(q\theta+\frac{2\pi i}{Np}
                  +C_0\sin(\ell\phi)\right)\right]
       +a e^{\mathrm i j\theta}z,\\
H_i(\theta,z)&=\left((R+\mathrm{Re}\,\xi_i)\cos\phi,\
 (R+\mathrm{Re}\,\xi_i)\sin\phi,\ \mathrm{Im}\,\xi_i\right).
\end{aligned}
```

Here $`\mathrm i`$ denotes the imaginary unit. The tube $`T_i`$ uses $`|z|\le1`$. Write $`c=13/20`$, $`r=1/(2d)`$. The spatial return $`F`$ has the formula

```math
F(H_i(\theta,z))=
  H_i\left(d\theta,\ c e^{\mathrm i m_i\theta}+r e^{\mathrm i t_i\theta}z\right).
```

The case number selects the entire flow. Within a row the frequencies $`m_i,t_i`$ are ordered by basin. The amplitudes are in hundredths. All angles, framing rotations and shifts here are part of the spatial model.

| Case | Name | $`N`$ | $`(p,q,j)`$ | $`m_i`$ | $`t_i`$ | $`100(A,B_0,C_0)`$ | $`(h,k,\ell)`$ |
|---:|---|---:|---|---|---|---|---|
| 1 | Twin trefoils | 2 | 2, 3, −1 | 3, −2 | 1, −3 | 0, 0, 0 | 0, 0, 0 |
| 2 | Three cinquefoils | 3 | 2, 5, 1 | 1, 4, −3 | 2, −1, 5 | 0, 0, 0 | 0, 0, 0 |
| 3 | Crimped rings | 2 | 3, −4, 2 | −3, 2 | −2, −1 | 47, −38, 77 | 4, 3, 5 |
| 4 | Braided handles | 2 | 2, 3, 4 | 5, 1 | 2, −4 | −45, 50, −94 | 3, 2, 3 |
| 5 | Six-loop fan | 2 | 3, 2, 0 | 1, 4 | 0, 1 | 50, 30, 65 | 6, 6, 6 |
| 6 | Interlaced crescents | 3 | 2, −3, −2 | 3, 2, 1 | 2, −3, 4 | 44, −39, 93 | 2, 5, 2 |
| 7 | Fourfold collar | 4 | 2, 3, 2 | 1, −2, 2, −1 | −1, 2, 5, −2 | −38, 44, −67 | 4, 4, 4 |
| 8 | Opposed loops | 2 | 2, 5, −3 | −1, 5 | 1, 3 | 50, 50, 100 | 2, 1, 2 |

### Why these are disjoint embedded traps

Use the enlarged disks $`|z|\le5/4`$. Since $`|A|,|B_0|\le1/2`$, $`|C_0|\le1`$ and $`Np\ge4`$, all cylindrical radii lie between $`1/3`$ and 5. At any longitude $`\phi`$ the $`p`$ preimages of each of the $`N`$ tubes have centers on the same regular $`Np`$-gon of radius one. Indeed their angular offsets are multiples of $`2\pi/(Np)`$ with indices $`i+Nqu`$ for $`0\le u<p`$. Coprimality gives every residue exactly once. Half the minimum separation is

```math
\sin\frac{\pi}{Np}\ \ge\ \frac{2}{Np}\ >\ \frac54 a.
```

Thus every point in the enlarged tubes has a unique tube coordinate. Its local inverse is smooth by solving for longitude and then the complex disk coordinate. The strict bounds persist just beyond the enlarged tubes.

In model coordinates the images of disks above a fixed returning angle have centers on a regular $`d`$-gon of radius $`c`$ because $`\gcd(m_i,d)=1`$. The two inequalities

```math
c+\frac54r<1,\qquad
\frac54r < c\,\frac{2}{d}\le c\sin(\pi/d)
```

give strict trapping and disjointness. Consequently $`F`$ is a smooth embedding even on the enlarged tubes. This supplies a smooth inverse on a neighborhood of the images of the original tubes. The code checks all the rational bounds.

## Realizing the return in eight dimensions

A smooth embedding can fail to extend to a homeomorphism of three-space. A flow has the further requirement that its motions between returns fit together continuously. The construction below stores three extra real coordinates during each revolution, then removes their influence on the spatial return exactly.

### A complete autonomous vector field

Write the state as $`(x,y,w)\in\mathbb R^3\times\mathbb R^3\times\mathbb R^2`$. Use the flat smooth step

```math
e(u)=\begin{cases}\exp(-1/u)&u>0,\\0&u\le0,\end{cases}
\qquad S(u)=\frac{e(u)}{e(u)+e(1-u)} .
```

Let $`\chi(z)=1-S((|z|^2-(9/8)^2)/((5/4)^2-(9/8)^2))`$. Define global smooth maps $`f,g`$ on three-space by

```math
f(H_i(\theta,z))=\chi(z) F(H_i(\theta,z)),\qquad
g(F(H_i(\theta,z)))=\chi(z) H_i(\theta,z)
```

on the respective enlarged tubes and images, with value zero elsewhere. Flatness at the outer boundary makes the extensions smooth. The clock satisfies

```math
\dot w=2\pi(-w_2,w_1)+\frac{1-|w|^2}{1+|w|^2}w.
```

If $`w\ne0`$, write $`s=\arg(w)/(2\pi)\bmod1`$. For $`j=0,1,2,3`$ use a pulse $`b_j(s)=4S'(4s-j)`$ on $`[0,1]`$ extended periodically. Each integrates to one and the four open supports are disjoint. With the positive multiplier $`\lambda`$ specified below, put

```math
\begin{aligned}
P_0(x,y)&=\left(0,\ (\log\lambda)\left[y+\frac{f(x)}{\lambda-1}\right]\right),\\
P_1(x,y)&=(-g(y),0),\\
P_2(x,y)&=\frac{\pi}{2}(y,-x),\\
P_3(x,y)&=(-Df(g(x))y,0),\\
(\dot x,\dot y)&=S(4|w|-2)S(6-4|w|)\sum_{j=0}^{3} b_j(s)P_j(x,y).
\end{aligned}
```

Set the last line to zero at $`w=0`$. The radial cutoff is already zero near the origin. This field is smooth everywhere. Its norm grows at most linearly, since $`f,g,Df`$ are bounded. Hence all solutions exist uniquely for all positive and negative times.

### A quantitative collar bound

The following conservative constants specify the actual field in every row.

```math
\begin{aligned}
L&=6p+p(h+k+\ell)+|q|+|j|+2,\\
B&=\left\lceil(1+3L/p)/a\right\rceil,\\
C_i&=2d_i B+6|m_i|+4|t_i|+1,\\
U&=3L+\max_i C_i,\qquad
\lambda=(20 B U)^{-1}.
\end{aligned}
```

On each enlarged tube $`\|\partial_\theta H_i\|\le L`$. The cylindrical part costs at most $`5p`$, the three modulations at most $`p(h+k+\ell)`$, and the residual angular and frame terms at most $`|q|+|j|`$. For a unit-speed spatial path in the tube its inverse coordinates satisfy $`|\dot\theta|\le3/p`$ by the lower radial bound and $`|\dot z|\le B`$ by subtracting the angular term and dividing by $`a`$.

For a unit-speed path in an image of an enlarged tube these same bounds first apply to its model **output** coordinates. Recovering the model input divides angular speed by $`d_i`$. Differentiating the inverse disk transformation gives

```math
|\dot z_{\rm in}|\le
  2d_i\left(B+c |m_i|\frac{3}{p d_i}\right)
   +\frac54 |t_i|\frac{3}{p d_i}\ \le\ C_i.
```

Thus $`\|D F^{-1}\|\le U`$ there. For $`x\in T_i`$, $`\|y\|\le1`$ the segment from $`F(x)`$ to $`u=F(x)+\lambda y`$ stays in that image with recovered input radius at most $`1+C_i\lambda<9/8`$. Indeed an attempted first exit would already contradict the derivative bound on the segment up to exit. Therefore

```math
v=g(u)-x,\qquad \|v\|\le U\lambda\|y\|=\frac{\|y\|}{20B}.
```

Likewise the spatial segment from $`x`$ to $`x+v`$ stays in the enlarged tube with coordinate radius at most $`1+B\|v\|<9/8`$. The two cutoffs equal one everywhere needed for the return calculation.

### Computing the exact Poincaré map

Take $`w=(r_0,0)`$ with $`3/4\le r_0\le5/4`$. The angular speed is one revolution per unit time. The radius stays in this interval and the pulse prefactor is one. The scalar $`1/|w|-|w|`$ decays by the factor $`e^{-t}`$, so each positive time moves both boundary radii strictly inside.

The first three unit pulses send the initial pair $`(x,y)`$ successively to

```math
(x,u),\qquad (-v,u),\qquad (u,v).
```

During the fourth pulse, in its own integrated time $`0\le\tau\le1`$, the unique solution is

```math
\left(F\big(x+(1-\tau)v\big),\ v\right).
```

At $`\tau=0`$ this is $`(u,v)`$. The chain rule and the collar bound give precisely $`P_3`$. Thus the exact return sends $`x`$ to $`F(x)`$ independently of the initial memory and radius. The memory becomes $`v`$ and contracts in norm by a factor at most $`1/(20B)`$. This proves strict trapping on the seven-dimensional section block

```math
T_i\times\{\|y\|\le1\}\times[3/4,5/4].
```

Its nested image intersection is exactly $`K_i\times\{0\}\times\{1\}`$, where $`K_i=\bigcap_{n\ge0}F^n(T_i)`$. The radial and memory statements follow from uniform convergence to 1 and 0, and the zero-memory unit-radius slice realizes every nested spatial image. Invariance with equality and uniform neighborhood attraction follow by intersecting nested nonempty compact sets and using the continuous invertible time map.

Sweep the intersection through times in $`[0,1]`$. The resulting $`\mathcal A_i`$ is invariant under the full flow. The clock is transverse to the section, so the open section block swept for bounded times around a full revolution is a neighborhood of the swept intersection. Uniform continuity on compact flight segments lifts uniform attraction to this neighborhood. This proves attraction for the Euclidean ODE.

### Applicability to the earlier maps

The four-pulse argument works for any smooth embedding of a compact trapping region into its interior that is a local diffeomorphism on a neighborhood. Use a sufficiently small enlarged region on which it is injective, smooth cutoffs equal to one near the original compact sets, and a sufficiently small $`\lambda>0`$ by compactness and the inverse derivative bound. Such an enlarged region exists by local injectivity and compactness. Otherwise colliding pairs in arbitrarily small neighborhoods would converge to equal points of the original compact region, contradicting local injectivity.

In particular it applies separately to the [219 certified Fourier braids](../research/shape_search_20261121/braids/README.md) and the [24 variable-radius solenoids](atlas-solenoid.md). Their base derivatives are positive and their fiber linear parts are invertible everywhere on their tori. Their strict inequalities give the collars. This is a realization with auxiliary coordinates. The three-dimensional obstruction for 213 of the earlier Fourier examples is unaffected.

## Dynamics on the attracting sets

### Histories, dense orbits and entropy

Each $`K_i`$ is connected because the nested compact tori are connected. In model coordinates each point determines unique past angles $`\theta_{-n}`$ by injectivity. Conversely a compatible past $`d\theta_{-n-1}=\theta_{-n}\bmod 2\pi`$ determines nested disks of diameters $`2r^n`$, hence one point. This is a homeomorphism with the inverse limit of multiplication by $`d`$ on the circle. Reading a finite past is continuous by compact injectivity and controlling a long finite past gives an arbitrarily small fiber error.

A bi-infinite sequence of $`d`$ symbols gives a history by taking the digits from each index forward as a base-$`d`$ fraction and multiplying by $`2\pi`$. Every history is obtained this way, using a forward expansion and prepending the chosen inverse branches. This continuous factor of the full shift is mixing and has dense periodic points, since sufficiently separated finite words can be prescribed independently and every finite word can be repeated periodically. A dense forward orbit is explicit. Concatenate all words in increasing length and lexicographic order, and choose any past. Every finite pattern occurs arbitrarily late. The corresponding orbit sweeps densely through the flow attractor.

The shift gives the entropy upper bound $`\log d`$. The angle factor gives equality. At resolution below $`2\pi/d`$, the $`d^n`$ equally spaced angles separate under the first $`n`$ iterates. For two distinct grid indices cancel the largest power of $`d`$ dividing their difference, then iterate until their separation is a nonzero multiple of $`2\pi/d`$. Each fixed angle of the $`n`$th iterate has a unique repeating past, giving exactly $`d^n-1`$ fixed points of the section iterate. The time-one flow on $`\mathcal A_i`$ is a factor of the product of the section map with the identity on the flight interval. An identity factor adds no entropy, and the invariant section gives the reverse inequality.

For almost every angle every finite base-$`d`$ word occurs infinitely often. For each fixed word the disjoint trials under uniform digits are independent and have positive success probability. Take the intersection over the countable set of words. Every initial disk point at such an angle shadows a point of the section attractor with the same angle up to distance $`2r^n`$ in the model after $`n`$ returns. Memory and radius errors vanish uniformly. Thus the whole $`K_i`$ is the section omega limit. Smooth section coordinates and smooth flow boxes preserve null sets, proving the full-volume statement in the attracting neighborhood.

### Uniform hyperbolicity

The derivative on the spatial section in model coordinates has diagonal blocks $`d`$ and $`rO`$, with $`O`$ a planar rotation, lower-left block $`b`$ and upper-right block zero. The disk is uniformly stable. The unstable line has slope $`u`$ determined by

```math
u(Fx)=\frac{b(x)+rO(x)u(x)}{d}.
```

Since the inverse exists on $`K_i`$, the right side defines a contraction of continuous slopes in the uniform norm with ratio $`r/d`$. Its fixed point gives an invariant line with expansion comparable to $`d^n`$ over $`n`$ steps. The extra memory derivative at zero memory is $`\lambda Dg(F(x))`$, and its spatial cross derivative vanishes because $`g(F(x))=x`$ identically on the collar. The radius multiplier is $`e^{-1}`$. Thus these extra directions are stable. Transporting the splitting along the smooth compact flights adds the neutral flow direction. There is one expanding direction, six contracting directions and one flow direction.

### Dimensions

At fixed angle, histories sharing $`n`$ past choices lie in a disk of radius $`r^n`$. Two histories first differing at the next choice are separated by at least

```math
(2c\sin(\pi/d)-2r)r^n.
```

The prefactor is positive. Give each past choice equal mass independently. A fiber ball of small radius $`t`$ at a support point therefore has mass between constant multiples of $`t^\sigma`$, with $`\sigma=\log d/\log(2d)`$. Indeed a cylinder of diameter at most $`t`$ fits in the ball, and a cylinder a fixed number of levels earlier contains the ball's intersection with the fiber by separation. A level-$`n`$ cylinder has mass $`d^{-n}=r^{n\sigma}`$.

Match nearby angles by moving their $`j`$th past angle by the present angular displacement divided by $`d^j`$. The resulting displacement in the model disk is at most the initial angular displacement multiplied by

```math
\frac{c|m_i|+r|t_i|}{d-r}.
```

This follows by summing the errors in the contracting disk transformations. Local angular intervals with these matched histories are therefore bi-Lipschitz products of an interval and a fixed fiber. The reverse bound follows by first comparing angles, then undoing the matching displacement. The smooth compact tube coordinates preserve those bounds. Multiplying the fiber mass bounds by the interval length gives ball masses comparable to $`t^{1+\sigma}`$. Smooth flow boxes give another interval factor. The usual covering lower bound and disjoint-ball packing upper bound then give the dimensions in the first table, with positive finite Hausdorff measure in each indicated dimension.

## The link survives the infinite intersection

First consider the cores of the companion tubes $`T_i`$. Decrease the three modulation amplitudes to zero continuously. All separation inequalities persist, so this is an isotopy of the cores. Their union is the torus link of type $`(Np,Nq)`$, each core winding $`p`$ times longitudinally and $`q`$ meridionally. Each individual companion is knotted. For example, in the three-sphere the complement of a $`(p,q)`$ core has group

```math
\langle u,v\mid u^p=v^q\rangle .
```

Indeed remove a tubular neighborhood of the core from the two solid tori on the two sides of the standard torus. Each piece still retracts onto its central circle, and their common annulus has core mapping with degrees $`p`$ and $`q`$. Van Kampen gives the presentation. Its quotient $`C_p*C_{|q|}`$ is nonabelian, whereas the unknot has cyclic complement group.

Any two companion cores have absolute linking number $`|pq|`$. Push one slightly inward on a smaller concentric torus. There it is homologous to $`p`$ times the central circle, which links the outer curve $`q`$ times. For the nested tubes $`T_{i,n}=F^n(T_i)`$ the core winds $`d_i^n`$ times in $`T_i`$. Linking is bilinear on these disjoint homology classes. The absolute linking number of any pair of nested cores is therefore

```math
|pq|\,d_i^n d_j^m\qquad (i\ne j).
```

If a sphere disjoint from $`K_i,K_j`$ separated them, sufficiently deep tubes would lie on opposite sides by compactness. Curves on opposite sides have zero linking, contradicting this formula. Thus the limiting compact sections themselves cannot be separated by such a sphere. This argument makes no assertion that a solenoid is a single closed knot.

### An infinite family of inequivalent section links

For any two components remove all factors of the two degree primes $`d_i,d_j`$ from $`|pq|`$. The remaining integer is an invariant under ambient homeomorphism of the compact section union, with components identified by their degree primes.

To see this, the nested tori form a neighborhood basis of each component. An ambient homeomorphism would give two such bases of the same target component. Interleave them by strict inclusion. Absolute windings multiply under inclusion by functoriality on first homology. Each successive winding of the interleaved tail divides a power of the first degree prime and a power of the second, by looking at the two surrounding pairs of same-basis tori. In particular no winding is zero. Different primes would force all these windings to be one, impossible even on one of the two bases. Thus the prime agrees, and every intervening winding is a power of that prime. For two components, moving between interleaved bases changes the absolute core linking number only by these prime factors. Ambient homeomorphisms preserve absolute linking, proving the claim.

The function `family(N,q)` takes $`N=2,3,4`$, $`p=2`$, any prime $`q\ge5`$, zero drift and $`j=0`$. It uses the first $`N`$ entries of $`(1,-2,2,-1)`$ and $`(1,0,-1,2)`$ for the center and twist frequencies respectively. For the two components of degrees 2 and 3 the invariant is exactly $`q`$. This gives infinitely many inequivalent spatial section links for each permitted number of basins. The eight selected designs are examples, without a claim that the eight are pairwise inequivalent.

## Reproduction

Run from the repository root with Python and NumPy. The optional `--integrate` diagnostic also uses SciPy. Replace `RUN` with an external work directory.

```sh
python research/frontier/flow_knots.py check
python research/frontier/flow_knots.py check --integrate
python research/frontier/flow_knots.py sample --cases 1 5 --out RUN/link.npz
```

The first command checks the exact rational bounds for all eight designs and tests the inverse and derivative implementations numerically. The second additionally integrates the eight-dimensional vector field for one nonzero-memory initial condition in every basin and compares it with the analytic return. All 20 state errors in the reference run were below $`3\times10^{-12}`$. The numerical comparisons are implementation checks. The proof uses the formulas and rational inequalities.

Each `case_n` array contains the three coordinates at the section. The matching `labels_n` array gives zero-based basin indices. The sampler starts each orbit at angle $`2\pi/P`$, disk coordinate zero, memory zero and clock $`(1,0)`$ with $`P=150067`$. It discards 64 returns, then keeps returns 65 through $`64+P-1`$. Each degree is a primitive root modulo the prime $`P`$, checked by trial division and modular exponentiation at every prime divisor of $`P-1`$. Thus every nonzero angular numerator occurs once. The sample is computed by the spatial return, avoiding accumulated numerical time-integration error.

### Machine-checked section theorems

The [Lean proof](../research/frontier/flow_knots.lean) treats the actual complex disk update for every $`d\ge2`$ and arbitrary integer center and twist frequencies. On the unit tube it proves compact attraction, invariance with equality, uniform shadowing, mixing, dense periodic points and strictly positive Mathlib cover entropy. It also proves injectivity given a Bézout identity for $`m_i,d_i`$. For the separation step it bounds the geometric sum of a nontrivial $`d`$th root of unity to show its distance from one is at least $`2/d`$. This weaker chord estimate suffices on the unit disk.

The theorem `extended_result` proves compact attraction, the exact identity of the maximal invariant set, and positive entropy on the **extended section**. It assumes continuity of the spatial coordinate and cutoff maps and the memory estimate with factor $`1/2`$, weaker than the $`1/(20B)`$ bound established above. It uses the smaller radial block $`|1/r_0-r_0|\le1/4`$, contained in the clock band. The smooth embedding, pulse integration, collar estimate, topology of the links, exact entropy and Hausdorff dimensions use the written proofs.

Use the [same Lean 4.24.0 and pinned Mathlib preparation as the atlas](atlas-models.md#reproduction), then run

```sh
python research/frontier/flow_check.py ../mathlib4
```

The [driver](../research/frontier/flow_check.py) rebuilds the four atlas dependencies, compiles the new proofs and generates an application to every one of the 20 basin updates. Each application checks the frequency pair and an explicit Bézout identity. The driver audits theorem dependencies, allowing only `propext`, `Classical.choice` and `Quot.sound`.

### What the finite sample proves

An exact rational starting angle has periodic base dynamics. Its limiting orbit is a single unstable cycle of period $`P-1`$. The full attractor is the closed set reached as the omega limit of the dense starts described above.

The sampler nonetheless has a whole-set approximation bound. For any depth $`0\le k\le31`$, the previous angles $`k`$ returns before the retained block form the same complete nonzero residue set. Every possible past angle lies within $`2\pi/P`$ of one of them. Match at this earlier time, allowing disk error at most two, and propagate for $`k`$ returns. The section Hausdorff error is at most

```math
2a r^k+
\frac{44}{7P}\left(L+a\,\frac{c|m_i|+r|t_i|}{d-r}\right)d^k .
```

The first term handles arbitrary disk histories. The second uses propagation of angular error and the earlier derivative bounds, with $`2\pi<44/7`$. The reverse sample-to-set bound follows by matching the same angle exactly to a point of the attractor at the earlier time. The verifier takes the minimum of these rational bounds per component. All default samples have error less than 0.047 in the displayed three-space before roundoff.

There is even a dense start shadowing this finite block. Let $`M=64+P-1+64`$ and replace the initial angle fraction by $`d^{-M}(\lfloor d^M/P\rfloor+\alpha)`$, where $`\alpha`$ has the concatenated word expansion described above. After $`M`$ steps its base starts reading that dense expansion. Through the last retained return the two angular fractions differ by at most $`d^{-64}`$ in circular distance. With identical initial disk coordinates the displayed error stays below

```math
2\pi\left(L+a\,\frac{c|m_i|+r|t_i|}{d-r}\right)d^{-64}.
```

This is below $`3\times10^{-17}`$ for the eight designs in exact arithmetic. Neither bound includes floating-point evaluations, camera projection or density bins.
