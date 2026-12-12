# One-form scattering recovers a link invariant

[Observation experiments](frontier-hidden.md) · [Scalar reflection](frontier-scattering.md) · [Hyperbolic links](frontier-links.md) · [Homology test](frontier-many.md#a-topological-test-without-labels)

**Result.** In the [pair of sixteen-component links](frontier-solid.md#the-common-topological-input) and in each [family of $`p`$ hyperbolic link complements](frontier-links.md), the unperturbed Hodge Laplacians are unitarily equivalent. Their coclosed one-form scattering matrices at zero energy are orthogonally conjugate by a map mixing cusps. Yet **no permutation of the cusps, even with an arbitrary invertible two-by-two matrix in each cusp, conjugates the threshold matrices of distinct types**. This holds over the real or complex numbers. The same impossibility holds at **every positive frequency outside a discrete set**, including an entire interval next to zero. The exceptional set can depend on the chosen cusp cross sections and has no finite accumulation point. The coordinate changes can depend arbitrarily on frequency.

The two coclosed channels at a cusp are the parallel one-forms on a flat cross section. The positive eigenspace of the threshold reflection records exactly the boundary classes extending over the compact core. This identity belongs to the Hodge theory of cusps. See [Jörn Müller, Theorem 1 and Section 3.3](https://arxiv.org/abs/1005.4606), with fiber dimension two and degree one, and [Müller and Strohmaier](https://arxiv.org/abs/0907.3517) for cylindrical ends. We give a direct proof for hyperbolic three-manifolds below to specify the normalization and the limit. For the sixteen-component links the matrix gives a short numerical test. Of the 560 unordered triples of cusps, **65 versus 62** span peripheral homology of dimension five. The larger families use high multiplicities of shared lines.

## Reading the topology from the matrix

Let $`X`$ be an oriented complete hyperbolic three-manifold of finite volume with torus cusps. Remove open cusp tails, leaving a compact core $`W`$ with boundary tori $`T_i`$. Give

```math
 E=\bigoplus_i E_i,\qquad E_i=H^1(T_i;\mathbb R),
 \qquad A=\mathrm{im}\big(H^1(W;\mathbb R)\longrightarrow E\big)
```

the inner products from the flat harmonic representatives. Write $`\Pi_A`$ for orthogonal projection. The threshold matrix in our convention is

```math
 S(0)=2\Pi_A-I .
```

Thus the matrix and the splitting into cusp spaces determine $`A`$ and all the subspaces

```math
 L_i=\mathrm{im}\big(E_i^*\longrightarrow A^*\big)
```

by dualizing the coordinate maps on $`A`$. The dual of the surjection $`H^1(W)\to A`$ embeds $`A^*`$ in $`H_1(W)`$. By functoriality it carries $`L_i`$ exactly to the image of $`H_1(T_i)\to H_1(W)`$. Every conjugacy respecting the splitting up to permutation would therefore preserve the numbers of lines shared by prescribed numbers of these images.

### Sixteen cusps

The [seven-sheeted suspensions](frontier-plykin.md#the-two-seven-sheeted-covers) use a sphere with four punctures and two pure lifts to spheres with sixteen punctures. Their interiors are link complements by the [pure braid construction](frontier-plykin.md#embedding-the-suspensions), taking the axis as one component. The return mapping class comes from a hyperbolic matrix on the double branched cover of the base sphere. Thus hyperbolization applies as in the [link comparison](frontier-links.md). Consider the complete hyperbolic metrics on these interiors. The conclusions apply also to the interiors of the [solid attracting domains](frontier-solid.md), which use the same mapping tori.

Label the punctures from 0 to 15 by listing the cycles of the four peripheral permutations in order $`A,B,C,D`$, sorting cycles of each permutation by their least element. For each lifted twist write down its exponent $`e`$ and the puncture set $`H`$ on either side of its curve. Here are the cuts, with sets in a cell separated by a slash.

| Lift and exponent | Points | Lines |
| --- | --- | --- |
| First, $`2`$ | 0,5 / 1,6 / 2,7 | 11,14 / 3,8 / 1,6,11,14 |
| First, $`1`$ | 0,5,10,12,13 / 1,2,6,7,11,14,15 | 0,4,5 / 2,7,9 |
| Second, $`-2`$ | 5,6,7,8,9,10,11,12 | 5,6,7,8,9,10,11,12 |

The [cut tree](frontier-plykin.md#the-cup-product-test) gives the first two rows before gluing back any even twists. Its vertices correspond to orbits of $`A,B`$ or of $`C,D`$, with an edge for each cycle of $`AB`$. Delete an edge and take all punctures in one resulting component. The exponent is two divided by the cycle length. The other base twist lifts to one curve since $`BC`$ is a seven-cycle. The curve separates the $`B,C`$ punctures from the rest and has exponent $`-14/7`$.

Let $`m_i`$ be the oriented page meridians, with their sole relation $`\sum_i m_i=0`$, and take a reference clock class $`z`$. These generate first homology with no other relations by the mapping torus sequence, since a pure return fixes the page meridians. Set

```math
 M_{ij}=\sum_{(e,H)} e\,\mathbf 1_H(i)\,\mathbf 1_H(j).
```

Choose a puncture as infinity and temporarily take every side $`H`$ avoiding it. Then

```math
 L_i=\left\langle m_i,\ z+\sum_j M_{ij}m_j\right\rangle .
```

Indeed use the pure braid isotopy rotating each disk by its signed number of full turns and a vertical reference outside all moving strands. The parallel of a strand winds by $`e`$ about each other strand in the same disk. These windings add under concatenation and give its other meridian coefficients, with its own coefficient immaterial. The reference clock and the sum of the finite meridians give the plane at infinity. A reversal of the common twist convention merely reverses the sign of the clock generator in the formula. Replacing any side by its complement changes the indicated meridian sum by a vector independent of $`i`$ since all meridians sum to zero. This can be absorbed in $`z`$, so the table can be used as written.

For a triple $`i,j,k`$, the three meridians and one clock lift have rank four. Modulo them the two remaining generators are differences of rows restricted to the thirteen other columns, modulo constant vectors by the meridian relation. Fix one such outside column $`t`$ and form the two rows

```math
 M_{u z'}-M_{i z'}-M_{u t}+M_{i t},
 \qquad u=j,k,\quad z'\notin\{i,j,k,t\}.
```

Adding the rank of this two-row array to four gives $`\dim(L_i+L_j+L_k)`$. Checking the entries and two-by-two minors over all triples gives the following counts. The [exact verifier](../research/frontier/scattering.py) computes the cuts directly from the permutations.

| Dimension | Points | Lines |
| ---: | ---: | ---: |
| 4 | 0 | 0 |
| 5 | 65 | 62 |
| 6 | 495 | 498 |

**A direct matrix test.** For a triple $`J`$ let $`S_{JJ}`$ denote the six-by-six principal block for those cusps. Put $`d_J(s)=\det(I_6+S_{JJ}(s))`$. At zero the matrix being tested is twice the Gram matrix of the orthogonal projection from $`\bigoplus_{j\in J}E_j`$ into $`A`$. Its rank is exactly the dimension in the table, since this projection is the adjoint of the restriction to those coordinates. Therefore **65 versus 62** of the determinants vanish, and all others are strictly positive. A single scalar function distinguishes the two systems even without retaining which triple produced which value. Take the coefficient of $`x^{496}`$ in

```math
 \prod_{|J|=3}\big(1+x\,d_J(s)\big).
```

At zero this coefficient vanishes on the point side and is positive on the line side. By meromorphic continuation its two values differ outside a discrete set. Every determinant here is invariant under invertible changes of basis within the three cusps.

### Arbitrarily large families

For the type indexed by $`u\in\mathbb F_p`$, take the integers $`B`$ and $`R_t=(B+1)3^t`$ of the [construction](frontier-many.md#a-topological-test-without-labels). For $`0\le t<p`$, the [intersection calculation](frontier-many.md#changing-the-return-map-while-preserving-the-test) gives

```math
 \#\big\{\ell:\dim\ell=1,\quad
 2R_t\le\#\{i:\ell\subset L_i\}\le 2R_t+B\big\}
 =\begin{cases}
 p^k & u=t,\\
 0 & u\ne t .
 \end{cases}
```

Although derived over the rationals, this count is unchanged over the reals or complexes. Every line counted lies in at least two of the colored images since at most $`B`$ images are uncolored. Any two distinct colored components have images intersecting in dimension at most one. These are rational subspaces, so each nonzero such intersection is a rational line extended to the coefficient field. Membership in every other image is unchanged by that extension. This proves the claimed obstruction. The colors serve only to verify finiteness and the formula.

### Conjugacy at positive frequencies

At small positive frequencies use the continuity and unitarity proved below. If an invertible cuspwise map $`C`$ intertwines two unitary matrices then $`C^*C`$ commutes with the first. Thus $`C(C^*C)^{-1/2}`$ is a unitary intertwiner with the same cusp permutation, since $`C^*C`$ is block diagonal. If such matches existed along a sequence tending to zero, pass to a constant permutation and a convergent subsequence in the finite product of unitary groups. Its limit would give a forbidden threshold match.

The global orthogonal comparison follows from the [sheet intertwiner](frontier-transplant.md#explicit-optimal-operators). Use the same cutoff tori downstairs and their preimages upstairs. In a base cusp the parallel channels identify with the peripheral-invariant sheet vectors tensored with the two parallel forms downstairs. A lift of degree $`d`$ uses the indicator of its sheet orbit divided by $`\sqrt d`$, since pulling a form back to that torus multiplies its squared norm by $`d`$. Restriction of the sheet intertwiner to these invariant vectors, tensored with the identity on the forms, is orthogonal. It intertwines the equation and both sets of asymptotic coefficients, preserving the finite energy remainder. This gives conjugacy for the whole meromorphic family of matrices, with the same change of coordinates at every frequency.

To control the remaining frequencies, fix a cusp permutation and let $`C`$ range over complex matrices supported on its two-by-two blocks. The equations

```math
 C S_1(s)-S_2(s)C=0
```

are linear in those entries with meromorphic coefficients on the plane, as proved below. Choose a maximal minor of the system that is not identically zero, using the empty minor for rank zero. Except at its zeros and the coefficient poles, elimination gives a basis of the solution space depending meromorphically on $`s`$. The determinant of a general linear combination of the basis matrices is a polynomial in the combination coefficients with meromorphic functions as coefficients. Each such function vanishes on a small open interval of imaginary parameters by the preceding obstruction, avoiding the discrete exceptions. Hence each vanishes identically. Outside the exceptional set every solution is singular. Take the finite union over all permutations and pairs of types. This proves the claimed frequency range.

The obstruction depends on the peripheral homology of the examples. For the [four-component pair and its powers](frontier-four-links.md#identical-peripheral-homology-and-threshold-scattering) and the [three-component fillings](frontier-few-links.md) the peripheral maps agree. In those cases **cuspwise isometries suffice at zero**. For an experiment using scalar waves and a controlled perturbation on those examples see [scalar reflection](frontier-scattering.md).

## One-form scattering in these coordinates

Use the nonnegative Hodge Laplacian $`\Delta_1=d\delta+\delta d`$. In each tail take the metric

```math
 dt^2+e^{-2t}g_i,\qquad t\ge 0,
```

where $`g_i`$ is the metric on $`T_i`$. For a one-form let $`h(t)\in E`$ denote its tangential constant Fourier component in the flat coordinates. A one-form's squared tangential norm gains $`e^{2t}`$ while area loses exactly the same factor. For a real parameter $`s>0`$ define $`S(s)a=b`$ by solving

```math
 (\Delta_1+s^2)\omega=0,\qquad
 h(t)=e^{st}a+e^{-st}b .
```

Require the remainder in the tails to be square integrable with square integrable exterior derivative and codifferential. This starts at negative spectral energy. We will verify that the matrix continues holomorphically to a neighborhood of zero and gives the oscillating waves at $`s=i\tau`$ with energy $`\tau^2`$. Translating the cutoff in each tail only rescales the two coefficients by reciprocal exponentials tending to one at zero. The flat norm of a parallel one-form is conformally invariant under this translation after integration over the torus.

For globally square integrable forms consider the quadratic form

```math
 Q_s(\omega)=\|d\omega\|^2+\|\delta\omega\|^2+s^2\|\omega\|^2 .
```

Its domain consists of forms with both weak derivatives indicated here in $`L^2`$. Smooth compactly supported forms are dense for the norm given by $`Q_1`$. Indeed one cuts off at increasing $`t`$ with bounded first derivatives, then uses local elliptic regularity for $`d+\delta`$ and smooth approximation on compact sets. On the tails the part contributed by $`h`$ is

```math
 \int_0^\infty \left(\|h'(t)\|^2+s^2\|h(t)\|^2\right)\,dt .
```

This follows from $`dh=dt\wedge h'`$ and $`\delta h=0`$. There are no cross terms with nonconstant Fourier components or with the constant normal component $`f(t)\,dt`$. In particular $`h(0)`$ is a bounded trace on the form domain and every value is attained by collar extension.

## A finite matrix from minimization

For $`s>0`$ and $`w\in E`$, minimize $`Q_s`$ subject to $`h(0)=w`$. This is orthogonal projection onto a closed affine space for an equivalent Hilbert norm. The unique minimizer depends linearly on $`w`$. Its constant tangential part is $`e^{-st}w`$, the unique minimizer of the half-line integral with that trace. Hence a symmetric nonnegative matrix $`\Lambda_s`$ is defined by

```math
 \min_{h(0)=w} Q_s(\omega)
   =s\|w\|^2+\langle\Lambda_s w,w\rangle .
```

Replace the minimizing tail component by $`e^{st}a+e^{-st}b`$ with $`w=a+b`$. For a compactly supported test form with trace $`v`$ the original polarized form has value $`\langle(sI+\Lambda_s)w,v\rangle`$, by the Euler equation on the zero-trace space. The replacement adds $`-2s\langle a,v\rangle`$ by integration by parts on the half-line. The seam therefore matches precisely when

```math
 (sI+\Lambda_s)(a+b)=2s a,\qquad
 S(s)=2s(sI+\Lambda_s)^{-1}-I .
```

This constructs a weak solution, smooth by interior elliptic regularity across the seam. The difference of any two solutions with the same $`a`$ is globally in the form domain. Testing against itself by density gives uniqueness.

## Which modes survive at zero?

First, $`A`$ equals its annihilator under the nondegenerate boundary pairing $`(w,v)\mapsto\int_{\partial W} w\wedge v`$. Indeed in the exact sequence of the pair the connecting map $`H^1(\partial W)\to H^2(W,\partial W)`$ is dual up to sign to the restriction map by Stokes' theorem and Poincaré–Lefschetz duality. Its kernel is $`A`$.

For $`v\in A`$ choose a smooth closed representative $`\beta_v`$ on the core, linear in $`v`$, equal to the parallel form $`v`$ in a collar. This is possible because the difference there is exact, so its primitive can be cut off. For any admissible form of trace $`w`$,

```math
 \int_{\partial W}w\wedge v=\int_W d\omega\wedge\beta_v .
```

Only the tangential average pairs with $`v`$, and the identity extends by density. The right side is bounded by $`C\|d\omega\|_{L^2(W)}\|v\|`$. By finite dimensionality and the annihilator identity this gives, uniformly in $`s`$,

```math
 \langle\Lambda_s w,w\rangle\ge c\,\mathrm{dist}(w,A)^2,
 \qquad c>0 .
```

For the reverse estimate on $`A`$, extend $`\beta_w`$ to the tails by the constant form $`w`$. Write $`\gamma`$ for the form equal to $`\beta_w`$ on the core and zero on the tails. Project $`\gamma`$ in $`L^2(X)`$ onto the closure of $`d C_c^\infty(X)`$ and denote the projection by $`q`$. Then $`\beta_w-q`$ is closed since $`dq=0`$ in distributions. It is also coclosed. Indeed $`\gamma-q`$ is orthogonal to compactly supported gradients, and the added constant tangential tail has zero pairing with every such gradient by integration on the tori. Thus $`\beta_w-q`$ is smooth. The tangential average of $`q`$ on the tails is zero by approximation with gradients.

Replace the constant tangential tail $`w`$ of this smooth form by $`e^{-st}w`$, preserving the trace. The replacement contributes exactly $`s\|w\|^2`$ to the half-line integral. On the separate core and tails the remaining part $`\gamma-q`$ is closed and coclosed with norm at most $`C\|w\|`$. No seam term arises for the whole trial form because the replacement agrees at zero. It follows that

```math
 \langle\Lambda_s w,w\rangle\le C^2s^2\|w\|^2
 \quad (w\in A).
```

Now $`z=s(sI+\Lambda_s)^{-1}a`$ minimizes $`\|z-a\|^2+\langle\Lambda_s z,z\rangle/s`$. Comparison with $`\Pi_A a`$ bounds $`z`$, forces every limit point into $`A`$ and gives it distance to $`a`$ at most $`\|a-\Pi_A a\|`$. Hence $`z\to\Pi_A a`$ and $`S(s)\to 2\Pi_A-I`$.

## Continuation to all frequencies

There is a second kind of zero Fourier mode, the normal form $`f(t)\,dt`$. We first show it vanishes in this experiment. For $`s>0`$, applying $`\delta`$ to the equation gives

```math
 (\Delta_0+s^2)\delta\omega=0,\qquad \delta\omega\in L^2(X),
```

because the prescribed tangential part is coclosed. Thus $`\delta\omega=0`$ by nonnegativity and essential self-adjointness of the scalar Laplacian on a complete manifold. Equivalently, test this scalar equation against the solution times a squared cutoff tending to one with gradient tending uniformly to zero. In the zero Fourier component this says $`-f'+2f=0`$, hence $`f=0`$ since $`e^{2t}`$ is not square integrable with weight $`e^{-2t}`$. Every $`w`$ in the minimization occurs in this construction by taking $`a=(sI+\Lambda_s)w/(2s)`$. Only the tangential component was replaced. Consequently every minimizer also has zero constant normal component on the tails.

Let $`\mathcal V`$ be the closed subspace of the form domain with **all** constant Fourier components zero throughout the tails. Its inclusion into $`L^2(X)`$ is compact. In fact the Weitzenböck identity in curvature $`-1`$ gives $`\|\nabla\eta\|^2=Q_0(\eta)+2\|\eta\|^2`$, first on compactly supported smooth forms and then by density. In the orthonormal coframe of $`dt`$ and $`e^{-t}`$ times parallel flat covectors the connection coefficients are bounded. Horizontal derivatives of the coefficient functions carry a factor $`e^t`$. Applying the flat torus Poincaré inequality to each zero-mean coefficient at each height gives

```math
 \|\eta\|^2_{L^2(t>T)}
 \le C e^{-2T}\big(\|\nabla\eta\|^2+\|\eta\|^2\big),
 \qquad \eta\in\mathcal V .
```

This uniform tail bound and Rellich compactness on compact subsets give the assertion.

Take $`F_w`$ to be a smooth extension on the core equal to $`w`$ in a collar, linear in $`w`$, paired with zero on the tails. Evaluate $`Q_s`$ on pairs of pieces separately on the core and tails, with polarized form $`B_s`$. The minimum defining $`\langle\Lambda_s w,w\rangle`$ is precisely the minimum of this piecewise form on $`F_w+\mathcal V`$. Indeed restoring the tangential component $`e^{-st}w`$ on the tails gives admissible global forms, and the original minimizer belongs to this class after removal of that component by the vanishing just proved.

With the $`Q_1`$ inner product on $`\mathcal V`$, the equation for the minimizing correction $`v\in\mathcal V`$ is

```math
 B_s(v,\cdot)=-B_s(F_w,\cdot),\qquad
 B_s|_{\mathcal V}\ \longleftrightarrow\ I+(s^2-1)K,
```

where $`K`$ represents the $`L^2`$ pairing. This operator $`K`$ is compact, self-adjoint and nonnegative by the compact inclusion. The spectral theorem gives a meromorphic inverse of $`I+(s^2-1)K`$ on the complex plane. Thus the correction and $`\Lambda_s`$ extend meromorphically in $`s^2`$, using bilinear complexification in the polarized formula. The finite matrix formula for $`S(s)`$ gives a meromorphic function on the plane. The real limit already proved removes its possible pole at zero.

For $`s=i\tau`$ with real $`\tau\ne0`$ away from the discrete poles of the constrained inverse, $`\Lambda_s`$ is real symmetric. Each real eigenvalue $`\mu`$ contributes a scattering eigenvalue $`(i\tau-\mu)/(i\tau+\mu)`$ in an orthonormal basis. Thus $`S(i\tau)`$ is unitary and all its possible poles on that line are removable by boundedness.

Finally the restored solution with the two prescribed waves solves the equation and is coclosed at regular parameters by continuation against compactly supported tests. It has finite energy after subtraction of the tangential waves on the tails. For uniqueness at the indicated nonzero frequencies, any such coclosed solution has zero normal constant mode by the same first-order equation. After removing the waves it satisfies the constrained equation by testing against $`\mathcal V`$ with compact support, dense there by cutoff in $`t`$. Testing also against collar extensions with arbitrary tangential trace gives $`\Lambda_s(a+b)=s(a-b)`$ by integration by parts. The constrained inverse and seam matrix are both invertible there. This identifies the continued coefficients with the oscillating coclosed waves. No assertion about incoming normal waves is required.

## Scope of the comparison

The use of sheet intertwiners is classical, as is the recovery of boundary restrictions at threshold. Other homological distinctions for strongly isospectral manifolds include the torsion examples of [Bartel and Page](https://doi.org/10.1112/jtopol/jtw023) for closed manifolds. Here first integral homology is free, and the obstruction comes from the positions of the individual peripheral subspaces over a characteristic-zero field. We did not find these triple counts or their block determinant test in the sources checked. This search does not establish priority.
