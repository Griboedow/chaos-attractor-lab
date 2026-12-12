# One local perturbation and one reflected wave

[Observation experiments](frontier-hidden.md) · [Four components](frontier-four-links.md) · [Fewer components](frontier-few-links.md) · [Arbitrarily many examples](frontier-links.md) · [One-form scattering](frontier-scattering-forms.md) · [Finite checks](../research/frontier/scattering.py)

Two link complements can have identical primitive complex lengths and scattering determinants. The scattering matrices can even agree after the same orthogonal change of channels at every frequency. Still, a wave sent into **one particular cusp** can separate the two systems after an arbitrarily weak, localized perturbation applied to both via their common base.

In fact there is an exact test for which marked cusps stay indistinguishable. For a cusp covering its base cusp once, a single complex reflection coefficient after the perturbation identifies the whole marked cover among all connected covers of that degree over the given base. The result uses exact data. It gives no lower bound on the separation in the presence of measurement error.

## The experiment

Let $`M=\Gamma\backslash\mathbb H^3`$ be connected, orientable, complete and of finite volume, with at least one cusp. Fix disjoint cusp tails, each with a height $`y`$ and metric $`y^{-2}(dy^2+g_0)`$ for a flat torus metric $`g_0`$. Write $`A`$ for its area in $`g_0`$. Consider all connected finite covers of this **fixed base**, with the lifted metrics and heights. A marking selects one cusp upstairs. A cusp of degree $`d`$ has section area $`dA`$ at reference height one, using the cusp formula even if the tail starts higher.

Use the nonnegative Laplacian. Perturb it by adding $`\epsilon V`$, where $`V`$ is lifted from a compactly supported smooth real function on the base. Equivalently for the results below, one can instead change the metric to $`e^{2\epsilon V}g`$. In either case all copies of the same small region in the covering receive the perturbation.

At parameter $`s`$, the eigenvalue is $`s(2-s)`$. Write $`q_j=(d_j A_j)^{-1/2}`$ for the normalized constant of cusp $`j`$, using the corresponding base area $`A_j`$. Our Eisenstein function for input $`i`$ has constant term at $`j`$

```math
 q_j\big(\delta_{ji}y^s+S_{ji}(s)y^{2-s}\big).
```

We call $`S_{ii}`$ the reflection coefficient. This convention specifies the two powers and uses the complex value, including phase. The physical line is $`s=1+i\tau`$ with $`\tau>0`$. For real $`s>2`$ the eigenvalue is negative. We will first prove identities there.

## Which marks can be distinguished?

Fix a reference lift of each base cusp in $`\mathbb H^3`$ and let $`P\le\Gamma`$ be its stabilizer. Write $`\Omega`$ for the transitive sheet set, using left actions. The selected cusp corresponds to a $`P`$-orbit $`O\subset\Omega`$ of size $`d`$. Its normalized indicator and overlap function are

```math
 v_O=d^{-1/2}\mathbf 1_O,\qquad
 c_O(\gamma)=\langle v_O,\gamma v_O\rangle
            =\frac{|O\cap\gamma O|}{d}.
```

The action factors through a finite group, so this is finite information. Changing the reference lift conjugates both comparisons at that base cusp by the same element.

**Reflection theorem.** Two marks give identical reflection coefficients as meromorphic functions for every common smooth compactly supported base potential exactly when they are over the same base cusp and have equal overlap functions on $`\Gamma`$. The same criterion holds for all common compactly supported conformal changes as above.

Moreover, **a single experiment suffices simultaneously** for the countably many marked finite covers of $`M`$. Choose a small open ball of possible centers with closure in a normal coordinate neighborhood in the core. Choose any fixed smooth nonnegative, nonzero radial profile supported in the unit ball, for example $`\chi(t)=\exp(-1/(1-t))`$ for $`0\le t<1`$ and zero for $`t\ge1`$. Take

```math
 V_{z,r}(x)=\chi\!\left(\mathrm{dist}(x,z)^2/r^2\right).
```

For almost every center $`z`$ and sufficiently small positive radius $`r`$ in the sense of product measure, then for every frequency $`\tau>0`$ outside a countable exceptional set, the following statements hold.

1. The derivative of the reflection coefficient at $`\epsilon=0`$ distinguishes exactly the inequivalent marks under the criterion.
2. The perturbed coefficient itself does so for all positive $`\epsilon`$ outside a countable set. In a finite list this works for **every** sufficiently small positive $`\epsilon`$.

The allowed radii range over a fixed interval $`(0,r_0)`$ small enough for embedded balls inside the chosen neighborhood. The amplitudes and frequencies can also be chosen in arbitrarily small open positive intervals. The exceptional sets can depend on the earlier choices. For the metric experiment sufficiently small changes preserve negative curvature by compactness of the changed region. They need not preserve constant curvature.

### A marked cusp covering once

Suppose the first marked orbit is $`\{x\}`$. Its overlap is the indicator of the stabilizer $`H=\Gamma_x`$. If a second marked orbit $`B`$ has that same overlap then every translate of $`B`$ either equals it or misses it, and its setwise stabilizer is $`H`$. The translates partition the second sheet set by transitivity. Sending each block $`\gamma B`$ to $`\gamma x`$ gives a well-defined equivariant quotient. The inverse image of $`x`$ is the single peripheral orbit $`B`$.

Thus equality is equivalent to the second cover **factoring through the first without splitting the selected cusp**. The converse follows by taking the blocks of such a quotient. At equal degree the quotient is an isomorphism of marked covers. The qualification on degree matters. If an end stays single throughout a tower, this channel can remain identical at every level.

## Why the whole scattering matrices agree up to mixing

Write the functions upstairs in local sheet coordinates as columns downstairs. Any orthogonal intertwiner $`T`$ of the sheet representations glues on overlaps and commutes with the Laplacian and the lifted perturbation. On each end it maps the $`P`$-invariant vectors isometrically to the corresponding invariant subspace of the other representation. The normalized orbit indicators are orthonormal bases there. In these bases the matrix of the restriction has entries

```math
 U_{B,O}=\langle v_B,Tv_O\rangle .
```

Take the direct sum over base cusps. With the lifted heights our normalized incoming and returning modes both transform by this constant orthogonal $`U`$. Indeed a mode on an orbit $`O`$ has sheet vector $`v_O/\sqrt A`$ times the indicated power of height. The torus averages are obtained by projection to the parallel constant modes, which the intertwiner respects. Uniqueness for large real $`s`$, then meromorphic continuation, give

```math
 S_2(s)U=US_1(s).
```

This also proves the sufficiency in the reflection theorem without an intertwiner of the whole representations. Equal overlap functions make the Gram matrices of $`\{\gamma v_O\}_{\gamma\in\Gamma}`$ equal, since the entries are $`c_O(\gamma^{-1}\eta)`$. Sending corresponding vectors to one another defines an equivariant isometry of their spans. These are reducing subspaces. For an incoming vector in the span, projection onto its orthogonal complement gives a solution with zero incoming term, hence zero for large real $`s`$. The isometry of the spans therefore identifies the selected reflected coefficients.

**Height conventions.** Changing height $`y`$ to $`b_j y`$ at cusp $`j`$ changes the normalized constant to $`q_j/b_j`$. With $`D=\mathrm{diag}(b_j)`$ the new scattering matrix is

```math
 S_{\rm new}(s)=D^{s-1}S(s)D^{s-1}.
```

Thus the determinants still match if the two products of the $`b_j`$ agree. This includes separate area-one normalizations $`b_j=(d_j A_j)^{-1/2}`$ when the cusp degrees match above each base end. Conjugacy by the very same constant matrix is asserted for lifted heights. For fixed alternative calibrations the reflection criterion acquires the additional condition of equal $`b_j`$ at the two marks, as seen also in the proof below.

This type of scattering comparison by induction is classical. See [Brenner and Spinu, Section 6](https://www.numdam.org/article/JTNB_2009__21_1_59_0.pdf), in particular the discussion following Proposition 6.2. The distinction between a determinant and an individually labeled matrix matters for multi-cusped manifolds. See [Garoufalidis and Reid, Section 2](https://arxiv.org/abs/1509.05309) and [Linowitz](https://arxiv.org/abs/2307.09718). Neither an infinite discrete spectrum nor equality of unperturbed matrices under a permutation is inferred from transplantation.

## Proof of the reflection theorem

### Existence, continuation and variation

For the unperturbed Eisenstein normalization and continuation see [Bonthonneau and Zelditch, introduction](https://arxiv.org/abs/1512.06802) and for the meromorphic resolvent see [Guillarmou and Mazzeo, Theorems 1.1 and 6.1](https://arxiv.org/abs/1002.2165). We use the continuation of the resolvent between compact supports and local Sobolev spaces, with finite-rank polar parts. The following reduction explains its use with a potential.

Put $`a=s(s-2)`$, so the equation is $`(\Delta+a+W)u=0`$ with $`W=\epsilon V`$. For the metric change put $`\omega=\epsilon V`$ and substitute $`u=e^{-\omega/2}v`$ into $`(\Delta_{e^{2\omega}g}+a)u=0`$. The formula in dimension three for the positive Laplacian gives the same potential equation for $`v`$ with

```math
 W=-\tfrac12\Delta\omega+\tfrac14|d\omega|^2+a(e^{2\omega}-1).
```

The substitution is the identity in the ends. For each fixed real perturbation and sufficiently large real $`s`$, an incoming cutoff power can be corrected by the square-integrable resolvent. A difference with zero incoming term is square-integrable and vanishes by positivity at large $`s`$.

Write $`R(s)=(\Delta+a)^{-1}`$ for the original continued resolvent. On a compact region containing the supports, the perturbed solution satisfies $`(I+R(s)W)v=E_i`$ after restriction there, where $`E_i`$ is the original incoming solution. The compactly restricted operator $`R(s)W`$ is compact on $`L^2`$ at regular parameters by local elliptic regularity and compact Sobolev embedding. The analytic Fredholm theorem, in its finite-rank meromorphic form, gives continuation in $`s`$ for fixed real perturbation and in $`\epsilon`$ for fixed regular $`s`$. In the latter application invertibility at zero suffices. The continued solution elsewhere is $`E_i-R(s)Wv`$. Taking its constant modes continues the scattering coefficients. On a fixed cusp collar outside the support these modes are linear combinations of the two indicated powers for $`s\ne1`$, with coefficients obtained from the value and normal derivative.

Let the dot denote variation at zero amplitude. The diagonal derivative is

```math
 \dot S_{ii}(s)=-\frac{1}{2s-2}\int \dot W\, E_i(s)^2\,d\mathrm{vol}.
```

For real $`s>2`$, integrate $`E_i(\Delta+a)\dot v-\dot v(\Delta+a)E_i=-\dot W E_i^2`$ on a high truncation. For the positive Laplacian the boundary term is $`\dot v\,\partial_\nu E_i-E_i\,\partial_\nu\dot v`$. Only the cross term between the incoming and returning powers in the selected cusp survives. Using $`\partial_\nu=y\partial_y`$, area scaling $`y^{-2}`$ and the normalization of $`q_i`$ gives $`(2s-2)\dot S_{ii}`$. Nonconstant modes decay exponentially in height by the decaying modified Bessel solution of each nonzero Fourier mode on the flat torus. Equivalently their integrated Wronskians vanish since both solutions use that same decaying branch. The identity continues meromorphically with the **bilinear square**, without complex conjugation.

For a potential the density paired with $`V`$ is $`E_i^2`$. For a conformal change integrate the Laplacian term by parts. Since $`\Delta E_i=-a E_i`$, the density becomes $`3a E_i^2+\langle dE_i,dE_i\rangle`$, again bilinear.

### The series at a point on the base

Fix the selected base cusp with area $`A`$. Let $`H_\alpha`$, $`\alpha\in\Gamma/P`$, be the translates of its height function on $`\mathbb H^3`$. If $`H_P`$ is the chosen one then $`H_{\gamma P}(x)=H_P(\gamma^{-1}x)`$. In sheet coordinates the selected Eisenstein function is

```math
 E_O(x,s)=\frac{1}{\sqrt A}
       \sum_{\gamma P\in\Gamma/P} H_{\gamma P}(x)^s \,\gamma v_O .
```

This is the usual absolutely convergent Eisenstein series for real $`s>2`$, regrouped over the base. Indeed the sheet vector is well-defined on each coset by $`P`$-invariance. For a given sheet the nonzero terms are precisely the translates for its selected end and have weight $`1/\sqrt{Ad}`$. Equivalently the formula is equivariant and has the prescribed incoming term. The ordinary cusp series converges locally uniformly there, and derivatives used here converge as well since $`|d\log H_\alpha|=1`$.

Fold the density of the variation down to a point of the base by summing it over the fiber. In the potential case the result is

```math
 F_O(x,s)=\frac1A\sum_{\gamma P,\eta P}
 \big(H_{\gamma P}(x)H_{\eta P}(x)\big)^s
 c_O(\gamma^{-1}\eta).
```

In the metric case multiply each summand by

```math
 3s(s-2)+s^2\langle d\log H_{\gamma P},d\log H_{\eta P}\rangle.
```

This polynomial has leading coefficient at least two. The series are absolutely convergent. With height recalibration by $`b`$ multiply each expression by $`b^{2s-2}`$.

### Recovering all overlaps

For almost every point in any open base ball, the products of heights from distinct **unordered** pairs of ideal endpoints are distinct. To see it, lift a coordinate ball to the upper half-space with coordinates $`(z,y)\in\mathbb R^2\times(0,\infty)`$. The possible heights are positive constants times $`y`$ at infinity and

```math
 \frac{y}{|z-\xi|^2+y^2}
```

at a finite ideal endpoint $`\xi`$. Different translates, including those from distinct base cusps, have different endpoints because a cusp subgroup is the full stabilizer of its parabolic fixed point. Each denominator is an irreducible real quadratic polynomial, a translated sum of three squares. Unique factorization identifies any pair from the product as a function, with a missing denominator accounting for infinity. This includes repeated endpoints. Equality at a point of two distinct such functions holds only on a null set. There are only countably many comparisons, so the union of the exceptional sets is null. The argument allows fixed scale factors $`b^2`$ for the products. For the same endpoints from the same base cusp, different scale factors give distinct functions as well.

At such a point a series difference groups by those products. Swapping the two endpoints leaves the coefficient unchanged. The set of product values has only finitely many elements above any positive bound by absolute convergence of the underlying positive height series. If there is a nonzero coefficient polynomial, take the largest product with such a coefficient. Divide by its $`s`$th power and the leading power of $`s`$ in its coefficient. The remaining terms go to zero as real $`s\to+\infty`$. Indeed their products are at most a fixed smaller bound and the sum of their third powers is finite, while the coefficient growth is at most quadratic. The nonzero leading limit excludes identical series.

A repeated endpoint already detects differing base cusps or calibrations. Otherwise the pair $`P,\gamma P`$ recovers $`c_O(\gamma)`$ since its coefficient is doubled for distinct endpoints and $`c_O(1)=1`$. Hence any inequivalent pair has distinct folded densities at some real $`s>2`$ somewhere in **every** open ball. This proves necessity by testing against a smooth compactly supported function there.

### A single bump and a single frequency

For each inequivalent pair fix one of these real parameters. At that parameter the density difference is real analytic in the base point by analytic elliptic regularity on hyperbolic space. Integrate it against $`V_{z,r}`$ and divide by $`r^3`$. This is a real analytic function of $`(z,r)`$ on the prescribed ball and radius interval. Indeed substitute $`x=\exp_z(r u)`$ in a local analytic orthonormal frame. The profile becomes the fixed smooth weight $`\chi(|u|^2)`$ on a unit ball and the remaining integrand is analytic in the parameters with locally uniform analytic bounds on this compact integration set. As $`r\downarrow0`$ the limit is the density difference at $`z`$ times the positive integral of the profile. Thus the function is nonzero somewhere and its zero set has measure zero.

The fundamental group of the fixed compact core is finitely generated. It has only countably many finite actions and markings up to isomorphism. Remove the null sets for every inequivalent pair. At any remaining center and radius the two derivatives for each such pair are distinct meromorphic functions of $`s`$. On the physical line exclude their coincidence points and all poles of the unperturbed resolvents and Eisenstein functions. These exclusions form a countable set. For each remaining frequency the difference of the actual coefficients, meromorphic in amplitude, has nonzero first derivative at zero. Exclude its zeros and poles and all poles in amplitude of the full compactly restricted Fredholm inverses. At the remaining points the inverses are jointly holomorphic locally, so the two continuations agree. For each pair these exceptions are at most countable and do not accumulate at zero. A finite list admits a common punctured interval about zero. This proves all the stated quantifiers.

## Consequences for links

For the [unbounded families](frontier-links.md), the [integer and orthogonal comparison](frontier-transplant.md) supplies $`T`$. The stationary tag cusps in the [construction](frontier-many.md) have trivial peripheral image because their cores have constant page position and their meridians fill. Every lift of a tag cusp has degree one. The reflection theorem at any such marked cusp separates each type from **all** the other types, even allowing an arbitrary cusp permutation. At the same time the orthogonal conjugacy of the full scattering matrices holds for all the common perturbations. On the original hyperbolic spaces the lifted cusp degrees agree. The determinant and its poles with orders agree both in the lifted and in the area-one conventions.

For the [four-component pair](frontier-four-links.md), the sheet actions are on the seven points and seven lines of the Fano plane. Let $`N`$ have entries one at incidences and zero elsewhere, with rows for lines. Let $`J`$ be the all-ones matrix. Since $`N^\top N=2I+J`$ and both row and column sums are three, take

```math
 T=\frac{N-3J/7}{\sqrt2}+\frac J7 .
```

The cusp with peripheral image of order seven has a single lift and its channel is unchanged. For the other cusp the peripheral image has order four with orbit sizes $`1,2,4`$ on each side. In order of increasing size, the numbers of incident pairs in the nine blocks and the resulting channel matrix are

```math
 R=\begin{pmatrix}1&2&0\\2&0&4\\0&4&8\end{pmatrix},
 \qquad
 U_{ij}=\frac{R_{ij}-3d_i d_j/7}{\sqrt{2d_i d_j}}
               +\frac{\sqrt{d_i d_j}}7 .
```

This three-by-three block mixes the channels. In particular averaging the overlap over all 168 elements gives $`d/7`$ by transitivity, so only equal sizes could agree. At the [generator B](frontier-four-links.md) the three overlaps for points are $`(0,1/2,1)`$ and for lines $`(1,0,1/2)`$. Thus **every** one of those three reflection channels distinguishes the two systems after one generic experiment. The unsplit order-seven channel stays identical. The same three-channel argument applies to the [fillings](frontier-few-links.md) retaining that peripheral action and the full sheet group. The [finite verifier](../research/frontier/scattering.py) computes the blocks and all overlaps.

The [sixteen-cusp pair](frontier-scattering-forms.md#sixteen-cusps) uses the same point-line intertwiner. Its four base peripheral groups have cyclic images generated by the [four listed permutations](frontier-plykin.md#the-two-seven-sheeted-covers). Indeed the lifted multitwists on the regular cover fix every puncture and are the identity in its collar. Thus a clock loop there has trivial transport and the meridian supplies the indicated generator up to conjugacy. For each of these four permutations the [finite check](../research/frontier/scattering.py) compares the overlap vectors on all 168 elements for every point cycle with those for every dual cycle. The two sets of vectors are disjoint in all four cases. Hence **any of the sixteen marked cusps** distinguishes the two covers after one generic experiment, even if the opposing mark is chosen arbitrarily.

## Scope and precedents

[Sunada's method](https://doi.org/10.2307/1971195) and the [Artin formalism](https://doi.org/10.5802/jtnb.657) precede the linear equivalences here. Agreement for a cusp that stays single is closely related to [Garoufalidis and Reid, Section 2](https://arxiv.org/abs/1509.05309). Perturbations of scattering data using products of Eisenstein functions have a substantial literature, including [Petridis on hyperbolic surfaces](https://www.homepages.ucl.ac.uk/~ucahipe/variationpublished.pdf). We did not find the marked overlap criterion and simultaneous single-bump test in the sources checked. This is a bounded comparison, with no claim of historical priority.

The experiment needs a known common base, a calibrated input and access to a specified reflected mode. The test perturbation is one perturbation **on the base**, repeated upstairs on every lifted copy. It need not be a single localized change on the unknown total space. The statement concerns the scalar scattering matrices after controlled perturbation. It leaves open accidental permutation equalities of those scalar matrices at the unmodified hyperbolic metric. For a separate obstruction requiring no perturbation on the large families, see [the scattering of one-forms](frontier-scattering-forms.md).
