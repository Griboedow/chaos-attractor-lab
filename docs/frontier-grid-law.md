# Can equally spaced angle samples determine a continuous law?

[Observability](frontier-observability.md) · [Fields with nonzero curl](frontier-grid-curl.md) · [Rotating fields](frontier-noise-loops.md) · [Noise experiments](frontier-noise.md) · [Finite checks](../research/frontier/grid_law.py)

**Yes, at every fixed spacing in the free exterior model.** This statement concerns exact joint distributions of arbitrarily long words of samples. It gives neither an accuracy bound nor a rule to interpolate individual paths. The proof uses the free region outside a compact set, the dimension three and the particular singularity of the angle sensor.

## Statement

Consider two experiments, possibly with different coefficients and initial laws, of the form

```math
 dX_t=b(X_t)\,dt+\sigma\,dW_t,\qquad
 H_t=\cos\theta(X_t),\qquad \theta(x,y,z)=\arg(x+iy).
```

Here $`W`$ is standard three-dimensional Brownian motion, $`\sigma>0`$, $`b`$ is smooth with compact support in ordinary three-space and the initial law is compactly supported off the vertical axis and independent of $`W`$. Use the global observation with no stopping. The paths avoid the axis almost surely by the [planar Brownian argument](frontier-noise-rigidity.md#experiment-and-hypotheses).

**Theorem.** Fix any $`\Delta>0`$. If the sequences $`(H_{n\Delta})_{n\ge1}`$ have the same law, then the continuous processes $`(H_t)_{t\ge0}`$ have the same law. It even suffices to have the same law on a common tail of the grid. The converse follows by restriction.

Two refinements are useful. To identify all joint laws at $`n`$ times it suffices to compare joint laws at up to $`2n+1`$ grid times in **arbitrary positions**. And for a fixed pair of generators even an arbitrary measurable sensor has a version of this property outside finitely many arithmetic progressions of possible exceptional spacings, as shown below.

**Corollary.** For nonzero fields satisfying $`xb_y-yb_x>0`$ wherever $`b\ne0`$, the grid law determines the field and the noise strength up to the similarities of the [exterior excursion theorem](frontier-noise-loops.md#statement). In particular that theorem's seven-sheet pairs have different laws on **every** fixed grid. The [nonzero curl extension](frontier-grid-curl.md) permits changes of rotation direction at the price of an extra horizontal reflection. Some finite word distinguishes the seven-sheet laws for each choice of models, starting distributions, strengths and spacing. There is no uniform word length in this argument.

We prove the theorem by varying one gap between observations. At first a finite number of exponential modes might be lost between the samples. A local calculation at the sensor axis then shows that these errors cannot affect sufficiently high angular harmonics. Finally, two high harmonics at almost the same time encode a low one.

## 1. What can be lost when sampling a gap?

Normalize positions in each experiment by its own noise strength, preserving $`\theta`$. Relabel the normalized drifts $`b_j`$ and let $`P^j_t`$ be the semigroups, with generator $`\tfrac12\Delta_{\rm space}+b_j\cdot\nabla`$. Write

```math
 F(t)=\int u_1 P^1_t v_1-\int u_2 P^2_t v_2,\qquad t>0 ,
```

where $`u_j\in L^1`$, $`v_j\in L^\infty`$ may be complex. Integrals use Lebesgue measure, without conjugation. We use $`F`$ only when $`F(n\Delta)=0`$ for every positive integer $`n`$.

**Gap lemma.** Every such $`F`$ belongs to a single finite-dimensional space spanned by functions $`t^\ell e^{\lambda t}`$, $`\ell`$ a nonnegative integer. The space depends only on the two generators and the spacing. In particular **all** its elements are analytic at zero.

### A localized resolvent estimate

For one field choose a ball $`B`$ containing its support strictly inside and write $`D`$ for the diameter of $`B`$. For complex $`s`$ off the nonpositive real axis use $`\zeta=\sqrt{2s}`$ with $`\alpha=\Re\zeta>0`$. The free resolvent $`R_0(s)`$ has kernel

```math
 \frac{e^{-\zeta|x-y|}}{2\pi|x-y|}.
```

This follows by the radial equation and the flux at the origin. Put $`K(\zeta)=b\cdot\nabla R_0(s)`$ on $`L^2(B)`$, extending inputs by zero for convolution. It is an entire compact operator family in $`\zeta`$. Indeed the kernel with both variables in $`B`$ is locally uniformly bounded by a constant times $`|x-y|^{-2}`$. Removing a ball of radius $`\epsilon`$ about the diagonal costs $`O(\epsilon)`$ in operator norm by the two integral bounds of Schur's test, and the truncated kernels are holomorphic Hilbert–Schmidt families.

We claim $`(I-K(\zeta))^{-1}`$ exists and is uniformly bounded for all sufficiently large $`|\zeta|`$ in the closed right half-plane. Here it matters that the first-order term has compact support. The argument follows.

Let $`S(t)`$ be the Fourier multiplier $`\sin(t|\xi|)/|\xi|`$. By [Kirchhoff's formula](https://websites.umich.edu/itobasco/courses/NYU/PDE1.pdf#page=40) its convolution kernel in dimension three is $`\delta(t-|x|)/(4\pi|x|)`$ for $`t>0`$, also seen by taking the Fourier transform on a sphere. On $`B`$ we therefore have

```math
 K(\zeta)=2\int_0^\infty e^{-\zeta t} b\cdot\nabla S(t)\,dt .
```

All factors are restricted back to $`B`$. The integrand vanishes for $`t>D`$ by the kernel support. The identity follows first on smooth tests and then by density, or by Laplace transformation for $`\alpha>0`$ and continuation. Since $`\|\nabla S(t)\|_{2\to2}\le1`$, the norm of the integrand including the factor two is at most $`C e^{-\alpha t}`$, where $`C=2\|b\|_\infty`$. In particular $`\|K\|\le CD`$ and large $`\alpha`$ already gives the claim.

For bounded $`\alpha\ge0`$ take the $`N`$th power, using one integration time per factor. The integrals are strong integrals of bounded operators over finite boxes. Split by a smooth cutoff of the total travel time, taking values in $`[0,1]`$, equal to one up to $`D+1`$ and zero from $`D+2`$ on. The part selected by the cutoff has norm bounded by the simplex estimate

```math
 \frac{C^N(D+2)^N}{N!}.
```

Choose $`N\ge2`$ making this less than $`1/4`$. In the remaining part remove the terms with any $`t_j`$ close to zero using smooth factors zero up to $`\epsilon`$ and one above $`2\epsilon`$. This changes the operator norm by at most $`2N\epsilon C^N D^{N-1}`$ by the same norm bound. Fix $`\epsilon`$ making it less than $`1/4`$.

The last integral tends to zero as $`|\zeta|\to\infty`$. To see this, write out its kernel for endpoints $`x_0,x_N\in B`$ and integrate in the time variables using Kirchhoff's formula. A spatial derivative of the wave kernel differentiates the radial factor or differentiates the time delta once. After evaluating the deltas the kernel is a finite sum of integrals over $`x_1,\ldots,x_{N-1}`$ with integrands

```math
 \zeta^q A(x_0,\ldots,x_N)e^{-\zeta L},\qquad
 0\le q\le N,\qquad
 L=\sum_{j=1}^N |x_j-x_{j-1}|.
```

The amplitudes are smooth with bounded derivatives, have compact support in the intermediate variables from the factors $`b(x_j)`$, and vanish unless all lengths are at least $`\epsilon`$ and $`L\ge D+1`$. One may insert smooth time cutoffs equal to one on $`[0,D+1]`$ in each individual time integral. The kernel calculation also follows by testing the product of the time deltas and their derivatives against the smooth cutoff function of all times. For example, expand that function on a larger time box in its Fourier series with smooth individual cutoffs away from zero. For separated tests the calculation is a product of the single-time integral identities. Convergence with all derivatives gives the general identity.

The gradient of $`L`$ in the intermediate variables cannot vanish on this support. Vanishing would force consecutive unit directions to agree at every vertex, giving $`L=|x_0-x_N|\le D`$. By compactness the gradient is uniformly bounded away from zero. Integrate by parts $`N+1`$ times using

```math
 \frac{-\nabla L\cdot\nabla}{\zeta|\nabla L|^2}e^{-\zeta L}=e^{-\zeta L}.
```

Since the exponential has modulus at most one, the kernel is uniformly $`O(1/|\zeta|)`$. Thus $`\|K^N\|\le3/4`$ for large $`|\zeta|`$. Summing the powers through $`N-1`$ and inverting $`I-K^N`$ proves the claim.

### The possible poles

By the [analytic Fredholm theorem, Nonnenmacher, Theorem 5.1.6](https://www.imo.universite-paris-saclay.fr/~stephane.nonnenmacher/enseign/Spectral%20Theory%202022%20chap1-6.pdf#page=66), $`(I-K(\zeta))^{-1}`$ is meromorphic on the entire plane. The preceding estimate leaves only finitely many poles in the closed right half-plane.

For $`s`$ in the slit plane the perturbed resolvent acts on bounded inputs by

```math
 R(s)v=R_0(s)v+
 R_0(s)\left[(I-K(\zeta))^{-1}(b\cdot\nabla R_0(s)v)\right],
```

where the bracket is extended by zero from $`B`$. For sufficiently large real $`s`$ this is the Laplace transform of $`P_t v`$. For instance take the Laplace transform of the [heat expansion](frontier-noise.md#can-exact-agreement-recur-at-other-strengths). Each differentiated heat factor has operator norm on bounded functions bounded by a constant times $`t^{-1/2}`$, giving an absolutely summable resolvent series at large $`s`$. The displayed formula continues it meromorphically.

Here are bounds making the continuation useful for sampling. For large $`|s|`$ in each closed sector $`|\arg s|\le\pi-\eta`$, $`\eta>0`$, one has $`\alpha\ge c_\eta\sqrt{|s|}`$. Throughout the slit plane the explicit kernel gives, for a constant $`C_B`$,

```math
 \begin{aligned}
 \|R_0(s)\|_{\infty\to\infty}&\le2\alpha^{-2},\\
 \|\nabla R_0(s)\|_{\infty\to\infty}
     &\le2(\alpha^{-1}+|\zeta|\alpha^{-2}),\\
 \|R_0(s)\|_{L^2(B)\to L^\infty}&\le C_B .
 \end{aligned}
```

The last estimate uses local square integrability of the kernel singularity. For the sector estimate of $`R(s)`$ the last bound can be sharpened to $`O(\alpha^{-1/2})`$ by including exponential decay, but we need $`O(1/|s|)`$ for the whole resolvent. In that sector use instead the geometric series on bounded functions since $`\|b\cdot\nabla R_0(s)\|_{\infty\to\infty}=O(|s|^{-1/2})`$. Both inverses agree on bounded data on $`B`$ by uniqueness there. This gives $`\|R(s)\|_{\infty\to\infty}=O(1/|s|)`$ in the sector. Away from the cut by any fixed distance $`c>0`$, one still has $`\alpha\ge c'/\sqrt{|s|}`$ for large $`|s|`$. Thus the displayed formula with the uniform localized inverse gives a polynomial bound there.

Set

```math
 H(s)=-\frac{d}{ds}
 \left(\int u_1 R_1(s)v_1-\int u_2 R_2(s)v_2\right).
```

On a sufficiently far right half-plane this equals the Laplace transform of $`tF(t)`$ by analyticity. In the slit plane it has only finitely many possible poles, with orders bounded independently of the tests, and all residues zero since it is a derivative. By Cauchy's estimate, $`H(s)=O(|s|^{-2})`$ at infinity in every closed sector above, using a slightly larger sector for the bound on $`R`$. At fixed positive distance from the slit it has at most polynomial growth at infinity, using disks of fixed smaller radius.

### Removing the cut by the lattice of samples

Put $`\tau=2\pi/\Delta`$. For sufficiently large $`\Re s`$,

```math
 \sum_{n\in\mathbb Z} H(s+in\tau)=0 .
```

Indeed periodize $`tF(t)e^{-st}`$ with period $`\Delta`$, setting the original function to zero for $`t\le0`$. This is continuous by boundedness of $`F`$ and its continuity at positive times. Its Fourier coefficients are $`H(s+in\tau)/\Delta`$, absolutely summable by the sector bound. The value at zero is zero by hypothesis, giving the identity.

The sum continues meromorphically to the plane cut along the horizontal rays $`(-\infty,0]+in\tau`$. Tails converge locally uniformly by the same sector bound. This domain is connected through its right half-plane. Thus the sum still vanishes. In the strip $`|\Im s|\lt \tau/2`$ the formula

```math
 H(s)=-\sum_{n\ne0}H(s+in\tau)
```

continues $`H`$ across the original cut, including its endpoint. The only possible poles introduced there are shifts of the finite list of poles off the cut. Only finitely many shifts reach this strip. These poles again have zero residues and uniformly bounded orders.

The continuation has at most polynomial growth at infinity. Outside $`|\Im s|\le\tau/3`$ this is already known. Inside, use the shifted sum, where the $`O(1+|s|)`$ terms with $`|n|\tau\le 3(1+|s|)`$ satisfy polynomial bounds since their imaginary parts are separated from zero. The remaining terms are bounded in sum by the sector estimate. Subtract the principal parts of $`H`$. The remainder is entire of polynomial growth, hence a polynomial, and vanishes at positive real infinity, hence is zero. Inverting the Laplace transform of each term gives $`tF(t)`$ as a finite sum of multiples of $`t^{j-1}e^{\lambda t}`$ with $`j\ge2`$. Here we use uniqueness of the Laplace transform, or Fourier uniqueness on a vertical line sufficiently far to the right. Dividing by $`t`$ proves the gap lemma.

## 2. Which angular harmonics can carry the error?

Now take $`u_j(x)=U_j(x) f(\theta(x))`$ and $`v_j(x)=V_j(x)g(\theta(x))`$, where $`U_j`$ are Schwartz functions on three-space and $`V_j`$ are smooth with every derivative bounded, including order zero. The same two tests $`f,g`$ are used for each model, and may be any continuous **even** functions on the circle. These are precisely the functions of the observed cosine. Suppose for this fixed choice of $`U_j,V_j`$ that $`F(n\Delta)=0`$ as above for all choices of the two tests.

**Angular lemma.** There is an integer $`M`$, depending only on the two generators and $`\Delta`$, such that $`F(t)=0`$ at every $`t>0`$ if either test is $`\cos(m\theta)`$ with $`m>M`$.

### Regularity and finite time dependence

Use the transition density for the normalized model, written as

```math
 p_t(x,y)=(2\pi t)^{-3/2} e^{-|y-x|^2/(2t)} A(\sqrt t,x,y-x).
```

By the [Brownian bridge representation](frontier-noise-loops.md#transition-densities-and-the-rapid-limit), $`A(h,x,d)`$ is the expectation of the exponential of

```math
 \int_0^1 b(\xi_s)\cdot d\,ds
 +h\int_0^1 b(\xi_s)\cdot dB_s
 -\frac{h^2}2\int_0^1 |b(\xi_s)|^2\,ds,\qquad
 \xi_s=x+sd+hB_s ,
```

where $`B_s`$ is a standard three-dimensional Brownian bridge. The formula extends smoothly in $`h`$ through zero. On bounded $`h`$ intervals each derivative of $`A`$ in its three arguments is bounded by $`C(1+|d|)^q e^{C|d|}`$ for constants depending on the derivative and interval, uniformly in $`x`$. For detail, differentiate the exponent first in each finite moment norm. The ordinary integrals use bounded derivatives of $`b`$ and Gaussian moments. For the stochastic part use $`dB_s=dW_s-B_s\,ds/(1-s)`$. The martingale moment inequalities apply to derivatives of the integrand bounded by polynomials in $`|B_s|`$. For the ordinary singular term use that $`\||B_s|^{k+1}\|_{L^p}/(1-s)`$ is integrable for every $`k\ge0`$ and finite $`p\ge1`$. The same bounds give convergence of difference quotients by dominated convergence. The exponential has all finite moment bounds of the indicated form by the bridge estimate, also uniformly along each bounded parameter segment with bounded $`d`$. Hölder's inequality and the integral mean-value formula now justify every differentiation of the expectation. In particular at fixed $`t>0`$ all spatial derivatives of the density satisfy Gaussian bounds in $`y-x`$.

Write $`Q_t(\theta,\phi)`$ for the angular kernel of the difference $`F(t)`$ with respect to the two angular Lebesgue measures. In each model integrate $`U(x)p_t(x,y)V(y)`$ over both radii and both heights with the two cylindrical Jacobians, then average the resulting kernel over each sign of each angle independently. Take the difference of the two averages. These kernels are smooth in both angles for every $`t>0`$ by the bounds just proved and the decay of $`U`$. They are separately even.

By the gap lemma $`Q_t`$ itself is an exponential polynomial in $`t`$ with smooth coefficients. To justify this, choose a basis for the common finite-dimensional space from that lemma. Evaluation at finitely many positive times gives an invertible matrix for suitable choices of the times by linear independence. Interpolate the smooth kernels from those times in that basis. Against every even product test the interpolation agrees with the actual kernel at every positive time by the lemma. These tests determine a separately even continuous kernel, proving the assertion. Consequently **every time Taylor coefficient at zero is smooth in both angles**, even though the individual transition densities might be singular there.

### Short times at distinct observed angles

We show that the coefficient of $`t^m`$ at zero is a trigonometric polynomial of degree bounded only in terms of $`m`$. It suffices to calculate on $`\cos\theta\ne\cos\phi`$, a dense open set. First take one model, before averaging signs. Write $`e_\theta=(\cos\theta,\sin\theta)`$, $`h=\sqrt t`$. Make the substitutions

```math
 x=(ha e_\theta,z),\qquad y=(hb e_\phi,z+hw),\qquad
 a,b>0,\quad z,w\in\mathbb R .
```

Here the scalar $`b`$ in the radial integral is unrelated to the drift. With $`c=\cos(\theta-\phi)`$, the resulting integral is

```math
 \frac{t}{(2\pi)^{3/2}}\int
 ab\,e^{-(a^2+b^2-2abc+w^2)/2}
 U(x)V(y)A(h,x,y-x)\,da\,db\,dz\,dw .
```

For the fixed distinct angles the radial quadratic expression is at least $`(1-\max(c,0))(a^2+b^2)`$. Thus this integral after removing the factor $`t`$ has an expansion to every finite order in $`h`$ by ordinary Taylor expansion under the integral. Indeed the preceding bounds allow a polynomial in $`a,b,|w|`$ times $`e^{C(a+b+|w|)}`$ and arbitrary inverse polynomial decay in $`z`$ from $`U`$, against the displayed Gaussian. This argument also applies after either sign change.

The constant term in $`t`$ is zero here. For $`m\ge1`$ the coefficient of $`t^m`$ only uses terms of order $`2m-2`$ in $`h`$ inside the integral. The factor $`A`$ at fixed $`x,d`$ is even in $`h`$ by replacing the bridge by its negative. Odd powers of $`w`$ integrate to zero. Each remaining term is therefore a trigonometric polynomial in the two angles multiplied by

```math
 J_{ij}(c)=
 \int_0^\infty\!\!\int_0^\infty
 a^{i+1}b^{j+1}e^{-(a^2+b^2-2abc)/2}\,da\,db ,
```

where $`i+j\le2m-2`$ is even. The polynomial has separate degrees at most $`i,j`$ since all radial powers beyond the Jacobians arise through horizontal displacement vectors. The integrals in $`z,w`$ only affect its coefficients. It is legitimate to read this as the coefficient of the analytic **difference** kernel since finite Taylor coefficients in $`h`$ are unique.

### Why smoothness cuts the Fourier series off

For $`|c|\lt 1`$ consider the basic quadrant integral with $`A_0,B_0`$ near one,

```math
 \int_0^\infty\!\!\int_0^\infty
 e^{-(A_0a^2+B_0b^2-2abc)/2}\,da\,db
 =\frac{\arccos(-c/\sqrt{A_0B_0})}{\sqrt{A_0 B_0-c^2}} .
```

For example rescale to unit diagonal, use polar coordinates and integrate in the tangent of the polar angle, giving the integral of $`1/(1+u^2-2uc/\sqrt{A_0B_0})`$ over $`u>0`$ with the rescaling factor. Derivatives in $`A_0,B_0`$ insert even powers of the radii. One additional derivative in $`c`$ inserts $`ab`$. This covers all the required $`J_{ij}`$ since $`i,j`$ have the same parity. At $`A_0=B_0=1`$ each is of the form

```math
 R(c)+S(c)\frac{\arccos(-c)}{\sqrt{1-c^2}},
```

where $`R,S`$ are rational with denominators powers of $`1-c^2`$. This also follows inductively since the derivative of the inverse cosine contributes a second inverse square root.

After averaging signs and taking the difference, there are two groups of terms, for $`\delta=\theta-\phi`$ and $`\delta=\theta+\phi`$. Fix a generic $`\phi`$ with $`2\phi`$ not a multiple of $`\pi`$. Near $`\delta=0`$ for one group, the other is analytic. In the first group the inverse cosine factor takes the form

```math
 \frac{\arccos(-\cos\delta)}{|\sin\delta|}
 =\frac{\pi\,\mathrm{sgn}(\delta)-\delta}{\sin\delta},
 \qquad 0\lt |\delta|\lt \pi .
```

The expressions from the two sides are meromorphic germs in $`\delta`$. Smoothness of the full Taylor coefficient forces both germs to be regular and to have the same Taylor series, hence to be identical. Their difference is the combined rational prefactor of this inverse cosine factor times $`2\pi/\sin\delta`$. Thus that prefactor vanishes identically as a rational function of $`e^{i\theta}`$. Repeat with the other group.

Only a rational function of $`e^{i\theta}`$ remains, with possible poles away from zero and infinity exclusively where one of the two sines vanishes, all on the unit circle. Each is removable by smoothness. Thus this function is a Laurent polynomial. Its degree in both directions is bounded in terms of $`m`$ alone, because only finitely many trigonometric monomials and rational expressions at that order were used. This conclusion extends to all $`\phi`$ by continuity of Fourier coefficients. Interchanging the angles gives the corresponding bound in the second variable.

In fact the separate degree at order $`m\ge1`$ is at most $`2m-2`$. Write $`I_{pq}`$ for the basic quadrant integral with unit diagonal and an inserted factor $`a^pb^q`$. Differentiation in $`c`$ and diagonal rescaling give

```math
 I_{p+1,q+1}=I'_{pq},\qquad
 I_{p+2,q}=(p+1)I_{pq}+c I'_{pq}
```

and the corresponding second formula in $`q`$. Starting at $`I_{00}`$, both rational coefficients have denominator $`(1-c^2)^{(p+q)/2}`$ and numerator degree at most $`p+q`$ for even total degree, by induction in these formulas. The [symbolic check](../research/frontier/grid_law.py) compares recurrence paths through degree 24. Thus, after cancellation of the inverse cosine terms, the remaining rational factors in $`c`$ are bounded at complex infinity. With the other angle fixed, $`c`$ tends to complex infinity as $`e^{i\theta}`$ tends to zero or infinity. The Laurent polynomial therefore grows no faster at either end than the original angular factors of degrees at most $`2m-2`$.

Finally take finitely many Taylor coefficients at zero determining any function of time in the gap lemma's space. Such a finite list exists by analyticity and finite dimension, since the intersection of all the decreasing subspaces of functions vanishing through increasing orders is zero. Let $`M`$ bound the angular degrees for this list. Testing either angle against $`\cos(m\theta)`$ of higher order makes every one of those coefficients vanish by orthogonality. This proves the angular lemma.

## 3. Recovering all products of readings

Choose a positive grid point $`T`$ in the common tail. Consider product tests at a finite ordered list of times, the first fixed at $`T`$. Initially all successive gaps are positive integral multiples of $`\Delta`$, and all factors are arbitrary continuous even functions of the corresponding angles.

Open up the gaps **from left to right**. After opening the first $`j`$ gaps we have equality of expectations for arbitrary positive lengths of those gaps provided the first $`j`$ factors are high harmonics $`\cos(m\theta)`$, $`m>M`$. All subsequent factors remain unrestricted. Indeed at the next gap both its endpoints are still unrestricted. Keep all other gaps and all other tests fixed. The difference of the expectations as a function of this gap has the form in the angular lemma by the Markov property. The entrance density before the left endpoint's multiplier is Schwartz by the positive initial time, the compact initial law and the positive-time Gaussian derivative bounds. Each earlier bounded multiplier followed by a positive-time transition preserves this property, by differentiation of the kernel at the target. The future factor after the right endpoint's multiplier is smooth with bounded derivatives by the analogous argument at the source, or is simply one if we have reached the last observation. The induction hypothesis supplies equality on the lattice for all tests at the two endpoints. The angular lemma now opens this gap by requiring a high harmonic at its left endpoint only.

In particular all products of high harmonics at arbitrary times starting at $`T`$ agree. For $`k\ge0`$ and $`m>M`$ use

```math
 \cos(k\theta)=2\cos(m\theta)\cos((m+k)\theta)
                  -\cos((2m+k)\theta).
```

On the right use two times separated by an arbitrarily small positive gap for the two factors in the product. This can be done simultaneously for any finite list of times, preserving their order. Take the limit by continuity of paths and bounded convergence. Thus products of **all** cosine harmonics agree. Using $`k=0`$ allows the first time $`T`$ to serve as a dummy measurement. Cosine harmonics span polynomials in the observed cosine, so compactness of the observed range gives equality of all finite-dimensional laws after $`T`$.

For any fixed subsequent positive gaps, expectations of products of bounded continuous observation functions are [real analytic in the first positive observation time](frontier-noise.md#can-exact-agreement-recur-at-other-strengths). They therefore agree for all positive first times, with zero included by continuity. Continuous paths now give equality of the process laws. This completes the proof.

**Counting the observations.** To obtain a product of $`n`$ harmonic tests at arbitrary times strictly after $`T`$, take the dummy measurement at $`T`$ and leave the last test unrestricted. In the induction only the dummy and the first $`n-1`$ tests need conversion to high harmonics. Each of these $`n`$ slots needs at most two measurements by the displayed identity. Hence at most $`2n+1`$ grid positions suffice. The analytic continuation of the first observation time uses only these $`n`$-point laws. This counting argument concerns the number of specified positions, with arbitrarily long gaps allowed.

## 4. A spacing theorem for arbitrary sensors

Keep the same two generators. Let $`E`$ be the union of the finite lists of possible poles of the two resolvents **off** the nonpositive real axis in the gap lemma. Include the frequency zero in the list of their imaginary parts,

```math
 \mathcal I=\{0\}\cup\{\Im\lambda:\lambda\in E\}.
```

Exclude the following finite union of progressions of spacings,

```math
 \left\{\frac{2\pi k}{|a-b|}:
 a,b\in\mathcal I,\ a\ne b,\ k=1,2,\ldots\right\}.
```

For every other spacing, the gap lemma already forces $`F`$ to vanish identically. Indeed there can be no pole introduced on the cut, since a shift reaching the real axis would require an excluded spacing. Moreover the numbers $`e^{\lambda\Delta}`$ for distinct $`\lambda\in E`$ are distinct. The sequences $`n^\ell e^{\lambda n\Delta}`$ are then linearly independent over any finite list of distinct pairs $`(\lambda,\ell)`$. To isolate one base $`z=e^{\lambda\Delta}`$ apply to the sum a product of powers of the forward shift minus each other base, large enough to kill the corresponding polynomials. On polynomials times $`z^n`$ those factors preserve degree and nonzero leading coefficient. A polynomial zero at all positive integers is zero, proving independence.

Consequently, for **any real Borel sensors** in the two models, equality of all $`n`$-position joint laws on a common grid tail implies equality of their $`n`$-point laws at arbitrary strictly positive times, for these spacings. Indeed wait until a grid point in the tail so the starting laws have densities. Vary the gap from that point to the first actual measurement, then each subsequent gap. Each time the left input is integrable and the right input bounded for bounded observation tests. No angular calculation or extra measurements are needed. As before use analyticity in the first measurement time to extend to all strictly positive times. Continuity of the sensors at almost every initial point suffices to include time zero. The excluded progressions describe possible exceptions, without asserting that any occurs.

## What this result does and does not address

The proof uses the full joint grid law. Agreement of one-time histograms or even a selected set of correlations is a weaker condition. The cutoff $`M`$ in the proof is a tool for comparing two models. We supply no estimate on how accurately those moments can be inferred from data. A [single path can still leave uncertainty](frontier-noise.md#what-one-infinite-record-can-and-cannot-decide).

Compact support is consequential. For example compare two global rigid horizontal rotations at rates $`\omega`$ and $`\omega+2\pi/\Delta`$ with identical isotropic Brownian noise. Rotating the first noisy path at the additional rate gives a path of the second law, by invariance of Brownian noise under deterministic orthogonal rotations of its increments. Every sampled state is unchanged. For a common nonzero horizontal start on the positive first axis and positive distinct rates, the intermediate angle laws differ, for example by taking times when the expected cosines differ. Indeed the horizontal position is Gaussian around the rotating point and the expected unit direction is a positive multiple of its mean direction by symmetry and pairing opposite radial directions. The added rotation in this example extends out to infinity.

Related work includes [Gobet, Hoffmann and Reiß on low-frequency estimation of scalar diffusions](https://arxiv.org/abs/math/0503680) and [sampling criteria for deterministic nonlinear systems](https://ieeexplore.ieee.org/document/10549777/). Here the observed scalar need not itself be Markov and the unknown three-dimensional drift need not be reversible. The argument concerns identifiability from laws in the indicated model. No priority claim is made.
