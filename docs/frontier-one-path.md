# One angular trajectory identifies a confined three-dimensional drift

[Observability](frontier-observability.md) · [Unconfined experiment](frontier-noise.md) · [Rapid loops](frontier-noise-loops.md) · [Symbolic checks](../research/frontier/one_path.py)

Observe only the cosine of the azimuth of a particle in a harmonic trap. A single infinite recording almost surely identifies the entire smooth perturbation of the trap, up to scale and two reflections, provided the perturbation is compactly supported and **its horizontal curl is nonzero somewhere**. No common direction of rotation is required. The trap strength itself is identifiable. The result holds however weak the positive confinement and the isotropic Brownian forcing.

The proof uses the order of the observations in time. Recurrence gives the stationary recording law. Fast horizontal excursions reveal functions of the unobserved height. Waiting outside the perturbation lets us compare those functions in a common height coordinate and separate the two hidden horizontal signs.

## Model and theorem

Let $`P=(x,y,z)`$ move in ordinary space according to

```math
 dP_t=(-\kappa P_t+b(P_t))\,dt+\sigma\,dB_t,
 \qquad H_t=\frac{x_t}{\sqrt{x_t^2+y_t^2}} .
```

Here $`B`$ is standard three-dimensional Brownian motion, $`\kappa,\sigma>0`$ are unknown, $`b`$ is a smooth compactly supported vector field and the initial law is independent of the noise and gives no mass to the vertical axis. The clock is calibrated and the trap is centered at the origin. Put

```math
 C_b=\partial_x b_y-\partial_y b_x .
```

**Theorem.** Each model has a unique stationary probability. If $`C_b\not\equiv0`$ in at least one of two models, their stationary angular process laws coincide if and only if

```math
 \begin{aligned}
 \kappa_2&=\kappa_1,\qquad \sigma_2=a\sigma_1,\qquad b_2(Fp)=F b_1(p),\\
 F(x,y,z)&=(ax,\epsilon ay,\eta az),\qquad a>0,\quad\epsilon,\eta\in\{-1,1\}.
 \end{aligned}
```

It follows that there is a single measurable rule recovering the model modulo these symmetries almost surely from $`(H_t)_{t\ge0}`$ for every model with $`C_b\not\equiv0`$, from any allowed start. Knowledge at all nonnegative rational times suffices. Distinct equivalence classes in this family give mutually singular infinite recording laws. When started at stationarity their laws are mutually absolutely continuous on every bounded interval.

For the converse direction in the displayed equivalence simply apply $`F`$ to the entire stationary diffusion. The reflection signs preserve the sensor and transform the driving Brownian motion by an orthogonal map. Independent choices of initial law need not yield identical nonstationary records within a class.

Equality of exact recording laws on **any initial interval of positive length** already forces the same conclusion for compactly supported starts or stationary starts, including comparisons between these cases. There is no claim of identifying a field from a single finite path. There is also no uniform accuracy claim over arbitrarily weak traps. We give [a lower bound on observation time](#the-cost-of-weak-confinement) and [a failure of uniqueness at zero curl](#a-zero-curl-counterexample).

## From one record to a stationary law

Divide space by $`\sigma`$. Write $`U=(X,Y,Z)=P/\sigma`$, $`\beta(u)=b(\sigma u)/\sigma`$ and $`M=\sup|\beta|`$. The noise strength is now one. Existence and uniqueness follow from global Lipschitz bounds. With the same start the path law on each finite interval is equivalent to that of the unperturbed Ornstein–Uhlenbeck process by [Girsanov's theorem](https://math.stanford.edu/~ryzhik/STANFORD/STANF227-11/notes227-09.pdf), since the correction is bounded. The unperturbed process is a scaled time change of Brownian motion, so [the axis is missed](frontier-noise-rigidity.md#experiment-and-hypotheses). At every positive time the state law is equivalent to Lebesgue measure.

Write $`G_t`$ for the centered Gaussian stochastic convolution in the following formula. It has covariance $`(1-e^{-2\kappa t})I/(2\kappa)`$.

```math
 U_t=e^{-\kappa t}U_0+G_t+
        \int_0^t e^{-\kappa(t-s)}\beta(U_s)\,ds .
```

The integral is bounded by $`M/\kappa`$. From a fixed start the time-averaged laws are tight. Any weak subsequential limit as the averaging duration tends to infinity is stationary by the Feller property and shifting the averaging interval by a fixed time. Two distinct invariant probabilities would give a signed invariant difference whose positive and negative parts become overlapping measures after one time unit. This strictly decreases its total variation, a contradiction. Denote the stationary probability by $`\pi`$.

The stationary path law is ergodic under the unit shift. For a shift-invariant event its conditional probability given the path up to integer time $`n`$ is $`f(U_n)`$ by the Markov property. This bounded martingale has constant second moment by stationarity and hence is constant in time. Equivalence of each one-step kernel to Lebesgue measure makes $`f`$ constant almost everywhere. Martingale convergence gives probability zero or one.

By the [Birkhoff theorem](https://www.stat.umn.edu/geyer/8112/notes/stationary.pdf#page=1), average each monomial in readings at finitely many rational offsets over integer translates of those offsets. Simultaneously for this countable list the limits are the corresponding stationary moments. This remains true from every allowed start since the state at time one has law equivalent to $`\pi`$ and dropping the first term does not affect a limit. Polynomial approximation on compact cubes and path continuity give the entire stationary angular law. Finite-interval equivalence in the stationary comparison follows by equivalence of the initial state laws and localization of Girsanov on balls after normalization. The normalized diffusions are nonexplosive.

## Analyticity in time

For any finite product of bounded Borel state observations its expectation is jointly real analytic in the strictly positive successive time gaps, including the first gap, whenever the normalized initial law $`\mu`$ satisfies

```math
 \int e^{\kappa|u|^2/2}\,d\mu(u)\lt \infty .
```

This includes stationary laws. Indeed for any $`r>M/\kappa`$, the stationary tail of $`|U|`$ is bounded by the Gaussian tail of $`|G_\infty|`$ at $`r-M/\kappa`$, by the convolution formula and convergence in law of $`e^{-\kappa t}U_0+G_t`$. In fact all exponents below $`\kappa`$ are integrable.

Here are details since analyticity of the spatial drift is unnecessary. Write $`\Gamma`$ for the centered Gaussian with covariance $`I/(2\kappa)`$ and $`Q_t`$ for the unperturbed semigroup, in the dimension at hand. Its kernel relative to $`\Gamma`$ is the product over coordinates of the one-dimensional Mehler kernels

```math
 K_t(x,y)=(1-r_t^2)^{-1/2}
 \exp\left(\kappa\,\frac{2r_txy-r_t^2(x^2+y^2)}{1-r_t^2}\right),
 \qquad r_t=e^{-\kappa t}.
```

The normalized Hermite polynomials form an orthonormal basis, and total degree $`n`$ has eigenvalue $`r_t^n`$. Indeed expand $`\exp(v\cdot u-|v|^2/(4\kappa))`$ in $`v`$. Gaussian integration gives orthogonality and the semigroup replaces $`v`$ by $`r_tv`$. Orthogonality to all polynomials would give a vanishing entire Gaussian-weighted Laplace transform and hence zero by Fourier uniqueness. See also [Lunardi, Metafune and Pallara](https://cvgmt.sns.it/media/doc/paper/4686/OU_1preprint.pdf).

On $`L^2(\Gamma)`$ the spectral series gives a holomorphic contraction $`Q_z`$ for $`\mathrm{Re}\,z>0`$. Gaussian integration by parts on polynomials gives

```math
 \|\nabla Q_z\|_{2\to2}^2\le
 \sup_{n\ge1}2\kappa n e^{-2\kappa n\,\mathrm{Re}\,z}
 \le (e\,\mathrm{Re}\,z)^{-1}.
```

The spatial gradient is holomorphic in time there too by the same tail bound. For the perturbed semigroup $`S_t`$ Cauchy–Schwarz on the Girsanov exponential gives

```math
 |S_tf(u)|^2\le e^{M^2t}Q_t(|f|^2)(u) .
```

Hence $`\|S_t\|_{2\to2}\le e^{M^2t/2}`$. For any fixed $`a>0`$, $`\mu S_a`$ has an $`L^2(\Gamma)`$ density by the same bound, since the supremum of the product kernel over terminal points is $`(1-r_a^2)^{-3/2}e^{\kappa|u|^2}`$.

Put $`V=\beta\cdot\nabla`$. Itô's formula on $`Q_{t-s}f(U_s)`$ gives

```math
 S_t=Q_t+\int_0^t S_s V Q_{t-s}\,ds ,
```

first on polynomials using finite moments from each fixed start, then on $`L^2`$ by the integrable derivative bound. Iterate. The order $`n`$ term integrates $`Q_{s_0}VQ_{s_1}\cdots VQ_{s_n}`$ over positive gaps summing to $`t`$. After scaling the simplex by complex $`t`$ with positive real part, its norm is bounded by

```math
 \frac{(M |t|\sqrt{\pi/(e\,\mathrm{Re}\,t)})^n}{\Gamma_{\rm E}(1+n/2)}
```

by the Dirichlet integral, with $`\Gamma_{\rm E}`$ the gamma function. On the real axis the remainder with first factor $`S_{s_0}`$ satisfies the same bound times $`e^{M^2t/2}`$, tending to zero. This proves holomorphy by locally uniform convergence. Around any positive first gap, first advance a fixed smaller time $`a`$ to obtain the initial density in $`L^2`$. Bounded observation multipliers and the remaining semigroup factors now give the claimed joint analyticity. If the first reading is at time zero instead, absorb its bounded multiplier in the initial measure.

Equality of recording laws on an initial interval therefore extends by the real analytic identity theorem to every positive time list, hence to infinite records. The preceding argument then gives equality of stationary recording laws.

## What can be seen outside the perturbation

Compare models with equal stationary angular laws. The [quadratic variation calculation](frontier-noise.md#an-angular-sensor-becomes-a-radial-measurement) gives the law of the pair $`(X,|Y|)`$. Indeed

```math
 \frac{d[H]_t}{dt}=\frac{1-H_t^2}{X_t^2+Y_t^2}.
```

At each fixed positive time $`Y_t\ne0`$ almost surely. The derivative recovers radius at all positive rational times simultaneously, and continuity supplies the remaining times. The stationary one-dimensional tail determines the unknown strength of the trap in physical time,

```math
 \kappa=\lim_{a\to\infty}\frac{-\log\mathbb P_\pi(X>a)}{a^2} .
```

The convolution formula bounds this tail between those of the first component of $`G_\infty`$ at $`a+M/\kappa`$ and $`a-M/\kappa`$. Hence both models have the same $`\kappa`$. All unperturbed kernels from now on are common to them.

Choose a folded horizontal point $`o=(R,d)`$ with $`d>0`$ and $`R`$ large enough that both perturbations vanish on $`X>R-1`$. At visits to $`o`$ the hidden variables are the sign $`s=\pm1`$ of $`Y`$ and the height $`Z`$. We use conditional horizontal densities at specified endpoints, their linear combinations and limits. These are calculations on the law. No intervention on the particle is required.

### Density bounds and rapid segments

The transformation

```math
 \tau=\frac{e^{2\kappa t}-1}{2\kappa},\qquad V_\tau=e^{\kappa t}U_t
```

gives unit Brownian forcing and time-dependent bounded drift $`e^{-\kappa t}\beta(e^{-\kappa t}V_\tau)`$. In particular the transition density divided by the unperturbed density is a Brownian bridge expectation. With displacement $`D=e^{\kappa t}v-u`$, bridge $`W`$ of duration one, and $`A_j`$ the transformed drift evaluated at time $`j\tau`$ and position $`u+jD+\sqrt{\tau}W_j`$, the ratio is

```math
 \mathbb E\exp\left(
 \int_0^1 A_j\cdot D\,dj+\sqrt{\tau}\int_0^1 A_j\cdot dW_j
 -\frac{\tau}{2}\int_0^1|A_j|^2\,dj\right).
```

The [bridge argument for bounded drift](frontier-noise-loops.md#transition-densities-and-the-rapid-limit) applies with the time argument. In brief $`dW_j=dB'_j-W_j\,dj/(1-j)`$, and the integral of $`|W_j|/(1-j)`$ has all linear exponential moments by Jensen with probability weight $`1/(2\sqrt{1-j})`$. The stochastic integral against $`B'`$ has bounded integrand. These estimates give uniform integrability of exponentials of left-endpoint approximations for bounded $`D,t`$, justifying conditioning Girsanov's formula by first conditioning the approximations. The ratio is positive, continuous in both endpoints and bounded by $`C_T e^{M|D|}`$ for $`0\lt t\le T`$.

For a prescribed horizontal segment from $`p`$ to $`q`$, divide by the unperturbed **horizontal** transition density. In the remaining vertical Gaussian integral the terminal height is $`e^{-\kappa t}(z+\sqrt{\tau}N)`$, $`N`$ standard normal. Thus as $`t\downarrow0`$ the normalized operation on bounded continuous terminal height tests becomes multiplication by the exponential of the horizontal line integral of $`\beta`$ at height $`z`$. Indeed the first term in the exponent tends to this line integral, the others to zero in probability, and the same bounds apply with the extra Gaussian variable. For finitely many segments the normals and bridges can be taken independently in these integrals. These bounds give dominated convergence, including with fixed positive duration transitions inserted. The upper bound uses the variable $`\sqrt{\tau}N`$ for each transformed vertical displacement, independently of the starting height. They also give continuity of the horizontal endpoint densities by integrating out heights. To condition the first visit at $`o`$, one may first evolve the stationary law for one unit of time and use the same bounds. Its horizontal marginal density is positive.

### Waiting and changing sign

From $`o`$ wait time $`t>0`$ requiring $`X>R-1`$ throughout and specifying the folded endpoint $`o`$. The vertical operation is exactly the one-dimensional Ornstein–Uhlenbeck semigroup $`Q_t`$, independent of the horizontal coordinates. We can obtain each of the following sign operations with that same vertical effect.

- Require in addition $`|Y|>0`$ throughout. Divide by the common positive killed horizontal density. This gives the identity on the sign.
- Omit the second requirement. The horizontal matrix has the form $`aI+cJ`$ with $`J`$ the exchange of signs. Both coefficients are known and strictly positive, from the killed first coordinate and the ordinary second-coordinate Gaussian densities at endpoints $`d`$ and $`-d`$. Subtract the known identity operation with weight $`a`$ and divide by $`c`$. This realizes $`J`$.
- Averaging realizes a reset to a uniform sign.

The killed densities used here are continuous at these interior endpoints. For example transform to a Brownian bridge and a smooth time-dependent boundary as above. The bridge has positive probability of following any sufficiently narrow open corridor about an interior connecting path. Touching a boundary without crossing has probability zero by the Brownian strong Markov property and immediate crossing of a smooth boundary, using absolute continuity of a bridge before its terminal time. This proves continuity by varying the endpoints under a common bridge. These densities depend on observed path constraints and therefore are determined by the law.

As $`t\downarrow0`$, sign exchange can thus be inserted without changing height in the limit. As $`t\to\infty`$, either sign can be preserved while height is drawn afresh from $`\gamma`$, the one-dimensional centered Gaussian of variance $`1/(2\kappa)`$. A long wait with sign reset prepended to any experiment therefore eliminates the unknown conditional starting law at $`o`$. These limits follow from the explicit Gaussian formula on bounded continuous tests. There is no lower bound on the probabilities of the conditioning events as the waiting times grow.

## Separating the two horizontal signs

Use folded planar coordinates $`p=(p_1,p_2)`$, $`p_2>0`$. For sign $`s`$ write

```math
 u_s(p,z)=(\beta_1(p_1,sp_2,z),s\beta_2(p_1,sp_2,z)),\qquad
 v_s(p,z)=\beta_3(p_1,sp_2,z).
```

At fixed height write $`I_{s,\ell}(z)=\int_\ell u_s(p,z)\cdot dp`$. For a rapid polygonal loop $`\ell`$ in the open upper half-plane from $`o`$ to itself divide by the product of the unperturbed horizontal densities with unchanged sign. The result is multiplication by $`m_{s,\ell}(z)=e^{I_{s,\ell}(z)}`$ in sign $`s`$, preserving that sign. A sign mismatch between successive folded vertices with positive second coordinates $`p_2,q_2`$ has the additional factor

```math
 \exp\left(-\frac{2 e^{\kappa t}p_2 q_2}{\tau}\right)
```

from the Gaussian density. All such terms vanish in the rapid limit by the bridge bound. The same applies to open rapid segments.

We will also use a visit to an interior point with a fixed positive time of free evolution there, requiring that the sign not change. The precise bounded operation on height tests is given below. Call a finite composition of these visits, rapid loops, vertical waits and instantaneous exchanges a word. We include the empty word. All operations act backward on terminal functions. For a word $`W`$ let $`a_s(W)`$ be its result on the constant one, integrated at the beginning with height law $`\gamma`$ and initial sign $`s`$. Exchange at the end if necessary to preserve the starting sign. This has no effect on a terminal one.

The law gives the average of $`a_+(W),a_-(W)`$. For two sign-preserving words $`W,V`$, insert a long sign-preserving wait between them. The law now gives

```math
 \tfrac12\left(a_+(W)a_+(V)+a_-(W)a_-(V)\right).
```

Subtracting the product of their averages gives the products of their half-differences. Hence all the ordered pairs agree between the two models up to **one global exchange**. If one half-difference is nonzero use it to fix the sign of all the others. If all vanish, either ordering works. This exchange is precisely the horizontal reflection in the theorem.

Start in the plus sign in this aligned list. By inserting exchanges we can now request either sign at each individual operation. Thus for **all** ordered products $`T`$ of the signed height operations, including their linear combinations, the data coincide in the form

```math
 \langle 1,T1\rangle_{L^2(\gamma)} .
```

This step distinguishes a single global reflection from independent choices of orientation at different heights or in disconnected parts of the field.

## Resolving the hidden height

We now work entirely in $`L^2(\gamma)`$. Write $`M_f`$ for multiplication by $`f`$. The sign alignment has made every $`M_{m_{s,\ell}}`$ available inside an arbitrary word with the same height coordinate carried from one operation to the next.

### A finite set of reference heights

Because the horizontal curl is nonzero at some point in one model, it is nonzero in a small disk on one side of the folding line at a fixed height. Traverse its boundary after a connecting path from $`o`$ and retrace the connector, using polygonal approximation or a rectangle. Green's theorem gives a nonzero circulation. Hence some signed profile $`k=m_{s,\ell}-1`$ is nonzero. Its counterpart in the second model is nonzero by the common integral of $`k^2`$. Both are compactly supported smooth functions of height.

The laws of $`k`$ under $`\gamma`$ agree by polynomial approximation on a common bounded interval. Their supports are the ranges of the two functions. Choose a nonzero common regular value $`c`$ strictly inside the range by Sard's theorem. Also exclude the values of either profile at zero or at **any root of any Hermite polynomial** for $`\gamma`$. These further exclusions are countable.

Use continuous functions of $`k`$ approximating a unit point mass in value at $`c`$. Substitution on the finitely many local inverse branches gives weak convergence of these multipliers times $`\gamma`$ to

```math
 \nu=\sum_i w_i\delta_{z_i},\qquad
 k(z_i)=c,\qquad
 w_i=\frac{\sqrt{\kappa/\pi}\,e^{-\kappa z_i^2}}{|k'(z_i)|}.
```

Under an integral we may insert this measure in place of a multiplier whenever positive waiting times separate its neighbors. Indeed continuous multipliers are obtained by polynomial approximation. After waiting on both sides of any bounded word $`T`$ the kernel is continuous, since $`K_t(x,\cdot)`$ depends continuously on $`x`$ in $`L^2(\gamma)`$ by the semigroup identity. The endpoint vectors can be constant. The approximations have common compact support in height when sufficiently close to $`c`$.

### Using the diagonal of the Mehler kernel

Two consecutive insertions separated by a wait of length $`t`$ give the sum $`\sum_{i,j}w_iw_j K_t(z_i,z_j)`$. Multiply by $`\sqrt{1-r_t^2}`$ and let $`t\downarrow0`$. Off-diagonal terms are exponentially small in $`1/t`$. The diagonal terms after normalization are exactly

```math
 \sum_i w_i^2 e^{\lambda(t)z_i^2},\qquad
 \lambda(t)=\frac{2\kappa r_t}{1+r_t},\qquad
 \lambda'(0)=-\kappa^2/2 .
```

Thus all Taylor coefficients of this analytic sum agree between the models. The same holds in the variable $`\lambda`$ near $`\kappa`$. Independence of finitely many exponentials, or the Vandermonde determinant on the combined set of squared heights, identifies the common list of absolute heights and the total squared weight at each.

Place a pair of insertions on each side of an arbitrary middle word $`T`$ with positive additional waits $`u,v`$ connecting the pairs to $`T`$. Apply the same coefficient extraction in each internal time separately. For any one of the common absolute heights $`a>0`$ this gives equality of

```math
 \langle e_u,T e_v\rangle,\qquad
 e_t(z)=A K_t(a,z)+B K_t(-a,z),
```

where $`A,B`$ are the squared weights at $`a,-a`$, zero for any missing point. In fact only terms diagonal within each pair contribute to the two Taylor expansions. The other factors in these terms are precisely the smoothed kernel of $`T`$ evaluated at the two remaining heights.

The sum $`A+B`$ is known and positive. Taking $`T=I`$ determines $`AB`$, because

```math
 \langle e_u,e_v\rangle=(A^2+B^2)K_{u+v}(a,a)+2AB K_{u+v}(a,-a)
```

and the two kernel values differ. Reflect height in the second model if necessary so that the ordered weights agree. The span of these $`e_t`$ is dense in the entire space if $`A\ne B`$, and in the even subspace if $`A=B`$. Indeed the degree $`n`$ coefficient is

```math
 r_t^n(A+(-1)^n B)H_n(a),
```

with $`H_n`$ the normalized Hermite polynomial. None of the evaluations vanish by the choice of $`c`$. For any orthogonal vector use uniqueness of power series in $`r_t`$, with absolute convergence for $`0\lt r_t\lt 1`$ by Cauchy–Schwarz and $`e_t\in L^2`$. This proves the density assertion. Consequently the two realizations agree on all matrix elements of all words between even tests, and on all matrix elements if $`A\ne B`$.

## Interior visits and their derivatives

Here is the remaining operation used in the words. Follow a rapid path $`\ell`$ from $`o`$ to $`p`$ in the open folded half-plane. Evolve freely for time $`t>0`$ requiring $`|Y|`$ to stay positive, observe the folded endpoint $`q`$, weight it by a smooth cutoff $`\chi(q)`$ supported compactly in that half-plane and equal to one near $`p`$. Return rapidly along $`[q,p]`$ and the reversed path $`\ell`$. Normalize the rapid segments by the corresponding horizontal Gaussian densities as before and integrate over $`q`$. In taking limits one can first fix $`q`$ in the cutoff and then integrate. The indicator of no crossing causes no discontinuity in endpoint densities by the bridge argument for killed densities and the absolute continuity of the weighted bridges.

For sign $`s`$ the resulting height operator $`T_t`$ on a test $`f`$ is the following. Multiply by $`e^{I}`$ the expected value at time $`t`$, from signed position over $`p,z`$ and killed at the sign boundary, of

```math
 \chi(q)e^{-J(q,w)} f(w),\qquad
 I(z)=I_{s,\ell}(z),\qquad
 J(q,w)=I(w)+I_{s,[p,q]}(w),
```

where $`w`$ denotes terminal height. The multipliers are bounded. The operation preserves bounded continuity by the bridge estimates. Its square in absolute value is bounded by $`C_T Q_t(|f|^2)(z)`$ on $`0\lt t\le T`$ by the Girsanov Cauchy–Schwarz bound. Thus it is bounded on $`L^2(\gamma)`$ as used above.

The zero-time limit is the identity. Its right derivative on smooth compactly supported height tests is

```math
 \begin{aligned}
 D_{s,\ell,p}&=e^I\left(L_z+v_s(p,z)\partial_z+V_s(p,z)\right)e^{-I},\\
 L_z&=\tfrac12\partial_z^2-\kappa z\partial_z,\\
 V_s&=-\tfrac12\mathrm{div}_p u_s+\kappa p\cdot u_s-\tfrac12|u_s|^2 .
 \end{aligned}
```

Indeed $`\nabla_q J(p,w)=u_s(p,w)`$ and $`\Delta_q J(p,w)=\mathrm{div}_p u_s(p,w)`$ by differentiating the straight-segment integral. Applying the full generator to the terminal test gives exactly this expression. The probability of hitting the sign boundary in time $`t`$ is $`O(e^{-c_p/t})`$ uniformly in height for small time, by the scaled Brownian representation with bounded correction. Thus killing makes no contribution to the derivative.

The formulas can be differentiated inside matrix elements between smooth compactly supported tests, including products $`D_i Q_t D_j`$ at fixed $`t>0`$. Indeed for the full semigroup Itô's formula twice gives a uniform remainder of order two in the short duration. The terminal test, extended by zero across the boundary, and its first two generator images are bounded, also for Schwartz height tests. Differentiate the inner visit first, then the outer one. A fixed positive wait maps a smooth compactly supported height test to a Schwartz function by the Gaussian formula. The same reasoning permits a loop multiplier in place of either derivative.

## Aligning the last reflection

If $`A\ne B`$, all signed loop multipliers and all signed visit derivatives already coincide between the models. Suppose $`A=B`$. Take as operators $`D_i`$ both the visit derivatives and the multipliers by the loop profiles. Identify a height function with its even and odd components on $`x>0`$, using the common normalization for a unitary identification. Now $`x,y`$ in this paragraph denote **positive heights**. On tests away from zero the matrices have the form

```math
 D_i=\begin{pmatrix}A_i&B_i\\B_i&A_i\end{pmatrix},
 \qquad B_i=a_i(x)\partial_x+c_i(x).
```

Multiplication has this form with the even and odd parts as entries, and differentiation exchanges the two components. Each leading second-order coefficient is constant. The diagonal block $`A_i`$ agrees by the even matrix elements. The wait $`Q_t`$ has diagonal blocks $`Q_t^\pm`$ with kernels $`K_t(x,y)\pm K_t(x,-y)`$ relative to the restricted Gaussian measure. Hence the even matrix elements of the products, after subtracting $`A_i Q_t^+ A_j`$, identify

```math
 B_i Q_t^- B_j
```

for every pair. In particular taking $`t\downarrow0`$ with smooth tests compactly supported in the positive half-line gives $`B_i^2`$ by odd extension and Gaussian smoothing. Its two derivative coefficients are $`a_i^2`$ and $`a_i a_i'+2a_i c_i`$.

For a common sign across all indices and locations, integrate by parts in the Gaussian measure. The kernel of the displayed product is

```math
 (a_i(x)\partial_x+c_i(x))
 (-a_j(y)\partial_y+c_j(y)-a_j'(y)+2\kappa y a_j(y))
 (K_t(x,y)-K_t(x,-y)).
```

It is determined pointwise on the open quadrant. For $`x\ne y`$ divide by $`K_t(x,y)`$ and multiply by $`t^2`$. The reflected term is exponentially smaller. Since the logarithmic derivatives of the direct kernel are $`-(x-y)/t+O(1)`$ and $`(x-y)/t+O(1)`$, the limit is $`(x-y)^2 a_i(x)a_j(y)`$. Thus all first-order coefficients agree up to one simultaneous sign. Reflection in height changes exactly that sign for all the off-diagonal blocks, preserving the equal reference weights.

If some $`a_j`$ is nonzero, the coefficients of the squares now give $`c_i`$ wherever $`a_i\ne0`$. Where $`a_i(x)=0`$, choose $`y\ne x`$ with $`a_j(y)\ne0`$. Use multiplier $`t`$ instead of $`t^2`$ in the same limit to get $`-(x-y)c_i(x)a_j(y)`$. If every $`a_i`$ vanishes, cancellation of the strictly positive odd kernel gives all products $`c_i(x)c_j(y)`$. Again one reflection suffices. This proves equality of all the signed multipliers and derivatives after a single height alignment. Continuity supplies the values at zero.

## Removing the last gradient

Return to true coordinates after the two global sign choices and use subscripts 1 and 2 for the models. Since all corresponding signed loop multipliers coincide, their real logarithms give equality of horizontal line integrals around all loops in each open half-plane at every height. Hence

```math
 \beta_{2,h}-\beta_{1,h}=\nabla_h\phi,\qquad
 \phi(p,z)=I_{2,s,\ell}(z)-I_{1,s,\ell}(z)
```

at the physical point corresponding to the endpoint $`p`$ of any path from $`o`$ on sign $`s`$. Here $`h`$ as a subscript denotes the horizontal components. The formula is path-independent. Take a path down the exterior vertical line in the horizontal plane to $`(R,0)`$, then a straight segment to the true endpoint, by a limit from the open half-plane. The integral on the exterior leg vanishes. The common straight-segment formula proves smoothness across the fold. The potential is compactly supported since it vanishes at the common base point, is constant throughout the connected exterior of a large horizontal disk at each height and vanishes at large absolute heights.

Write $`L_h=\Delta_h/2-\kappa p\cdot\nabla_h`$ in the true plane and $`L=L_h+L_z`$. Define $`L_i^v=L_z+\beta_{i,3}\partial_z+V_i`$ where $`V_i`$ is the signed formula above written in true coordinates. Equality of the visit derivatives gives $`L_1^v=e^\phi L_2^v e^{-\phi}`$. First derivatives give $`\beta_{2,3}=\beta_{1,3}+\partial_z\phi`$. Constant terms, using

```math
 V_2-V_1=-L_h\phi-\beta_{1,h}\cdot\nabla_h\phi-\tfrac12|\nabla_h\phi|^2 ,
```

give $`L\phi+\beta_1\cdot\nabla\phi+|\nabla\phi|^2/2=0`$. Thus $`(L+\beta_1\cdot\nabla)e^\phi=0`$. The function is one outside a compact set, hence identically one by the maximum principle on a sufficiently large ball. The normalized fields coincide. Returning to physical units proves the asserted equivalence.

### One measurable rule

A Borel inverse gives a common recovery rule. In normalized coordinates list the three components at all rational points in a fixed order. Select the lexicographically least list among the four reflected fields. This selects a single representative since continuous fields are determined on that dense set. The parameters $`(\kappa,\beta)`$ so selected form a standard Borel space. Indeed the smooth topology of uniform convergence of derivatives on compact sets is Polish, compact support is a countable union of closed conditions, and nonzero horizontal curl and the lexicographic conditions are Borel.

Map these parameters to the sequence of stationary moments used above. This is Borel since one may take limits of expected time averages from a fixed off-axis point by bounded convergence. Solutions at fixed times are measurable in the parameters, for example by Euler approximation along each continuous additive noise path. The map is injective by the theorem. Its inverse on the image is Borel by [Lusin–Souslin, Theorem 3.2.7](https://web.ma.utexas.edu/mp_arc/c/02/02-156.pdf#page=28). Apply it to the empirical limits, using a fixed default on failure of convergence or outside the image. This gives one rule without needing a common exceptional set of trajectories for uncountably many hypotheses.

## The cost of weak confinement

Take two normalized compact perturbations with fixed support and amplitude bounds. Use the same trap strength $`0\lt \kappa\le1`$ and starts with the same law of $`(X_0,|Y_0|)`$. For any decision from a record of duration $`T`$, its error probability under equal prior odds satisfies, with a constant depending only on the bounds,

```math
 P_{\rm error}\ \ge\ \tfrac12\exp\{-C(1+\kappa^{3/2}T)\}.
```

Couple the two unperturbed reference experiments to have identical angular paths. Match the folded initial horizontal positions, use the same horizontal Brownian driver after reflecting its second coordinate as needed, and use a common vertical Brownian driver independent of the horizontal driver and of both starts. The reference paths can differ in height. On this joint space the two likelihoods have logarithms $`N_i-E_i/2`$, where $`N_i`$ is the Girsanov stochastic integral for perturbation $`i`$ along its own reference path and $`E_i`$ its integrated squared perturbation. Each marginal change of measure gives the required angular experiment. The average error is at least half the expectation of the minimum of the two likelihoods, since the decision sees the same reference signal.

The unperturbed covariance at time $`t`$ is at least $`c\min(t,\kappa^{-1})I`$. Bounding the Gaussian probability of the support by its volume times the peak density after time one gives

```math
 \mathbb E E_i\le C_1\left(1+\int_1^{\max(T,1)}
 (t^{-3/2}+\kappa^{3/2})\,dt\right)
 \le C_2(1+\kappa^{3/2}T).
```

Use $`\mathbb E |N_i|\le(\mathbb E E_i)^{1/2}`$ and Jensen on the exponential of the minimum of the two logarithms. This proves the bound. Vanishing error as $`\kappa\downarrow0`$ requires $`\kappa^{3/2}T\to\infty`$ in this comparison. Sufficiency of that rate is not asserted. At zero confinement the [unconfined theorem](frontier-noise.md#what-one-infinite-record-can-and-cannot-decide) gives equivalence even over infinite time for these matched starts.

## Zero confinement and the exact law

At $`\kappa=0`$ a compact perturbation may be invisible to error-free decisions based on one path and yet be identifiable from the exact process law.

**Corollary.** For two unconfined models with compactly supported initial laws off the axis, assume that at least one horizontal curl is nonzero somewhere. Equality of angular process laws on any initial interval of positive duration forces

```math
 b_2(Fp)=DF\,b_1(p),\qquad \sigma_2=a\sigma_1,\qquad
 F(x,y,z)=(ax,\epsilon ay,\eta az+d)
```

for $`a>0`$, signs $`\epsilon,\eta`$ and real $`d`$. See also the [detailed unconfined argument](frontier-grid-curl.md). This improves the [strict rotation hypothesis](frontier-noise-loops.md) for identifying an unconfined field. It does not assert uniqueness of the starting law.

To prove this, use [unconfined time analyticity](frontier-noise.md#can-exact-agreement-recur-at-other-strengths) and quadratic variation. Condition at the same exterior point at a positive time. All rapid segments, sign operations and visits above work with $`\tau=t`$ and the ordinary heat operator $`Q_t`$, now on $`L^2(dz)`$. In particular the visit bound by Cauchy–Schwarz still gives bounded operators, since Lebesgue measure is heat invariant. Two modifications are needed.

1. For sign alignment take only words $`W`$ beginning and ending with multiplication by a loop profile **minus one**, allowing exchanges at either end. These differences are accessible by linearity, with the empty rapid loop giving the identity. Both endpoint heights are thereby restricted to fixed compact sets. Define $`a_s(W)`$ by integrating $`W1`$ in initial height against Lebesgue measure in sign $`s`$. First prepend a sign-reset wait of duration $`t`$ and multiply by $`\sqrt{2\pi t}`$. Its resulting normalized height density is bounded by one and tends pointwise to one, since the incoming height distribution is a probability. Thus the average of $`a_+(W),a_-(W)`$ is known. Between two such sign-preserving words insert a sign-preserving heat wait normalized in the same way. Its kernel tends uniformly to one on the two adjacent compact height sets. This yields the average of products, so the global exchange argument applies. In particular we know the signed Lebesgue integrals with any prescribed interior word between two such differences, with arbitrary choices of sign throughout.
2. Choose a nonzero signed $`k=m_{s,\ell}-1`$ by horizontal curl. We know the integrals of $`k^n`$ for $`n\ge2`$. This suffices for continuous functions of $`k`$ vanishing near zero by approximating the function divided by $`k^2`$. The two ranges agree, and the same regular-value construction yields common tests with a finite level measure in each model, now of weights $`1/|k'(z_i)|`$. The two outer multipliers needed in step 1 are automatically present in these tests. Replace diagonal extraction by [largest-distance extraction](frontier-noise-loops.md#recovering-the-height-coordinate). Explicitly, two insertions with the normalized heat kernel between them give the sum of $`w_i w_j e^{-(z_i-z_j)^2/(2t)}`$. The largest distance occurs only between the two extreme heights, and its coefficient is identified by linear independence of exponentials. Translate their midpoint to zero in each model. Their positions are then $`-a,a`$ with a common $`a>0`$. Taking this coefficient for a pair of insertions on each side of an arbitrary middle word gives its matrix elements between sums of the two heat kernels based at $`-a,a`$ at arbitrary positive times. The cited Fourier argument shows that these functions span a dense subspace of even tests.

The last reflection proof applies with the ordinary Gaussian heat kernels relative to Lebesgue measure and $`\kappa=0`$ in the integration by parts formula. The gradient removal also applies unchanged. Undoing the midpoint translations gives the asserted affine map. Conversely such a map preserves the observation laws when it transports the starting distribution as well.

**Detecting the boundary.** Even whether confinement is present can be inferred from one infinite recording. Count the fraction of integer times with normalized horizontal radius below one, using quadratic variation. Under confinement it converges almost surely to a positive number by ergodicity. Without confinement this fraction tends to zero almost surely. Under free Brownian motion the expected count through time $`n`$ is $`O(\log(2+n))`$ by the planar Gaussian density bound. Markov's inequality and Borel–Cantelli give the result along powers of two, then monotonicity of counts gives all times. [Infinite-time equivalence](frontier-noise.md#what-one-infinite-record-can-and-cannot-decide) transfers this to the compact perturbation. Thus the two confinement regimes are mutually singular on infinite records even though two unconfined models can have equivalent laws.

## A zero-curl counterexample

The curl hypothesis cannot simply be dropped, even if a perturbation acts on both horizontal coordinates. We construct a field with a nonzero horizontal correction and **exactly the stationary angular law of the unperturbed process**.

Write $`g`$ for the one-dimensional density of $`\gamma`$. Choose a smooth compactly supported nonconstant planar function $`u`$ varying in both coordinates, and a smooth compactly supported nonzero odd function $`v`$ of height. Put

```math
 A(p,z)=1+\delta u(p)v(z)>0,\qquad
 r(p,z)=\frac{\int_{-\infty}^z g(w)L A(p,w)\,dw}{g(z)A(p,z)}
```

for sufficiently small nonzero $`\delta`$. The numerator vanishes above the support of $`v`$ since its integrand is odd. Hence $`r`$ is smooth and compactly supported. Consider the two corrections

```math
 \beta=(0,0,r),\qquad \widehat\beta=\nabla\log A-\beta .
```

Both have zero horizontal curl. Their generators are adjoint in the common probability $`A\,d\Gamma`$. Indeed the definition gives the weighted flux identity

```math
 \partial_z(g A r)=g L A .
```

Integrate by parts using symmetry of $`L`$ in $`\Gamma`$. The displayed identity cancels the zeroth order term and the remaining first-order correction is exactly $`\widehat\beta`$. This adjoint identity holds also for the transition operators. For smooth compactly supported $`f,h`$ differentiate

```math
 \int (S_s^\beta f)(S_{t-s}^{\widehat\beta}h) A\,d\Gamma
```

in $`s`$ to obtain zero. The smooth drifts have bounded derivatives of every positive order, so the first two spatial derivatives of the evolved tests are bounded on bounded times by differentiating the flow, and Gaussian decay justifies integration by parts. The backward equation follows by Itô's formula and the semigroup identity. The same computation permits constant tests. Thus the two laws are stationary from this probability and time reversals of one another, by applying adjointness to successive factors of their finite-dimensional distributions.

In the first process the horizontal coordinates form the ordinary stationary two-dimensional Ornstein–Uhlenbeck process. The initial horizontal marginal is its Gaussian since the average of $`v`$ vanishes. That horizontal process is reversible by the symmetric Mehler kernel. The second process therefore has exactly the same entire horizontal law, although its horizontal correction is nonzero and depends on height. The ambiguity survives observing even the two signed horizontal coordinates continuously.

For **two inequivalent models both with nonzero horizontal correction**, take $`u`$ to be a nonconstant smooth radial bump and use the reversed fields for two distinct sufficiently small positive values of $`\delta`$, with the same unit noise. At $`p=(x,0)`$ where $`u_x(p)\ne0`$ and a height where $`v(z)\ne0`$, the first correction component is

```math
 \frac{\delta u_x(p)v(z)}{1+\delta u(p)v(z)} .
```

It is strictly monotone in $`\delta`$, and reflecting height changes its sign. Neither the horizontal nor the vertical reflection can identify the two fields. Both have the unperturbed stationary horizontal process law.

## Application and scope

For the [thin seven-sheet pair](frontier-plykin.md#the-cup-product-test) let $`W_i`$ be the smooth compact trapping neighborhoods distinguished by their cohomology rings. Use [the azimuth placement](frontier-solid.md#one-physical-sensor-in-ordinary-three-space) with strictly positive angular motion throughout them. With $`F_i`$ the original velocities, choose smooth cutoffs positive on the interiors of $`W_i`$, zero outside and one near the attracting sets. Use

```math
 b_i(p)=\chi_i(p)\left(F_i(p)+\kappa p\right).
```

The deterministic dynamics near the attractors and their common passive recordings are unchanged. Each perturbation has positive circulation on a horizontal circle meeting the interior, and hence horizontal curl somewhere by Stokes' theorem. Its support is exactly $`W_i`$. A similarity would identify these nonhomeomorphic supports. Consequently one infinite recording almost surely selects the correct model at **every** positive noise strength and every positive confinement, from any allowed start.

The [sampling study](frontier-grid-trap.md) considers what remains when a clock restricts the available observation times. [Albeverio and Marinelli](https://doi.org/10.1016/j.spa.2005.04.008) study recovery from transition densities outside a domain. [Clark and Crisan](https://doi.org/10.1007/s00440-025-01454-w) investigate identification of the state from imperfect observation. [Liu and Liu](https://arxiv.org/pdf/2512.01307) consider inversion from an ergodic invariant measure. Here we use finite-dimensional distributions at many lags of one projected stationary process. The inverse theorem relies on access to events with potentially very small probabilities. The literature comparison does not establish historical priority.

Run [the symbolic checks](../research/frontier/one_path.py) with `python research/frontier/one_path.py` from the repository root. They test the kernel, sign separation, hidden-coordinate extraction and differential identities. The analytic argument is separate.
