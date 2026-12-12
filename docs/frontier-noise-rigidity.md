# Can an angle recording identify a three-dimensional drift?

[Noise and hidden attractors](frontier-noise.md) · [Observation studies](frontier-hidden.md) · [Exact algebra checks](../research/frontier/noise.py)

A particle in ordinary space has smooth deterministic velocity and independent white noise of equal intensity along the three axes. The observer sees just the cosine of its azimuth. **For a generic placement of the flow, its entire velocity field is determined up to a short list of Euclidean similarities by the probability law of this one scalar record on any time interval of positive length.** Neither the strength of the noise nor the distribution of starting points needs to be known in advance.

The datum is an exact probability law, as in an ideal experiment with unlimited repetitions. The [infinite-record theorem](frontier-noise.md#what-one-infinite-record-can-and-cannot-decide) explains how two different such laws can still give positive error in every decision based on a single realization. The local part below also works when the sensor and the noise model are specified only near the starting sets.

A separate [global theorem for rotating fields](frontier-noise-loops.md) removes the genericity and connectedness conditions for identifying the drift when all moving points rotate strictly in the positive direction. It uses excursions into the exterior of the support. The local argument here applies to stopped observations and the global argument below identifies the initial law as well.

## Experiment and hypotheses

Let $`b`$ be a smooth compactly supported vector field on $`\mathbb R^3`$, let $`B`$ be standard three-dimensional Brownian motion, and let the initial state $`P_0`$ be independent of $`B`$, with compactly supported law $`\mu`$ away from the vertical axis. Use physical coordinates $`(x,y,z)`$, put $`r=\sqrt{x^2+y^2}`$ and take

```math
 dP_t=b(P_t)\,dt+\sigma\,dB_t,\qquad
 \sigma>0,\qquad H_t=h(P_t),\quad h(x,y,z)=x/r .
```

The axis is missed almost surely. For planar Brownian motion, the probability of hitting radius $`a`$ before radius $`R`$ from radius $`s`$ with $`a<s<R`$ is $`\log(R/s)/\log(R/a)`$, by the harmonic function $`\log r`$. Let $`a\downarrow0`$, then $`R\uparrow\infty`$. Bounded drift preserves equivalence of path laws on finite intervals by [Girsanov's theorem with Novikov's criterion](https://math.stanford.edu/~ryzhik/STANFORD/STANF227-11/notes227-09.pdf), Section 3.4. In particular every positive-time state law has full support and is equivalent to Lebesgue measure.

Define the scalar horizontal curl and its seven scaled derivatives by

```math
 C=\partial_x b_y-\partial_y b_x,\qquad
 S_j=r^j\partial_x^j C\quad (0\le j\le6),\qquad
 W=S S^{\mathsf T}.
```

The entries of $`S`$ are indexed from zero. The matrix $`W`$ identifies $`S`$ up to an overall sign, including at a reflection of the horizontal plane's second coordinate. The formulas use only the horizontal components of $`b`$. Its third component will be recovered from evolution in these coordinates.

**Global theorem.** Suppose $`U=\{b\ne0\}`$ is nonempty and connected, its closure misses the axis, and $`\mathrm{supp}\mu\subset U`$. Assume that $`W`$ is nowhere zero and an injective immersion on $`U`$, and that it vanishes outside $`U`$. The last condition holds, in particular, for a field cut off flatly at the boundary of a smooth domain. The assumptions on $`W`$ in the interior hold for almost every sufficiently small radial perturbation of placement in a finite-dimensional family described below.

For two models satisfying these conditions the laws of $`H`$ on $`[0,T]`$ for any one $`T>0`$ agree **if and only if** there are $`a>0`$, two signs $`\epsilon,\eta\in\{-1,1\}`$ and a vertical displacement $`d\in\mathbb R`$ such that

```math
 \begin{aligned}
 F(x,y,z)&=(a x,\epsilon a y,\eta a z+d),\\
 b_2(Fp)&=DF\,b_1(p),\qquad
 \sigma_2=a\sigma_1,\qquad \mu_2=F_*\mu_1 .
 \end{aligned}
```

Time is calibrated in both models. Sufficiency follows by transforming the SDE, using orthogonal invariance of Brownian motion and $`h\circ F=h`$. We prove necessity below.

**Local theorem.** Suppose the experiment agrees with the displayed SDE and sensor just in an open neighborhood of each compact initial support. It may be frozen on first exit from that neighborhood, or continued by a smooth cutoff of field and sensor. Equality of the short scalar laws forces equality of the initial joint distributions of

```math
 \big(x/\sigma,\ y^2/\sigma^2,\ W\big).
```

Consequently, if $`W`$ is injective on each initial support, the two supports must be homeomorphic. In particular the [two solids](frontier-solid.md) and the [two thin attractors](frontier-plykin.md), with full-support initial laws on each member of a pair, give different scalar laws at *every* pair of positive noise intensities after the generic placements below. This includes arbitrarily short experiments stopped inside the original coordinate neighborhoods.

For two deterministic starts, if these displayed quantities differ, some joint law of **at most 32 scalar readings** differs in every positive time window starting at zero. Away from the extrema $`h=\pm1`$ the bound is **16**. Readings are taken at common deterministic times. This is a bound on the number of entries in one distinguishing joint distribution. It gives no universal choice of the times, accuracy guarantee, or minimality assertion.

## Step 1. Recover two normalized coordinates

Use $`(u,v,w)=P/\sigma`$, $`R=\sqrt{u^2+v^2}`$. The generator in these units is

```math
 L=\tfrac12\Delta+\beta\cdot\nabla,\qquad
 \beta(q)=b(\sigma q)/\sigma .
```

The observed scalar is $`H=u/R`$. Its local variance per unit time is

```math
 V=|\nabla H|^2=(1-H^2)/R^2.
```

Thus $`(H,V)`$ determines $`(u,v^2)`$ where $`v\ne0`$, which has probability one at each strictly positive time. This calculation can be made from quadratic variation on paths. To give finite observation counts, we also need the following distributional version.

For any $`n`$ distinct interior times $`t_i`$, knowledge of all joint laws with at most $`2n`$ entries determines the law of the $`n`$ pairs $`(H_{t_i},V_{t_i})`$. Indeed take observations at $`t_i`$ and $`t_i+\delta`$. As $`\delta\downarrow0`$, the increments divided by $`\sqrt\delta`$, jointly with the original readings, converge in law to independent standard normal variables multiplied by the corresponding $`\sqrt{V_{t_i}}`$, with the normals independent of the original path. For a proof, the normalized Brownian increments over disjoint short intervals are independent normals and their covariance with each fixed Brownian value tends to zero. Joint convergence with the Brownian path follows by Gaussian finite-dimensional convergence and tightness. The solution with additive noise is a continuous functional of this path and the independent starting point by Grönwall's inequality. Taylor expansion of the sensor away from the axis gives the stated limit, with localization since each sampled state misses the axis.

The joint characteristic functions of the increment limits, weighted by any bounded continuous function of the readings, give the joint Laplace transforms in the variances at all nonnegative arguments. Uniqueness gives the desired law. Equivalently, use the integer arguments, which give all moments of the bounded variables $`e^{-V_{t_i}}`$. In the global experiment the joint laws of $`(u,v^2)`$ now follow, including at zero or the right endpoint by continuity.

For the local version take a smaller fixed tube around the compact initial support inside the observation neighborhood. Up to time $`s`$, the probability of leaving this tube is $`O(\exp(-c/s))`$ for some $`c>0`$, by bounded drift there and the Gaussian maximum bound. Use the same Brownian path in the ideal experiment extended globally by a smooth cutoff of the drift. The two experiments then agree until exit. In a frozen experiment the increment limit after exit has variance zero. This follows by splitting according to survival at each sampled time, since the probability of exit strictly between $`t_i`$ and $`t_i+\delta`$ tends to zero. The Brownian increment convergence above remains true with bounded measurable weights depending on the starting point and the Brownian path, by approximation in $`L^1`$ by bounded continuous functions. For smooth cutoffs use their local variance directly. Apply the reconstruction formula wherever defined and truncate $`(u,v^2)`$ to a box containing both models' normalized smaller tubes, with an arbitrary bounded value at an undefined point. At positive times within the tube the reconstruction is exact almost surely. Consequently for any polynomial product of these coordinates at positive times up to $`s`$, equality of the observed laws gives equality of the corresponding *ideal* expectations up to $`O(\exp(-c'/s))`$. Here one can decrease $`c`$ by Cauchy–Schwarz, using bounded moments of each ideal state uniformly on bounded time intervals. This error is flat at zero.

## Step 2. Operators obtainable from the law

Write $`M_g`$ for multiplication by $`g`$, and $`P_t^L`$ for the transition semigroup of the normalized state. For polynomial functions $`g_i`$ of $`(u,v^2)`$ the observable joint moments have the form

```math
 \mathbb E\big[
   (P_{s_0}^L M_{g_1} P_{s_1}^L M_{g_2}\cdots
           P_{s_{n-1}}^L M_{g_n}1)(P_0/\sigma)
 \big],
```

where the $`s_i`$ are the successive gaps starting at zero. By taking derivatives in the gaps at zero we obtain expectations of **words** in $`L`$ and these multipliers acting on the constant one. Successive powers of $`L`$ come from successive derivatives in one gap. Products of adjacent multipliers are allowed, and a word ending on the right in $`L`$ vanishes on one.

Here are analytic details. Smooth functions with derivatives of polynomial growth remain in this class under $`L`$ and the semigroup over bounded times. Differentiating the additive-noise integral equation in the starting point gives bounded derivatives of each positive order on bounded time intervals by induction, since the drift has bounded derivatives of every positive order. The solution itself has polynomial moment bounds in its starting point. Differentiation under the expectation thus applies. Itô's formula gives $`P_t^L g-g=\int_0^t P_s^L Lg\,ds`$. The same bounds justify iteration and mixed one-sided derivatives through the displayed product. For the local theorem, along strictly positive rays $`s_i=\lambda_i s`$, the flat error in Step 1 leaves every Taylor coefficient unchanged. The coefficient of each order is a polynomial in the $`\lambda_i`$. Equality on the open positive orthant therefore gives equality of every mixed derivative at zero.

In the global experiment we may also leave any positive gaps unevaluated between words and insert an initial positive gap, provided their sum is less than $`T`$. This recovers joint moments of multiplication operators constructed from words at any finite list of interior times.

### The horizontal curl becomes observable

Use $`[A,B]=AB-BA`$ and set $`c=\partial_u\beta_v-\partial_v\beta_u=C(\sigma q)`$. Direct differentiation gives

```math
 \begin{aligned}
 A&=[L,M_u]=\partial_u+M_{\beta_u},\\
 B&=[L,M_{v^2/2}]=v\partial_v+M_{v\beta_v+1/2},\\
 [A,B]&=M_{v c},\qquad [A,M_g]=M_{\partial_u g},\\
 [[L,M_g],M_f]&=M_{\nabla g\cdot\nabla f}.
 \end{aligned}
```

Thus we have multiplication by the functions

```math
 D_j=v\partial_u^j c,\qquad E_{ij}=\nabla D_i\cdot\nabla D_j\qquad (0\le i,j\le6).
```

Every joint moment of $`(u,v^2,D_j,E_{ij})`$ at the start is determined. The initial variables have compact support, so their distribution is determined. At positive times in the global model the $`D_j,E_{ij}`$ are bounded by compact support of the drift. The other coordinates have finite exponential moments in a neighborhood of zero by the Gaussian bound for Brownian motion plus bounded drift. Their joint moments at finitely many times also determine their law.

The entries of $`W`$ follow even at the angular extrema. In normalized coordinates the formula is

```math
 W_{ij}=
 \begin{cases}
 R^{i+j}D_iD_j/v^2 & v\ne0,\\
 R^{i+j}E_{ij} & v=0 .
 \end{cases}
```

Indeed at $`v=0`$, $`\nabla D_j=(0,\partial_u^j c,0)`$. This proves the local claim and gives the joint laws in time in the global model. The distributional step here uses the whole family of moments. At deterministic starts the initial values are themselves expectations. Each term in the word for $`D_j`$ uses at most $`j+2`$ initial coordinate multipliers and each term for $`E_{ij}`$ at most $`i+j+4`$. There are at most twice as many scalar observation times by Step 1. Thus the respective bounds are 16 and 32. The possible need for expectations of *products* at a random start is why those counts were restricted to deterministic starts.

## Step 3. From recovered coordinates to the whole field

For model $`i`$ put $`U_i^*=U_i/\sigma_i`$, $`J_i(q)=W_i(\sigma_i q)`$. By compact support and vanishing at the boundary, $`J_i:U_i^*\to\mathbb R^{7\times7}\setminus\{0\}`$ is proper. Being an injective immersion it is a smooth embedding. Its image is precisely the nonzero part of the support of the reconstructed matrix law at any positive time. This uses full support of the state law and continuity. Hence the images are identical and

```math
 \Psi=J_2^{-1}\circ J_1:U_1^*\longrightarrow U_2^*
```

is a diffeomorphism. The joint laws with $`(u,v^2)`$ imply that $`\Psi`$ preserves both these coordinates, first almost surely at a positive time and then everywhere by continuity.

Both the generator and the diffusion metric in the recovered coordinates agree. To verify this fix an interior time $`t`$, a component $`J_a`$, and a bounded continuous test function $`f`$ supported away from the zero matrix. Use the recovered joint laws to take the limit of

```math
 \frac1\delta\mathbb E\left[
 f(J(q_t))\big(J_a(q_{t+\delta})-J_a(q_t)\big)
 \right].
```

Its limit replaces the difference quotient by $`LJ_a(q_t)`$ by the semigroup formula. Inserting a product of two increments instead gives the function $`\nabla J_a\cdot\nabla J_b`$ by the product rule. Each $`J_a`$ is smooth with compact support. On the common nonzero image these functions of the recovered coordinates are continuous. Full support and arbitrary tests therefore give pointwise equality, with the respective states related by $`\Psi`$.

The second equality says

```math
 DJ_1 DJ_1^{\mathsf T}=(DJ_2 DJ_2^{\mathsf T})\circ\Psi.
```

Apply the chain rule and use rank three to cancel $`DJ_2`$ by a left inverse. We obtain $`D\Psi D\Psi^{\mathsf T}=I`$. A smooth map with orthogonal derivative on a connected Euclidean domain is a single rigid motion. Indeed $`\partial_i\partial_j\Psi\cdot\partial_k\Psi`$ is symmetric in its first two indices and skew in its last two, by differentiating orthonormality. Cycling the indices forces all these numbers to vanish. The second derivatives are zero. Since $`u,v^2`$ are preserved on an open set, the affine isometry must have the form $`(u,\epsilon v,\eta w+d')`$.

Finally $`L_1 J_1=(L_2J_2)\circ\Psi`$. The Laplacian terms agree because $`\Psi`$ is a rigid motion. Rank three gives $`D\Psi\,\beta_1=\beta_2\circ\Psi`$. Extending the rigid motion to the whole space preserves this identity since both fields vanish off their respective domains. The initial measures correspond by injectivity of $`J_i`$ on their supports. Undoing normalization proves the global theorem.

## Why these hypotheses are generic under a change of placement

The vector field in this argument describes the same deterministic motion in new coordinates. After choosing coordinates we apply **fresh isotropic noise in those physical coordinates**. Pushing forward the noise as well would change its covariance.

Take a compact neighborhood of the active domain away from the axis and a smooth cutoff $`\chi`$ identically one there, with compact support missing the axis. For any polynomial $`p`$ in three variables of degree at most 17, with coefficients in a sufficiently small ball, let

```math
 \phi_p(x,y,z)=
 \big(e^{\chi p}x,e^{\chi p}y,z\big).
```

These are diffeomorphisms since they are compact perturbations of the identity with derivative uniformly close to it. They preserve azimuth exactly. Write $`b_p=(\phi_p)_*b`$ for the transported ODE. We prove that for Lebesgue-almost every coefficient vector in this ball, $`S(b_p)`$ is nonzero, separates all active points even up to sign, and has derivative of rank three there. The same properties then hold for $`W`$ without a sign ambiguity. Indeed $`s\mapsto ss^{\mathsf T}`$ has injective differential at every $`s\ne0`$. This proof also works on any chosen open region where $`b`$ is nonzero and $`\chi=1`$ in a neighborhood.

Fix a material point $`a`$, set $`q=\phi_p(a)`$ and vary $`p`$ by a polynomial $`p'`$. Near $`q`$ the infinitesimal motion is $`V=f(x,y,z)(x,y,0)`$ with $`f=p'\circ\phi_p^{-1}`$. The field variation at fixed coordinates is $`DV\,b_p-Db_p\,V`$. If all derivatives of $`f`$ through order $`j+1`$ vanish at $`q`$, the variation of the $`j`$th component of $`S(b_p)(\phi_p(a))`$ is

```math
 r^j D^{j+2}f\big(
 \underbrace{e_x,\ldots,e_x}_{j},\, b_p(q),\, (y,-x,0)\big).
```

The displacement at $`q`$ vanishes, and all lower terms in the product rule vanish by the jet condition. This linear functional of the highest derivative is nonzero. A linear form avoiding the finitely many annihilating hyperplanes of the listed nonzero vectors has a nonzero product on them. Its tensor power suffices. All components of smaller index have zero variation. This triangular argument gives parameter rank seven for evaluation at a single point. For the directional derivative at $`a`$ in any fixed unit direction $`v`$ the identical argument uses order $`j+3`$ with the extra nonzero vector $`D\phi_p(a)v`$.

Jets through order nine at one point are freely prescribable with these polynomials. At two different points prescribe jets through order eight independently. For the first point multiply by the ninth power of an affine polynomial vanishing at the second point and nonzero at the first. Multiply that by the order-eight Taylor polynomial of the requested jet divided locally by this factor. Add the analogous term with the points exchanged. The chain rule transfers these independently prescribed jets of $`p'`$ at the two material points $`a,a'`$ to independent jets of $`f`$ at $`q=\phi_p(a),q'=\phi_p(a')`$, since $`\phi_p`$ is a diffeomorphism. Thus evaluation at a pair gives rank seven for the difference and also for the sum.

There are three bad events. Vanishing has three point variables, a zero directional derivative has five, and equality up to sign at two distinct points has six. In all three cases the seven scalar equations have full parameter rank. In the joint space of coefficients and configurations the zero set is a smooth manifold of dimension strictly below the number of coefficients. Its projection has Lebesgue measure zero by smoothness and countably many charts. This proves the genericity assertion even on a noncompact open active set. For the global theorem choose the unperturbed cutoff flat outside the active set. This property persists under the placement change.

The two Fano flows can be placed independently, or in disjoint regions of one field with a single such perturbation applied to both. In the latter case the same rank argument includes pairs across regions and makes their nonzero $`W`$ images disjoint. The local result then separates **arbitrary** initial probabilities on the respective attractors even without full support. The global theorem uses connectedness only to obtain a single rigid motion rather than rigid motions on separate components.

## Prior work and checks

[Clark and Crisan](https://doi.org/10.1007/s00440-025-01454-w) study immediate recovery of diffusion states from imperfect observations, including quadratic variation. [Van Handel](https://doi.org/10.1007/s00440-008-0161-y) formulates observability in terms of identification of initial measures by observation laws. Differential-operator Lie algebras are classical in nonlinear filtering, for example [Krishnaprasad, Marcus and Hazewinkel](https://ir.cwi.nl/pub/1863/1863D.pdf). The skew drift derivatives in the curl calculation are entries of the [Wong matrix, Definition 2.4](https://doi.org/10.1137/16M1065471). [Singer and Coifman](https://web.math.princeton.edu/~amits/publications/NLICA.pdf) use observation covariances in learning intrinsic geometry.

The specific comparison here is for an unknown smooth drift, unknown strength of physical noise and a fixed one-dimensional angular sensor. The essential steps are the accessible scaled curl derivatives, finite collision and immersion argument with azimuth fixed, and reconstruction of the metric and drift from the law in those recovered coordinates. The search did not establish historical priority. This theorem concerns exact probability laws and gives no stability estimate for estimating high derivatives of joint moments from finite data.

Run `python research/frontier/noise.py` for [exact checks](../research/frontier/noise.py) of the differential identities, scale and reflection rules, and parameter-rank calculation on a test field. The global theorem and the genericity proof are analytic arguments.
