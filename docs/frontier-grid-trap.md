# Can vanishing timing changes identify a whole field?

[Observability](frontier-observability.md) · [One continuous path](frontier-one-path.md) · [Sampling](frontier-sampling.md) · [Free exterior](frontier-grid-law.md)

A sensor can take almost every reading exactly on a regular clock. On a sparse set of ticks allow **known delays tending to zero**. One can choose these delays in advance so that a single infinite angular recording almost surely identifies the three-dimensional velocity field in a harmonic trap, up to the symmetries below. There is no upper limit on the nominal time between readings.

The construction uses an increasing number of repetitions to estimate derivatives of arbitrarily high order. This theorem concerns infinite data. It provides no useful estimate on how long an actual experiment should run.

## Four sampling results

Use the [confined model](frontier-one-path.md#model-and-theorem)

```math
 dX_t=(-\kappa X_t+b(X_t))\,dt+\sigma\,dW_t,\qquad
 H_t=\frac{X_t^{(1)}}{\sqrt{(X_t^{(1)})^2+(X_t^{(2)})^2}} .
```

Here $`\kappa,\sigma>0`$, $`W`$ is standard Brownian motion in three dimensions, $`b`$ is smooth with compact support, and the initial law is independent of the noise and gives no mass to the vertical axis. The clock and trap center are known. Impose $`\partial_x b_y-\partial_y b_x\not\equiv0`$ for identification of the field. The model to be recovered consists of $`\kappa,\sigma,b`$ up to the common scaling and two reflections

```math
 F(x,y,z)=(ax,\epsilon ay,\eta az),\qquad
 (\kappa,\sigma,b)\longmapsto(\kappa,a\sigma,F b F^{-1}),
 \quad a>0,\quad\epsilon,\eta\in\{-1,1\}.
```

The formula for the field denotes composition. Observation of the initial distribution is not required.

1. **Sparse delays.** For any $`\Delta>0`$ and any $`0\lt d\lt \Delta/2`$ there is a deterministic schedule $`t_n=n\Delta+e_n`$ with $`0\le e_n\le d`$, $`e_n\to0`$ and $`\#\{n\le N:e_n\ne0\}=o(N)`$ identifying the model almost surely. Even an arbitrarily slowly diverging nondecreasing upper bound on this count can be prescribed in advance.
2. **Two distinct gaps.** Fix two positive gaps with irrational ratio. Any deterministic concatenation in which every finite word occurs infinitely often identifies the model almost surely. Either gap may have asymptotic frequency zero.
3. **A single constant gap.** For each pair of inequivalent models, every $`\Delta>0`$ outside a countable set depending on the pair separates them almost surely. The same exceptional set can be chosen for an entire countable catalogue. Every sufficiently short gap works for a fixed pair. For the angular sensor there is an [explicit sufficient bound involving only line integrals](#an-explicit-spacing-bound-from-line-integrals). For the cosine of azimuth any failure at a larger gap would require infinitely many spectral resonances at that same spacing. **Every constant gap works if the full curl is odd under inversion in both models**, in particular for even compact perturbations. The unrestricted case remains open here. In the [free exterior model](frontier-grid-law.md) every constant gap suffices for equality of laws to imply equality of continuous laws, by a different argument.
4. **Sharp comparison outside compact support.** In a linear rotating trap, two generic rotation rates differing by exactly one turn per nominal gap give equal regular grid laws at stationarity. Known timing offsets $`e_n\to0`$ break this ambiguity almost surely exactly when the sum of squared successive offset differences diverges. We give the precise restriction on the rates below.

In the first two results a common measurable rule works for every model, with the probability-one event allowed to depend on that model. The recovered data are the **stationary** joint laws of the continuous observation. Recovery of these laws does not require a nonzero horizontal curl. Any bounded Borel sensor can be used to recover stationary finite-dimensional distributions in the first two results and in the third outside the countable set of resonant spacings. The improvements at resonant spacings use the specific angular sensor.

## A variance bound for repetitions spread arbitrarily far apart

Normalize position by $`\sigma`$, writing $`\beta(u)=b(\sigma u)/\sigma`$. Use the centered Gaussian measure $`\Gamma`$ with covariance $`I/(2\kappa)`$ and the complex Hilbert space $`L^2(\Gamma)`$. Write $`Q_t,S_t`$ for the free trap and perturbed transition operators, and $`\pi`$ for the stationary probability of the perturbed process. By the [Mehler and Girsanov bounds](frontier-one-path.md#analyticity-in-time), $`\pi`$ has an $`L^2(\Gamma)`$ density, $`S_t`$ is locally bounded in operator norm and holomorphic for positive time. Strong continuity at zero follows by path continuity on bounded continuous functions and density. Every positive-time transition law and $`\pi`$ are equivalent to Lebesgue measure.

For $`t>0`$ the operator $`S_t`$ is compact. In the expansion from the same proof each term has a leftmost factor $`Q_s`$ with $`s>0`$ except on a simplex face of measure zero. That factor is compact by the Hermite expansion. Integrability of the norm bounds permits truncating to the interior of the simplex, where integration is a norm limit of finite sums. The full series converges in norm.

We will use

```math
 \|S_t-\mathbf1\pi\|_{2\to2}\le C e^{-ct}\qquad(t\ge0)
```

for some $`c,C>0`$ depending on the model. Indeed $`\mathbf1\pi`$ means $`f\mapsto \int f\,d\pi`$ as a constant function. Its kernel is closed and invariant. If $`S_1 f=\lambda f`$ with $`|\lambda|\ge1`$, apply Jensen's inequality to the strictly convex function $`z\mapsto\sqrt{1+|z|^2}`$ on the complex plane. Both sides are integrable against $`\pi`$ by its density bound. Invariance forces equality, so $`f`$ is constant almost surely for almost every starting point's one-step probability. Equivalence of the kernels to Lebesgue measure makes it constant. Thus the restriction of the compact operator $`S_1`$ to the kernel of $`\pi`$ has spectral radius strictly less than one. The spectral radius formula on integer powers and boundedness on the remaining unit interval give the estimate.

For two bounded stationary block observations separated by a time gap $`s`$ between the end of one and the start of the other, the absolute covariance is bounded by $`C' e^{-cs}`$ times the two supremum norms. The first block weights the law of its terminal state by a bounded conditional expectation, giving a density dominated in modulus by its norm times the invariant density. The second gives a bounded conditional expectation from its first state. Apply the estimate to these two functions across the gap by the Markov property.

Consequently any $`N`$ copies of the same bounded observation pattern of bounded duration, with consecutive **starting** times separated by at least a fixed positive number, have empirical mean of variance at most $`C''/N`$. There are only boundedly many overlapping blocks per starting time. All remaining covariances sum geometrically. The constant can be taken uniform over a family with the same bounds on observation size and duration and the same separation. We prove almost-sure statements at stationarity. All schedules below start at a positive time, so equivalence of the first observed state law with $`\pi`$ transfers them to any allowed start.

## A deterministic schedule with vanishing offsets

Fix a number $`r`$ of gaps and a multi-index of nonnegative powers $`p_0,\ldots,p_r`$. Write $`M(s_1,\ldots,s_r)`$ for the stationary expectation of the product of those powers of the readings at times

```math
 0,\ s_1,\ s_1+s_2,\ \ldots,\ s_1+\cdots+s_r .
```

This function is real analytic in the positive orthant by the [trap expansion](frontier-one-path.md#analyticity-in-time). We recover all derivatives at $`s=(\Delta,\ldots,\Delta)`$.

At stage $`m=1,2,\ldots`$ put $`h_m=d/m^3`$ and $`N_m=2^{m^2}`$. For each $`0\le r\le m`$ and every vector $`j\in\{0,\ldots,m\}^r`$ reserve $`N_m`$ blocks of $`r+1`$ consecutive nominal ticks. Use a fixed order, say increasing length and then lexicographic. At the $`i`$th position of each block, indexed from zero, set

```math
 e_n=h_m\sum_{\ell=1}^{i}j_\ell .
```

The successive gaps inside the block are $`\Delta+h_mj_\ell`$. Every offset is at most $`d/m`$. The clock resets at the next block and all time separations are at least $`\Delta-d`$. Before stage $`m`$ add enough unshifted ticks that the total number of ticks reserved for stages one through $`m`$, excluding padding, is at most $`1/m`$ of the already elapsed tick count. To respect a prescribed diverging budget also wait until this entire reserved count is below the budget. This is possible since every stage is finite. During each stage the proportion of delayed ticks is now at most $`1/m`$ and padding only decreases it.

For a fixed derivative multi-index $`\alpha`$, all needed $`j\le\alpha`$ occur at every sufficiently large stage. Let $`\widehat M_m(j)`$ be the empirical mean of the corresponding products. Form

```math
 D_m=h_m^{-|\alpha|}\sum_{0\le j\le\alpha}
 (-1)^{|\alpha|-|j|}\binom{\alpha}{j}\widehat M_m(j).
```

Its stationary expectation converges to $`\partial^\alpha M(\Delta,\ldots,\Delta)`$ by repeated forward differencing. Its variance is at most $`C_{r,p,\alpha}h_m^{-2|\alpha|}/N_m`$ by the block estimate and the triangle inequality for centered variables in $`L^2`$. Here $`r,p,\alpha`$ are fixed as $`m`$ grows, so the bound is summable. Chebyshev's inequality and Borel–Cantelli give convergence almost surely. All derivative and power lists are countable, so simultaneous recovery holds. The empty gap list gives the one-time moments directly.

The real analytic identity theorem determines the moments on the entire positive orthant. Polynomials on compact cubes determine the stationary finite-dimensional distributions. Applying the [one-path identification theorem](frontier-one-path.md#model-and-theorem) completes the uniqueness argument.

The identification can be made measurable. Use the same normalized representatives as for the one-path result, selecting one of the four reflections by lexicographically comparing field values on an enumeration of rational points. This is a standard Borel parameter set in the product of the positive half-line and the smooth fields with the compact-open smooth topology. Compact support is a countable union of closed support conditions, and nonzero horizontal curl is a Borel condition. Stationary moments are Borel in the model. For instance, average probabilities of bounded tests from a fixed start over unit translations and take limits as in the [ergodic argument](frontier-one-path.md#from-one-record-to-a-stationary-law). The solution for finite times is Borel in the field and the driving path by Picard iteration of the additive-noise integral equation. Derivatives of the moments are limits of finite differences. Hence the map to the countable vector of recovered numbers is injective and Borel. Its inverse on the image is Borel by the [Lusin–Souslin theorem](https://sites.math.rutgers.edu/~ds2005/Anush%20DST%20lecture%20notes.pdf#page=48). The rule may take any fixed model value if the limits fail or lie outside that image.

## Two gap lengths, with no frequency requirement

With gaps $`\Delta,\tau>0`$, suppose every finite word occurs infinitely often. For each fixed word average bounded products along its successive occurrences, allowing overlaps. The variance bound just proved gives almost-sure convergence along the first $`k^2`$ occurrences by Chebyshev and Borel–Cantelli. Boundedness fills the intervals between consecutive squares. Do this for every word and power list, of which there are countably many. In particular every stationary moment is recovered with gaps chosen independently from

```math
 \{n\Delta+m\tau:n\ge1,\ m\ge0\}
```

by putting power zero at unused intermediate samples. One example schedule concatenates all binary words of length $`j`$ for each successive $`j`$, placing $`j^2 2^j`$ ordinary $`\Delta`$ gaps before that stage. Every shorter word occurs again at all subsequent stages and the proportion of $`\tau`$ gaps tends to zero. A sequence of independent choices with both probabilities positive also has the word property almost surely, by considering disjoint repetitions of each fixed word.

When $`\Delta/\tau`$ is irrational the [sampling theorem](frontier-sampling.md) gives the continuous stationary law. We give an independent spectral argument below, which also treats the case of one ordinary clock without perturbations. Measurability in the identifiable class follows as above with the stationary word moments themselves as the data.

## When is one regular clock enough?

For a pair of models let $`G`$ be the direct sum of their transition generators acting on the two Gaussian Hilbert spaces above. Its spectrum consists of at most countably many eigenvalues of finite algebraic multiplicity, as proved below. An exceptional spacing must satisfy

```math
 \Delta(\lambda-\lambda')=2\pi i k,\qquad
 \lambda,\lambda'\in\mathrm{spec}(G),\quad
 k\in\mathbb Z\setminus\{0\}.
```

This is a countable list of possible positive real numbers. It can include spacings where the observations still tell the models apart.

### From the samples to spectral projections

Stationary products with any one gap $`s`$ left variable differ by a scalar function

```math
 F(s)=\ell(S_s v),
```

using block notation $`S_s=e^{sG}`$. Here $`v`$ is a bounded function in the direct sum space and $`\ell`$ a bounded linear functional by the invariant density bound. The other times and all the factors are fixed. Suppose $`F(n\Delta)=0`$ for every positive integer $`n`$. In the second case suppose also $`F(n\Delta+m\tau)=0`$ for all such $`n`$ and all $`m\ge0`$.

Let $`T=S_\Delta`$. For any of the allowed $`m`$ (just zero for one clock), the function

```math
 \ell\!\left(T(z-T)^{-1} S_{m\tau}v\right)
```

vanishes by the geometric series at infinity. Here $`S_0=I`$. The complement of the spectrum of the compact operator $`T`$ is connected, since that spectrum is countable with only possible accumulation point zero. Thus the function is zero throughout the resolvent set.

For any nonzero eigenvalue $`q`$ of $`T`$ let $`E_q`$ be the finite-rank spectral projection onto its generalized eigenspace. Integrate around a small circle isolating $`q`$, with weight $`p(z)/z`$ for any polynomial $`p`$. The preceding identity yields

```math
 \ell\big(p(T) S_{m\tau} E_q v\big)=0 .
```

We use standard spectral projection facts for compact operators and generators with compact resolvent, as in [Engel and Nagel, Chapter IV](https://link.springer.com/book/10.1007/b97696). The range of $`E_q`$ is invariant under the full semigroup, since the operators commute with $`T`$. The restricted strongly continuous semigroup on this finite-dimensional range is the exponential of a matrix $`G_q`$, namely the restriction of $`G`$. Every eigenvalue of $`G_q`$ exponentiates at time $`\Delta`$ to $`q`$. Conversely any generalized eigenspace of $`G`$ for such an eigenvalue is contained in this range, by taking the exponential on it.

Without a resonance there is just one distinct generator eigenvalue in this range. On the range, $`G_q`$ is a polynomial in $`T`$ by taking the finite logarithm series of $`I+(T/q-I)`$ with the known scalar branch for that eigenvalue. With two irrationally related gaps, different eigenvalues in this range have distinct exponentials at time $`\tau`$. In that case $`G_q`$ is a polynomial in the restricted $`S_\tau`$. Indeed the spectral projections for the distinct exponentials are polynomials by the Chinese remainder theorem on their generalized eigenspaces, and one uses a finite logarithm on each. In either case the displayed vanishing thus holds with all polynomials in $`G_q`$ in place of the two operators.

In particular the scalar resolvent

```math
 R(z)=\ell((z-G)^{-1}v)
```

has no pole at any generator eigenvalue. The principal part at such an eigenvalue acts through the corresponding generalized eigenspace inside the range of $`E_q`$ and consists of polynomials in $`G_q`$ applied to $`E_q v`$. We next give the details proving that this forces $`R`$ to vanish. A compact resolvent by itself would not justify dropping a possible entire remainder.

### A bound on the entire remainder

Write $`G=A+B`$ where $`A`$ is the free trap generator and $`B=\beta\cdot\nabla`$ in the respective models. On Hermite levels of degree $`n`$ the eigenvalues of $`A`$ are $`-\kappa n`$ with multiplicities $`(n+1)(n+2)/2`$ per model. The gradient estimate by Gaussian integration by parts gives

```math
 \|Bf\|\le C\|(-A)^{1/2}f\| .
```

In particular $`B`$ extends to the domain of $`A`$ with arbitrarily small relative bound. The formula for $`G`$ on that domain follows first on polynomials by Itô's formula, then by graph closure since polynomials are a core for the diagonal operator $`A`$. There is no larger generator domain. For large positive $`z`$, $`z-A-B`$ on that domain is bijective by factoring off $`z-A`$ and using $`\|B(z-A)^{-1}\|=O(z^{-1/2})`$. At such $`z`$ the actual generator also has a resolvent by the exponential semigroup bound, so the two domains agree.

This factorization gives a compact resolvent since $`(z-A)^{-1}`$ is compact. It also gives $`\|(z-G)^{-1}\|=O(|z|^{-1})`$ at infinity outside any fixed open wedge around the negative real ray. Indeed there $`|z+\kappa n|\ge c(|z|+\kappa n)`$. Thus $`R`$, now entire by removal of its poles, decays outside every such wedge.

For a global growth estimate fix a large real resolvent point $`z_0>0`$. On $`|z-z_0|\le 2r`$ with $`r`$ large, split off the Hermite levels through $`N=\lceil 5r/\min(\kappa_1,\kappa_2)\rceil`$. Write $`P`$ for this finite-dimensional projection and $`Q=I-P`$. The tail block $`D=Q(z-G)Q`$ on the tail domain has a holomorphic inverse with

```math
 \|D^{-1}\|\le C/r,\qquad
 \|BQD^{-1}\|\le C/\sqrt r .
```

These estimates follow by the same Neumann series on the tail since $`|z+\kappa n|\ge c n`$ there. Also $`\|BP\|\le C\sqrt r`$. The Schur complement on the range of $`P`$ is

```math
 J=P(z-G)P-PBQD^{-1}QBP .
```

It has dimension $`O(r^3)`$ and norm $`O(r)`$. Its inverse at $`z_0`$ is the compression of the fixed resolvent, so its norm there is bounded independently of $`r`$. For $`g(z)=\det J(z)`$ this gives

```math
 |g(z_0)|\ge e^{-Cr^3},\qquad
 \sup_{|z-z_0|\le2r}\max\{|g(z)|,|g(z)R(z)|\}\le e^{Cr^3\log r}.
```

Indeed the adjugate of $`J`$ obeys the same upper bound by bounding its minors. Solving first for the tail, then the low levels using $`J^{-1}`$, only adds polynomial factors once multiplied by $`g`$. Continuity gives the estimate also at zeros of the determinant.

The circular mean of $`\log|g|`$ on radius $`2r`$ about $`z_0`$ is at least $`\log|g(z_0)|`$ by subharmonicity. Hence the mean negative part is at most $`Cr^3\log r`$ by the upper bound. On the half disk $`|z-z_0|\le r`$, the Poisson estimate for $`\log|R|=\log|gR|-\log|g|`$ on the boundary gives

```math
 \log|R(z)|\le Cr^3\log r ,
```

since the normalized Poisson kernel is bounded by three. Isolated boundary zeros contribute integrable logarithms. An identically zero $`R`$ needs no estimate.

Take the wedge $`|\arg(-z)|\le\pi/16`$. On it $`\mathrm{Re}(z^4)\ge |z|^4/\sqrt2`$. Apply the maximum modulus principle to $`R(z)e^{-\epsilon z^4}`$ in this wedge truncated at a large radius, for fixed $`\epsilon>0`$. The outer arc tends uniformly to zero by the growth bound, and the two rays have a bound independent of $`\epsilon`$. Let $`\epsilon\downarrow0`$. Now $`R`$ is bounded everywhere, hence zero by Liouville's theorem and decay on the positive ray. Uniqueness of the Laplace transform on a right half-plane gives $`F(s)=0`$ at every positive time by continuity.

Apply this implication to one gap at a time, keeping the other gaps fixed. Initially all gap arguments belong to the allowed sampling set. At each step the gap being varied can be extended to every positive value. This proves equality of all stationary finite-dimensional observation laws. For the one-clock assertion empirical recovery of the regular grid law uses the same block variance bound with only the gap $`\Delta`$. Distinct stationary grid laws are separated by a finite word moment, whose empirical limits separate the corresponding individual records almost surely.

## A spectral strip and a genuine small-gap criterion

For each compact perturbation in the trap there is a **finite** number $`L_b`$ with

```math
 |\mathrm{Im}\lambda|\le L_b
 \quad\text{for all }\lambda\in\mathrm{spec}(G).
```

Here $`G`$ denotes one normalized generator. Thus if $`L`$ bounds both strips, **every** $`\Delta`$ with $`\Delta L\lt \pi`$ works for that pair. The bound can be taken uniform over families of normalized perturbations supported in a common ball, with common bounds on their derivatives of all orders including order zero, and trap strengths in a compact subinterval of $`(0,\infty)`$. No explicit optimal width is asserted.

To prove this, conjugate by multiplication by the square root of the Gaussian density. On ordinary Lebesgue space the generator becomes

```math
 \frac{3\kappa}{2}-H+V,\qquad
 H=-\tfrac12\Delta_{\rm space}+\tfrac12\kappa^2|x|^2,\qquad
 V=\beta\cdot\nabla+\kappa\beta\cdot x.
```

The identity follows on the Hermite core and extends by the graph bound. Write $`H_0=-\tfrac12\Delta_{\rm space}`$. Let $`B`$ be a ball centered at zero containing the support of $`\beta`$ strictly inside. In the following localized operator bounds inputs are extended by zero from $`B`$ and outputs restricted to $`B`$ after any indicated differentiation.

At $`z=E+i\gamma`$, $`E`$ real and $`\gamma\to+\infty`$, the [localized free resolvent estimate](frontier-grid-law.md#a-localized-resolvent-estimate) with $`s=-z`$ shows that

```math
 I-\beta\cdot\nabla(H_0-z)^{-1}
```

has uniformly bounded inverse on $`L^2(B)`$. The localized undifferentiated resolvent has norm $`O(|z|^{-1/2})`$. Indeed integrate by parts once in the same wave formula with $`\zeta=\sqrt{-2z}`$. The sine propagator vanishes at zero and beyond the diameter on localized tests, and its time derivative is the cosine propagator with norm at most one. That formula also bounds the localized gradient of the free resolvent uniformly, using $`\|\nabla S(t)\|\le1`$ for the sine propagator of that proof. Hence replacing $`\beta\cdot\nabla`$ by $`V`$ in the displayed inverse preserves the uniform bound for large $`\gamma`$.

We claim that, uniformly in $`E`$,

```math
 \big\|(H-z)^{-1}-(H_0-z)^{-1}\big\|_{L^2(B)\to H^1(B)}
 \longrightarrow 0 .
```

Here $`H^1(B)`$ measures the function and its first derivatives in the interior, with no derivative of a boundary cutoff. To see the claim set $`U(t)=e^{-itH}`$, $`U_0(t)=e^{-itH_0}`$. On a sufficiently short interval $`0\lt |t|\le\delta`$, the [Mehler kernel](https://kth.diva-portal.org/smash/get/diva2%3A1568326/FULLTEXT01.pdf#page=14), scaled to frequency $`\kappa`$ in three dimensions, gives the ratio of their kernels as

```math
 a_t(x,y)=\left(\frac{\kappa t}{\sin(\kappa t)}\right)^{3/2}
 \exp\left[\frac i2\left(
  (\kappa\cot(\kappa t)-1/t)(|x|^2+|y|^2)
  -2(\kappa/\sin(\kappa t)-1/t)x\cdot y
 \right)\right].
```

Equivalently this follows by taking imaginary time in the conjugated Gaussian Mehler formula, with limits on smooth compact tests. The individual quadratic coefficients are $`O(|t|)`$. On $`B\times B`$ each of $`a_t-1`$ and $`\nabla_x a_t`$ admits a sum of products $`f_j(x)g_j(y)`$ with $`\sum_j\|f_j\|_\infty\|g_j\|_\infty=O(|t|)`$. Expand the exponential in powers of its quadratic monomials, bounding each coordinate by the ball radius. Multiplying the free kernel by such an amplitude costs at most this sum in operator norm by unitarity. A derivative on the free kernel itself adds $`i(x-y)/t`$, losing only the small factor. Therefore

```math
 \|U(t)-U_0(t)\|_{L^2(B)\to H^1(B)}\le C,\qquad
 \|U(t)\|_{L^2(B)\to H^1(B)}\le C/|t|
```

for short times, the latter by the same separated-product estimate.

Use $`(H-z)^{-1}=i\int_0^\infty e^{itz}U(t)\,dt`$. On $`(0,\delta)`$ replacing $`U`$ by $`U_0`$ costs $`O(1/\gamma)`$ in the indicated norm. Extending the resulting free integral to infinity costs $`O_\delta(e^{-\gamma\delta}/\gamma)`$, since the free localized kernel and derivative are bounded there. The integral identities hold initially in $`L^2`$. Comparisons at zero use the differentiated **difference**, which is integrable. The differentiated value of the remaining free integral is justified by its resolvent identity.

For the rest use $`p=\pi/\kappa`$, so $`U(p)`$ is reflection in the origin times $`e^{-3\pi i/2}`$ by the Hermite levels. Choose $`\delta\lt p/3`$. Away from $`\delta`$-neighborhoods of multiples of $`p`$, the localized kernel and derivative are bounded by Mehler's formula and this reflection identity. Near $`jp`$, $`j\ge1`$, the two half-intervals reduce, up to reflections and unit scalar factors, to

```math
 e^{-jp\gamma}\int_0^\delta e^{\pm iEs\mp\gamma s}\,U(\pm s)\,ds .
```

With the decaying weight these short integrals before the prefactor are uniformly bounded by comparison with the free resolvent as just proved, also for negative times by conjugation. Replacing the growing weight by the decaying one in the negative half costs at most $`C\delta\gamma e^{\gamma\delta}`$ before the prefactor, by $`|e^{\gamma s}-e^{-\gamma s}|\le2s\gamma e^{\gamma\delta}`$ and the short-time derivative bound. All contributions after the prefactors are summable and tend to zero in total. This proves the claim.

Thus $`I-V(H-z)^{-1}`$ on the ball is invertible for sufficiently large $`\gamma`$. Conjugation gives the same conclusion for large negative imaginary part. An eigenvalue $`\lambda`$ of the generator with $`z=3\kappa/2-\lambda`$ in that range would give $`(H-z)u=Vu`$ for a nonzero eigenfunction, hence $`Vu=0`$ by this localized inversion and then $`u=0`$. This proves the strip. The bounds above are uniform under the stated family restrictions. In particular the wave estimate uses a common simplex order depending on the support diameter and drift bound, then only finitely many common derivative bounds in its integrations by parts.

## An angular obstruction even at resonant spacings

For the specific cosine of azimuth in three dimensions, a failure of regular sampling in a comparison of stationary laws would require **infinitely many distinct pairs** in the spectral resonance condition at that same spacing. This statement gives a necessary condition, not an example of failure.

Suppose only finitely many pairs occur. On each nonresonant spectral block the scalar resolvent pole still disappears by the projection argument. On the finitely many remaining blocks subtract their contributions $`\ell(S_s E_q v)`$ from the time function. Each is a finite sum of $`s^j e^{\lambda s}`$ with exponents and degree bounds depending only on the two generators and the spacing. The residual scalar resolvent is entire, hence zero by the preceding growth proof using the initial vector with those projections subtracted. This gives exactly the finite-dimensional gap conclusion of the [free-space proof](frontier-grid-law.md#1-what-can-be-lost-when-sampling-a-gap).

The [angular argument](frontier-grid-law.md#2-which-angular-harmonics-can-carry-the-error) applies to these trap kernels as well. Here are details of the change at the axis. For one normalized transition over duration $`s`$ replace the final point $`X_s`$ by $`Y_u=e^{\kappa s}X_s`$ and time by $`u=(e^{2\kappa s}-1)/(2\kappa)`$. The new process has unit Brownian coefficient and time-dependent drift

```math
 \widetilde\beta(u,y)=(1+2\kappa u)^{-1/2}
 \beta((1+2\kappa u)^{-1/2}y).
```

All derivatives are bounded on bounded time intervals by compact support. The final angle is unchanged. For a fixed gap the bridge formula and its spatial derivative bounds hold with the drift at bridge fraction $`a`$ evaluated at time $`au`$. Thus the kernel and derivatives have Gaussian decay in $`e^{\kappa s}y-x`$ in the original coordinates. The stationary entrance density is Schwartz by applying one such transition to the stationary law with its Gaussian tail. Subsequent fixed positive durations preserve this smooth decay after any bounded multiplier. Future transitions likewise smooth bounded tests with bounded derivatives of every order.

For a varying gap, change final variables to the coordinates of $`Y_u`$ in the angular kernel integral, so the final smooth multiplier is evaluated at $`e^{-\kappa s}Y_u`$. The bridge amplitude at fixed displacement is still smooth and even in $`h=\sqrt u`$ near zero. The inserted time argument is $`ah^2`$ and replacing the bridge by its negative proves the parity. The new scaling of the multiplier is smooth in $`h^2`$ and preserves angles. Its derivatives cost only polynomial factors in coordinates, allowed by the same decay estimates. Therefore the integer-power coefficient calculation uses exactly the same quadrant integrals with the same parity and finite bounds on trigonometric degrees. Finally $`u=s+O(s^2)`$ is analytic, so any fixed integer-power coefficient in $`s`$ uses only even powers of $`h`$ and finitely many such integrals, separately for both models. Smoothness of the difference coefficients now removes all sufficiently high harmonics by the cited proof. Opening gaps successively and merging pairs of harmonics gives equality of the stationary continuous laws. Stationarity removes any need to change the initial observation time.

## Every spacing when the curl is odd

There is a class of compact perturbations with a positive answer for **every** constant gap. Assume in each model

```math
 (\nabla\times\beta)(-x)=-(\nabla\times\beta)(x).
```

This concerns the full three-component curl and includes any even perturbation. For example $`\beta(x)=\rho(|x|^2)(1,0,0)`$ with a nonconstant compactly supported smooth radial profile on the nonnegative axis can have nonzero horizontal curl. We show that for every $`a>0`$ only finitely many eigenvalues have $`|\mathrm{Im}\lambda|\ge a`$. For any fixed $`\Delta`$, each resonant pair contains at least one eigenvalue with $`|\mathrm{Im}\lambda|\ge\pi/\Delta`$. The strip bound then leaves only finitely many pairs. The angular argument above completes the result.

The proof below computes how a rapidly oscillating wave changes during two consecutive passages through the support of the perturbation. The first passage multiplies the wave amplitude by a factor given by a line integral of the drift. The second passage inverts that factor under the stated curl assumption.

### The two passages

Work in the conjugated coordinates of the strip estimate. By conjugation symmetry, the strip estimate and discreteness it suffices to rule out eigenvalues associated to $`z=E+i\gamma`$ as $`E\to+\infty`$ with $`0\lt a\le\gamma\le L_\beta`$. Write $`k=\sqrt{2E}`$ and let $`R_\pm`$ denote the free resolvents at $`E\pm i0`$, with kernels

```math
 \frac{e^{\pm ik|x-y|}}{2\pi|x-y|}.
```

As before we work with inputs and outputs on the ball $`B`$. Boundary values follow either from these kernels or from the localized wave formula. They have uniform gradient bounds and norm $`O(1/k)`$ without the gradient. Denote reflection $`f(x)\mapsto f(-x)`$ by $`P`$, set $`p=\pi/\kappa`$ and put $`w=e^{ipz-3\pi i/2}`$, so $`|w|\le e^{-pa}\lt 1`$. In localized norm from $`L^2`$ to $`H^1`$ we have

```math
 (H-z)^{-1}
 =R_++\sum_{j\ge1} w^j (R_+-R_-)P^j+o(1)
 =(R_+-wR_-P)(I-wP)^{-1}+o(1).
```

Indeed, decompose the time integral into neighborhoods of multiples of $`p`$ as in the strip proof. At zero replace the short positive-time integral by the free integral over all positive times with weight $`e^{itE}`$. At subsequent multiples use both the positive half and the negative half, giving respectively $`R_+`$ and $`-R_-`$ after extracting the common reflected phase. The approximation errors tend to zero in the indicated norm by the Riemann–Lebesgue lemma. In detail the short-time difference of propagators is integrable in that norm, and removing $`e^{\mp\gamma t}`$ there costs an integrand bounded by $`C|t|\cdot C/|t|`$. The free tail is integrable by the three-dimensional kernel bound $`O(|t|^{-3/2})`$ including its spatial derivative for large times. These comparisons justify the boundary values of the free integrals by first inserting a decaying exponential and then passing to the limit. The parts away from the multiples have integrable norm after the exponential weight. All these norm-valued integrands are continuous away from isolated endpoints and vary continuously with $`\gamma`$ in the integrable norm. Approximation by step functions proves the lemma uniformly on this compact family, and the geometric factors sum uniformly.

For any smooth real vector field $`c`$ supported strictly inside $`B`$ put

```math
 D_c^\pm=c\cdot\nabla R_\pm,\qquad
 S_c=(I-D_c^+)^{-1}(I-D_c^-).
```

The inverse and all displayed operators are uniformly bounded as $`k\to\infty`$ by the [localized wave estimate](frontier-grid-law.md#a-localized-resolvent-estimate). Since the scalar part of $`V`$ times either free resolvent tends to zero, we obtain on $`L^2(B)`$

```math
 (I-V(H-z)^{-1})(I-wP)
 =(I-D_\beta^+)(I-w S_\beta P)+o(1).
```

Set $`\beta^\#(x)=-\beta(-x)`$. Conjugating $`S_\beta`$ by $`P`$ gives $`S_{\beta^\#}`$. We will prove that $`I-w^2 S_\beta S_{\beta^\#}`$ has uniformly bounded inverse. Multiplication by $`I+w S_\beta P`$ then gives the needed uniform inverse for $`I-w S_\beta P`$, ruling out the eigenvalues as in the strip proof.

### From the ball to the sphere of directions

For a smooth scalar amplitude $`f(x,\nu)`$, $`\nu\in\mathbb S^2`$, define the operator on square-integrable functions of direction by

```math
 (L_f\psi)(x)=\frac{k}{2\pi}
 \int_{\mathbb S^2} e^{ikx\cdot\nu} f(x,\nu)\psi(\nu)\,d\nu,\qquad
 L=L_1,
```

using ordinary surface measure. On every fixed ball these operators are uniformly bounded to $`L^2`$. Indeed insert a smooth compact spatial cutoff equal to one on the ball. The kernel of the resulting operator composed with its adjoint in the order $`L_f^*L_f`$ has bound $`C_N k^2(1+k|\omega-\nu|)^{-N}`$ by spatial integration by parts. Its integrals in either angular variable are bounded for $`N>2`$, giving the assertion by the Schur test. In the following $`L^*`$ denotes the adjoint for output restricted to $`B`$.

The free kernels give $`R_+-R_-=(i/k)LL^*`$ by integrating over directions. Put $`v_c(x,\nu)=c(x)\cdot\nu`$. Differentiation therefore gives the exact factorization

```math
 S_c=I-A_cL^*,\qquad A_c=(I-D_c^+)^{-1} L_{v_c}.
```

Define

```math
 a_c(x,\nu)=
 \exp\left(-\int_{-\infty}^0 c(x+s\nu)\cdot\nu\,ds\right),\qquad
 f_c=v_c a_c .
```

We claim $`A_c=L_{f_c}+O(1/k)`$ in operator norm. To prove this take a smooth compact cutoff $`\chi`$ equal to one on a strictly larger concentric ball than $`B`$. Since $`\nu\cdot\nabla a_c=-f_c`$, direct differentiation gives

```math
 (H_0-E)L_{\chi(a_c-1)}
 =ik L_{f_c}-ik L_{(\nu\cdot\nabla\chi)(a_c-1)}
   -\tfrac12 L_{\Delta_{\rm space}(\chi(a_c-1))}.
```

Apply $`R_+`$ using a larger ball for the compact inputs. On the left this cancels $`H_0-E`$ by the fundamental solution identity on compactly supported smooth functions. Next apply $`c\cdot\nabla/(ik)`$ and restrict to $`B`$. The last term on the right contributes $`O(1/k)`$ by the localized gradient and amplitude bounds. The cutoff derivative term tends to zero faster than any power of $`k`$. Indeed with output $`x`$ in the support of $`c`$ and integration variable $`y`$ in the outer annulus its phase is

```math
 |x-y|+y\cdot\nu .
```

A stationary point in $`y`$ requires $`x=y+t\nu`$ for $`t>0`$. On the amplitude support, $`y-s\nu`$ belongs to the closed support of $`c`$ for some $`s\ge0`$ by the formula for $`a_c`$. Thus $`y`$ would lie between two points inside $`B`$, impossible. Compactness gives a uniform nonzero phase gradient, so repeated integration by parts proves the estimate even with spatial differentiation.

The left side after these operations is $`L_{f_c}-L_{v_c}+O(1/k)`$ by differentiating the plane wave. It follows that $`(I-D_c^+)L_{f_c}=L_{v_c}+O(1/k)`$, proving the claim by uniform inversion.

### Multiplying the directional operators

For smooth amplitudes supported strictly inside $`B`$ put

```math
 K_f=L^*L_f,\qquad
 Jf(x,\nu)=\int_{\mathbb R} f(x+s\nu,\nu)\,ds .
```

The following two rules hold in operator norm as $`k\to\infty`$,

```math
 K_f K_g=K_{f\,Jg}+O(1/k),\qquad
 Jf=0\ \Longrightarrow\ K_f=O(1/k).
```

Here are details. Write $`\widehat f(\eta,\nu)=\int e^{-ix\cdot\eta}f(x,\nu)\,dx`$. The kernel of $`K_f`$ at output $`\omega`$ and input $`\nu`$ is $`(k/2\pi)^2\widehat f(\eta,\nu)`$ for $`\eta=k(\omega-\nu)`$. If $`Jf=0`$ then $`\widehat f`$ vanishes for frequencies perpendicular to $`\nu`$. Since $`\eta\cdot\nu=-|\eta|^2/(2k)`$, the mean value bound in that component gives

```math
 |\widehat f(\eta,\nu)|\le C_N k^{-1}(1+|\eta|)^{-N}
```

for $`|\eta|\le k`$, using rapid decay of every derivative and the fact the perpendicular projection has comparable length there. For $`|\eta|>k`$ this follows directly by rapid decay. The Schur test proves the second rule.

For the product, integrate over the intermediate direction $`\xi`$. After removing the common factor $`(k/2\pi)^2`$ the kernel is

```math
 (k/2\pi)^2\int_{\mathbb S^2}
 \widehat f(\eta-k(\xi-\nu),\xi)
 \widehat g(k(\xi-\nu),\nu)\,d\xi .
```

Outside the cap $`\xi\cdot\nu>\sqrt{3}/2`$ this decays faster than any power of $`k`$ by the second factor. Inside the cap use $`u`$ equal to the perpendicular projection of $`k(\xi-\nu)`$ onto $`\nu^\perp`$. Then

```math
 k(\xi-\nu)=u+O(|u|^2/k),\quad
 \xi=\nu+O(|u|/k),\quad
 k^2 d\xi=(1+O(|u|^2/k^2))\,du .
```

The kernel after removing the common factor is consequently

```math
 \frac1{(2\pi)^2}\int_{\nu^\perp}
 \widehat f(\eta-u,\nu)\widehat g(u,\nu)\,du
 +O_N(k^{-1}(1+|\eta|)^{-N}).
```

Indeed along the interpolation between the two frequency arguments for the second factor, the perpendicular component remains $`u`$. This factor and its derivatives thus have arbitrary inverse power decay in $`1+|u|`$. Together the two factors retain arbitrary inverse power decay in $`1+|\eta|`$ by the triangle inequality. These bounds absorb all polynomial costs in the mean value estimates and also justify extending the integration from $`|u|\lt k/2`$ to the full plane. Fourier inversion on the plane identifies the main term with $`\widehat{f\,Jg}(\eta,\nu)`$. Restoring the common factor, the error is $`O(1/k)`$ in operator norm by the Schur test. This proves both rules.

Now $`Jf_c=1-\exp(-Jv_c)`$ by integrating $`-\nu\cdot\nabla a_c`$ along lines. The field $`\beta+\beta^\#`$ has zero curl by hypothesis, hence is the gradient of a smooth potential on three-space. The potential is constant outside the ball by connectedness there, so $`Jv_\beta+Jv_{\beta^\#}=0`$. Taking $`f=f_\beta`$, $`g=f_{\beta^\#}`$ gives

```math
 (1-Jf)(1-Jg)=1,\qquad
 J(f+g-f\,Jg)=0.
```

By the two rules and the amplitude estimate we obtain

```math
 (I-L^* A_\beta)(I-L^* A_{\beta^\#})
 =(I-K_f)(I-K_g)+O(1/k)=I+O(1/k).
```

Finally write $`S_\beta S_{\beta^\#}=I-C L^*`$, where
$`C=A_\beta+A_{\beta^\#}-A_\beta L^* A_{\beta^\#}`$ is uniformly bounded. The last display says $`L^*C=O(1/k)`$. Thus $`(CL^*)^2=O(1/k)`$, and

```math
 I-w^2 S_\beta S_{\beta^\#}=(1-w^2)I+w^2 C L^*
```

is uniformly invertible by multiplication by $`(1-w^2)I-w^2 C L^*`$ and $`|w|\le e^{-pa}\lt 1`$. This completes the proof.

## An explicit spacing bound from line integrals

The same calculation gives a sufficient sampling condition for **general** smooth compact perturbations. For each normalized model define the number

```math
 M_\beta=\frac{\kappa}{2\pi}
 \sup_{x\in\mathbb R^3,\ |\nu|=1}
 \left|\int_{\mathbb R}
  \big(\beta(x+s\nu)-\beta(-x-s\nu)\big)\cdot\nu\,ds\right|.
```

For the cosine of azimuth, **any** constant spacing $`\Delta`$ with

```math
 \Delta\max(M_{\beta_1}, M_{\beta_2})\lt \pi
```

separates distinct stationary continuous laws. Indeed we now prove that for every $`a>M_\beta`$ only finitely many eigenvalues have $`|\mathrm{Im}\lambda|\ge a`$. This leaves at most finitely many resonant pairs for those spacings by the same reasoning as above. Odd curl makes the line integrals zero.

Keep the notation of the two-passage proof and use $`a\le\gamma\le L_\beta`$. Without any symmetry assumption put $`h=f+g-f\,Jg`$ and $`q=Jv_\beta+Jv_{\beta^\#}`$. Then

```math
 L^*C=K_h+O(1/k),\qquad Jh=1-e^{-q},\qquad
 |w^2 e^{-q}|\le e^{-2p(a-M_\beta)}\lt 1 .
```

Put $`d=w^2/(1-w^2)`$ and define the smooth amplitude $`r=-d h/(1+d\,Jh)`$. Its support stays inside the same ball and its derivatives are uniformly bounded since $`1+d\,Jh=(1-w^2e^{-q})/(1-w^2)`$ stays away from zero. The product rules apply uniformly because they use only bounds on finitely many derivatives. In both orders the product of $`I+dL^*C`$ and $`I+K_r`$ equals $`I+O(1/k)`$. Indeed the first-order sum and product of amplitudes have total line integral $`d\,Jh+Jr+d\,(Jh)(Jr)=0`$. This proves uniform inversion on the sphere and thus on the ball by

```math
 (I+d C L^*)^{-1}=I-d C (I+d L^*C)^{-1} L^* .
```

Multiplying $`I+d C L^*`$ by $`1-w^2`$ gives the required $`I-w^2 S_\beta S_{\beta^\#}`$. The same eigenvalue exclusion proves the bound.

For example, if the normalized perturbation has support in a ball of radius $`R`$ about zero and $`\sup|\beta|\le B_0`$, then $`M_\beta\le2\kappa R B_0/\pi`$. These explicit inequalities are sufficient even for a whole collection of fields obeying common bounds. When restricted to models with nonzero horizontal curl a common measurable recovery rule for such a class follows as in the sparse schedule proof, using regular word moments directly. One can take the entire class satisfying the strict line-integral inequality for the chosen spacing. It is Borel since the supremum can be taken over a countable dense set of positions and directions by continuity.

## A sharp distinction for linear rotation

This comparison deliberately allows a noncompact perturbation. Take identical $`\kappa,\sigma>0`$, stationary starts and the two fields

```math
 b_1(x,y,z)=\omega(-y,x,0),\qquad
 b_2(x,y,z)=(\omega+2\pi/\Delta)(-y,x,0).
```

Assume $`\sin(\omega\Delta)\ne0`$. Observe at known strictly increasing times $`t_n=n\Delta+e_n`$ with $`e_n\to0`$. Write $`u_n=e_{n+1}-e_n`$. Then

- if $`\sum_n u_n^2\lt \infty`$, even the two infinite **full state** sample laws are mutually absolutely continuous,
- if $`\sum_n u_n^2=\infty`$, even the two infinite **signs of the angular readings** have mutually singular laws.

For a gap $`s=\Delta+u_n`$ write $`r=e^{-\kappa s}`$ and $`v=\sigma^2/(2\kappa)`$. The transition is Gaussian with mean $`r`$ times the present state rotated about the vertical axis through the model's rotation rate times $`s`$, and covariance $`v(1-r^2)I`$. The stationary covariance is $`vI`$ in both models. In particular with $`e_n=0`$ the full state sample laws are identical.

The two conditional laws have the same covariance. Half the expected squared distance between their means divided by $`v(1-r^2)`$ is the mean conditional relative entropy in either direction, by the Gaussian log density. It equals

```math
 \frac{2r^2}{1-r^2}\left(1-\cos(2\pi u_n/\Delta)\right).
```

This is bounded by $`C u_n^2`$ since all gaps are bounded below. Summing the log likelihood increments bounds both finite-record relative entropies uniformly if the sum of squares is finite. Thus each likelihood ratio martingale $`L_N`$ is uniformly integrable under its reference measure, since $`\sup_N\mathbb E[L_N\log L_N]\lt \infty`$ and $`x\log x`$ is bounded below. Its limit gives a density on the entire sequence, by agreement on all finite cylinders. Using both directions proves equivalence. In particular no error-free decision from one sequence is possible in that case.

For the converse use $`Z_n=\mathrm{sgn}(H_{t_n})\mathrm{sgn}(H_{t_{n+1}})`$. This only compares the signs of the first coordinates. Its mean at rotation rate $`w`$ is

```math
 m_w(s)=\frac{2}{\pi}\arcsin(r\cos(ws)).
```

Indeed a pair of standardized normal variables of correlation $`q`$ can be written as projections of the same isotropic planar Gaussian on two directions separated by $`\arccos q`$. Their signs differ with probability $`\arccos(q)/\pi`$ by uniform direction. Set $`d_n=m_{\omega+2\pi/\Delta}(s)-m_\omega(s)`$. The two functions agree at $`s=\Delta`$ and their first derivatives there differ by

```math
 \frac{-4e^{-\kappa\Delta}\sin(\omega\Delta)}
 {\Delta\sqrt{1-e^{-2\kappa\Delta}\cos^2(\omega\Delta)}}\ne0 .
```

Consequently $`D_N=\sum_{n\le N}d_n^2`$ diverges when the sum of squared gap changes does. Take the weighted statistic

```math
 A_N=\sum_{n\le N}d_n\left(Z_n-\frac{m_{\omega+2\pi/\Delta}(t_{n+1}-t_n)+m_\omega(t_{n+1}-t_n)}2\right).
```

Its two means are $`-D_N/2`$ and $`D_N/2`$. Its variance is at most $`C D_N`$ since covariances decay exponentially in index separation. Here the homogeneous rotation commutes with the free trap, acting unitarily on the invariant Gaussian space, so the centered transition norm at time $`t`$ is at most $`e^{-\kappa t}`$ by the Hermite expansion. The earlier block covariance argument applies, and $`2|d_i d_j|\le d_i^2+d_j^2`$ gives the variance bound. At the first indices with $`D_N\ge k^2`$, Chebyshev and Borel–Cantelli give almost-sure convergence of $`A_N/D_N`$ to the corresponding signed half. These two limits prove singularity.

For example, delay only the square-numbered ticks $`n=j^2`$ by $`d/j^\alpha`$, $`0\lt d\lt \Delta/2`$, $`\alpha>0`$. In this pair the sampled signs suffice for $`\alpha\le1/2`$, while even the sampled state leaves uncertainty for $`\alpha>1/2`$. The restriction on $`\sin(\omega\Delta)`$ matters for the first-order sign test. These linear fields lie outside the compact perturbation class, so this comparison does not establish a failure of exact regular sampling in that class.

## Scope and related work

The use of line integrals in the high-energy calculation has a precedent in [Bulger and Pushnitski on magnetic scattering](https://arxiv.org/abs/1208.4230). The additional step here combines two passages of a confined oscillator with a real drift and compares the resulting spectral bound with the sampling frequency.

Spectral aliasing and its relation to the logarithm of the time-step operator are longstanding themes. See [system aliasing for matrix exponentials](https://arxiv.org/abs/1605.06973) and [sampling criteria for deterministic nonlinear dynamics](https://arxiv.org/abs/2204.14021). Here the clock is applied to a partially observed diffusion and the information comes from repeated stationary observation patterns. The analytic continuation and derivative recovery steps require exact limits. Our proofs do not give stable reconstruction from a fixed amount of data, nor establish historical priority.
