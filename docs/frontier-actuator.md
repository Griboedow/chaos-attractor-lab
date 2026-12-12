# Can one fixed actuator identify an unknown three-dimensional drift?

[Five questions](frontier-observability.md) · [Passive rotation theorem](frontier-noise-loops.md) · [Earlier intervention thresholds](frontier-pulses.md) · [Algebra checks](../research/frontier/actuator.py)

Fix a small vector that moves a particle sideways and vertically at the same time. Allow copies of just that displacement and its negative. The observer sees the cosine of azimuth. With isotropic noise of **one** positive, even unknown, intensity, the exact controlled recording laws identify the entire compactly supported velocity field and the initial distribution up to a common vertical translation. The field need not rotate consistently. It need not have any symmetry or hyperbolicity.

The only exception is a field with identically zero horizontal component. Then the height evolution can be changed arbitrarily without affecting this experiment.

## Precise statement

Work in $`\mathbb R^3`$ with a smooth compactly supported drift $`b`$. Between pulses the state obeys

```math
 dX_t=b(X_t)\,dt+\sigma\,dB_t,\qquad
 X_0\sim\mu,\qquad H(x,y,z)=x/\sqrt{x^2+y^2}.
```

Here $`\sigma>0`$, $`B`$ is standard Brownian motion independent of the initial state, and $`\mu`$ is a compactly supported probability. The sensor can be assigned any fixed value on the vertical axis. Use positive observation times. The known actuator adds $`v=(0,a,c)`$ or $`-v`$, where $`ac\ne0`$. Times and signs are chosen in advance. The clock and both components of the pulse are calibrated in common units.

**Theorem.** Suppose for some $`T>0`$ that for every finite pulse schedule in $`(0,T)`$ the two models agree on every joint law of at most **six scalar readings** in this interval. All event times can be required to be distinct. Then $`\sigma_1=\sigma_2`$. If either horizontal drift is nonzero somewhere, there is a real $`d`$ such that, writing $`F(p)=p+(0,0,d)`$,

```math
 b_2(Fp)=b_1(p),\qquad \mu_2=F_*\mu_1 .
```

Conversely these relations preserve all the controlled laws by translation of the process. If both horizontal drifts vanish, only the horizontal initial law and the noise strength are identifiable, since the horizontal equation is then closed and free.

In particular, two compact deterministic attractors carrying full-support starting laws that are not translates can never agree on this family of experiments when some horizontal drift is present. If a deterministic scalar delay map has full local rank, there must be horizontal motion somewhere. This rules out absolute indistinguishability for this actuator and these experiments. It makes no claim for every restricted actuator.

**Information budget.** The conclusion concerns exact distributions, with no bound on repetitions. It implies existence of a single finite distinguishing schedule for each inequivalent pair. There is no uniform pulse budget in the argument. Although each fixed pulse can be as small as desired, the accumulated displacement in the proof is unbounded across schedules. The result uses global motion after an excursion, with no stopping at a neighborhood boundary.

## 1. Recover a horizontal law without extra readings

Write $`p=(q,z)`$ and $`q=(x,y)`$. Query the sensor, add $`v`$ twice, querying after each addition, then undo both additions. Use distinct event times tending to the same positive time. Almost surely $`x\ne0`$ at this time, since bounded drift gives absolute continuity relative to Brownian motion on positive intervals by [Girsanov's theorem](https://math.stanford.edu/~ryzhik/STANFORD/STANF227-11/notes227-09.pdf). Thus the limit is valid by continuity between pulses. If the three readings are $`h_j`$ then

```math
 r_j=h_j^{-2}-1=(y+ja)^2/x^2,\qquad
 x=\mathrm{sign}(h_0)\sqrt{\frac{2a^2}{r_2-2r_1+r_0}},
 \qquad y=\frac{x^2(r_1-r_0)-a^2}{2a}.
```

For **laws**, even one reading per position suffices if we compare many schedules. Add $`n`$ copies of the signed pulse with positive second component just before a query and undo them just afterwards. Write $`R=n|a|`$. Raising the rescaled reading to a positive integer power $`l`$ gives

```math
 (R H(x,y+R,z))^l=x^l
 \left(1+2y/R+(x^2+y^2)/R^2\right)^{-l/2}.
```

Its coefficient at $`R^{-j}`$ is

```math
 (-1)^j\binom{l+j-1}{j}x^l y^j
  +\sum_{1\le i\le j/2}c_{ilj} x^{l+2i} y^{j-2i}.
```

Indeed first factor out $`(1+y/R)^{-l}`$ and then expand the remaining power in $`x^2/(R+y)^2`$. At any fixed list of query times the state vector before these temporary probes has Gaussian tails, by the compact initial support, bounded drift and fixed other pulses. Thus the expansion works under expectation to every finite order. On $`|q|\le R/4`$ the Taylor remainder through order $`j`$ is bounded by $`C|x|^l(|q|/R)^{j+1}`$. Outside this region the original power is bounded by $`R^l`$ and the integrated tail is smaller than every inverse power, even with other fixed polynomial weights.

Take successive asymptotic coefficients at each query time, with independent choices of $`n`$ and $`l`$. All these products of coefficients have equal expectations. Triangular elimination in the powers of $`y`$ gives every joint monomial with a positive power of $`x`$ at each time. This determines all moments of the joint horizontal law weighted by the product of the squared first coordinates. Its Gaussian tails make its Laplace transform entire, so its moments determine the measure by Fourier uniqueness. Divide out the weight, nonzero almost surely at the chosen positive times. We have therefore obtained joint laws of up to **six** horizontal positions, interspersed with arbitrary finite strings of pulses. The second moment of a horizontal coordinate increment over an unforced interval of length $`s`$, divided by $`s`$, tends to $`\sigma^2`$ by boundedness of the drift. This identifies the noise strength.

We may work over arbitrary positive horizons. For each fixed finite word of events, expectations of products of bounded functions of the readings are real analytic in the strictly positive time gaps. Use the [heat expansion](frontier-noise.md#can-exact-agreement-recur-at-other-strengths) on each gap. Fixed translations between factors have norm one on bounded functions. Equality on the open simplex of total duration less than $`T`$ extends to the positive orthant. This continuation can be performed before any limiting operation.

## 2. Add free heat and two new multipliers

Use backward operators on functions of the starting point. Put $`D=\sigma^2/2`$ and let $`P_t`$ and $`Q_t`$ denote the semigroups for $`L=D\Delta+b\cdot\nabla`$ and $`L_0=D\Delta`$. An experiment evaluates the initial expectation of an operator word acting on $`1`$. Its letters are $`P_t`$, translations $`S^k f(p)=f(p+kv)`$ for integers $`k`$, and multiplication $`M_g`$ by any bounded smooth horizontal function $`g(q)`$ with bounded derivatives. Count only horizontal multiplications. This is just the Markov property. Zero gaps can be taken as limits.

We can also insert $`Q_t`$ at no reading cost. Replace it by $`S^n P_t S^{-n}`$ and let $`n`$ tend to infinity. The drift on this segment becomes $`b(p+nv)`$. Couple to free Brownian motion. On any finite time interval the free path is bounded almost surely, so for large enough $`n`$ it never meets the shifted compact support. Bounded convergence works in every finite word, inserting the free intervals one at a time.

The first two components $`b_i`$ of the drift now give additional multiplication operators at a cost of one horizontal observation each. Take $`g(q)=q_i`$ on a disk containing the horizontal projections of both supports and cut it off smoothly outside a larger disk. With $`[A,B]=AB-BA`$,

```math
 M_{b_i}=[L-L_0,M_g]
   =\lim_{s\downarrow0}\frac{[P_s-Q_s,M_g]}{s}.
```

One can choose a disk for the pair being compared. This is a uniqueness proof and does not require the experimenter to be given the supports.

Here the limit on smooth functions with bounded derivatives is uniform by the iterated Itô formula. These functions are preserved by both semigroups over finite times, by differentiating the integral equation with respect to the start and using bounded derivatives of the drift. In a word take the limits from right to left, holding the remaining difference quotients fixed. This proves equality of all indicated quantities with the assigned costs, including words with several of the new multipliers. Each model uses its own $`b_i`$ in the same formal word.

Finally if the resulting terminal function $`w`$ is integrable, prepend $`Q_t`$, multiply the expectation by $`(4\pi Dt)^{3/2}`$ and let $`t\to\infty`$. This recovers $`\int w(p)\,dp`$, since the normalized initial heat density converges pointwise to one and is bounded by one. Perform this limit **after** the other word operations. We have removed the unknown starting law from these tests.

## 3. A dense set of tests in the invisible coordinate

For the moment suppose model 1 has a nonzero horizontal component. Use the same index $`i`$ in both models. Write $`K_t`$ for the one-dimensional free heat semigroup of diffusivity $`D`$, and $`G_t`$ for the two-dimensional Gaussian kernel. Consider test functions of the form

```math
 u=M_\alpha Q_t S^k M_\rho M_{b_i}1,\qquad
 k\in\{0,1\},\quad t>0,\quad
 \alpha,\rho\in C_c^\infty(\mathbb R^2).
```

Each test costs at most three horizontal readings. For any two tests the data determine their Lebesgue inner product. Indeed place the adjoint of the first operator word on the left of the second, using conjugate multipliers, reversed translations and the self-adjoint heat operator. The leftmost multiplier is compactly supported in all coordinates, so the preceding integration procedure applies.

Take $`\rho`$ approaching a point mass at a fixed horizontal position $`q_0`$. Let $`v_h=(0,a)`$ and $`f(z)=b_i(q_0,z)`$. The tests converge in $`L^2(\mathbb R^3)`$ to

```math
 \alpha(q)G_t(q+kv_h-q_0)(K_t f)(z+kc).
```

This follows by continuity of the integrand as an $`L^2`$-valued function of the horizontal integration variable. The Gaussian factor is strictly positive and the same in both models. Absorb its reciprocal into $`\alpha`$ on any compact set. Thus the Gram matrices agree for the product tests

```math
 \alpha(q)(K_t f)(z+kc).
```

Choose $`q_0`$ with $`f_1\ne0`$ in model 1. The equality of norms implies $`f_2\ne0`$ as well. This already rules out a purely vertical competitor.

For any nonzero smooth compactly supported real $`f`$, the height factors above span a dense subspace of $`L^2(\mathbb R)`$. Its Fourier transform $`\widehat f(\xi)=\int e^{-iz\xi}f(z)\,dz`$ is entire and nonzero almost everywhere on the real axis. If $`g`$ is orthogonal to the span, for $`k=0,1`$ we have

```math
 \int e^{-Dt\xi^2} e^{ikc\xi}
 \overline{\widehat g(\xi)}\,\widehat f(\xi)\,d\xi=0
 \qquad(t>0).
```

The product is integrable. Uniqueness of Laplace transforms in $`\xi^2`$ separates the pairs $`\pm\xi`$ up to null sets. For example, take positive integer times and the zero-time limit and use polynomial approximation in $`e^{-D\xi^2}`$.

At each positive frequency the two resulting equations have determinant $`-2i\sin(c\xi)`$. Its exceptional set is countable. Thus $`\widehat g=0`$ almost everywhere.

## 4. The only possible change of height is a translation

The equal Gram matrices and density produce a unitary $`U=I\otimes V`$ taking every product test of model 1 to its counterpart in model 2. Indeed define $`V`$ first on linear combinations of the height factors for the chosen $`q_0`$ and extend by isometry. The same correspondence for the original tests and every other horizontal profile follows by taking inner products against the dense chosen family.

The Fourier representation of $`V`$ is multiplication by a single phase

```math
 m(\xi)=\widehat f_2(\xi)/\widehat f_1(\xi).
```

Indeed this is true on all the generators, including the translated ones. On every $`L^2`$ limit pass to a common almost-everywhere convergent subsequence of both input and output transforms. Unitarity gives $`|m|=1`$ almost everywhere.

The same word argument gives $`\langle u,M_{b_i}w\rangle`$ for every pair of tests within the same six-reading budget. Combine the two adjacent horizontal factors $`\overline\alpha`$ and $`\alpha'`$ on opposite sides of the inserted multiplier into one before applying the commutator limit. This works since all three are multiplication operators. Hence $`UM_{b_{1,i}}=M_{b_{2,i}}U`$ by boundedness. Restrict to the chosen horizontal position by taking horizontal matrix elements localized there. The profiles are norm-continuous in position as bounded multiplication operators. This yields $`VM_{f_1}=M_{f_2}V`$. In Fourier variables the corresponding integral kernels therefore agree,

```math
 m(\xi)\widehat f_1(\xi-\eta)=
 \widehat f_2(\xi-\eta)m(\eta)
 \quad\text{for almost all }(\xi,\eta).
```

Here kernel equality follows by testing on bounded frequency rectangles, where both kernels are square integrable. Cancel $`\widehat f_1`$ off a null set. The result is $`m(s+t)=m(s)m(t)`$ almost everywhere. To see the precise implication choose a compactly supported smooth $`\psi`$ with $`\int m(t)\psi(t)\,dt=1`$. The smooth function $`\int m(s+t)\psi(t)\,dt`$ equals $`m(s)`$ almost everywhere. Its continuous representative obeys the identity everywhere, and differentiation at zero gives $`m(s)=e^{-ids}`$ for a real $`d`$. Thus $`Uu(q,z)=u(q,z-d)`$.

## 5. Recover the vertical drift and the starting law

Using the data with the original evolution between test words gives equality of $`\langle u,P_t w\rangle`$ across models. Both semigroups are bounded on Lebesgue $`L^2`$. Indeed the stochastic flow for each Brownian path is a diffeomorphism, obtained by solving a smooth time-dependent ODE after subtracting the Brownian path. The inverse Jacobian determinant is bounded by $`e^{t\|\mathrm{div} b\|_\infty}`$. Change variables and use Jensen's inequality. Density now gives

```math
 U P_t^{(1)}=P_t^{(2)} U .
```

On smooth compactly supported functions the equality holds pointwise by continuity. Differentiate at time zero. Translation preserves the Laplacian and the test gradients can be chosen arbitrarily, so all three drift components agree under the translation.

For any $`s>0`$, prepend $`Q_s`$ directly to each test, with no long-time rescaling. This compares their integrals against the heat-smoothed initial laws. These densities belong to $`L^2`$, so density identifies them up to the same translation. Let $`s`$ decrease to zero to obtain the initial-law claim.

The words with an intervening evolution use at most six horizontal multiplications. Taking linear combinations, derivatives or limits never adds to the length of an individual experimental word. The moment argument in Step 1 charges one scalar reading per horizontal multiplication. We make no minimality claim for six.

## Clocked version with a single event per tick

In the same compact-support setting, fix **any** spacing $`\Delta>0`$. At each positive tick permit just one of four actions. Read the angle, apply $`+v`$, apply $`-v`$, or wait. If all finite discrete protocols agree in law, the same classification holds. More precisely, for a target word of $`n`$ readings and $`k`$ individual pulses at continuous times, it suffices to compare grid protocols with exactly those pulses in that order and at most $`n+3(n+k)`$ readings. The grid horizon is unrestricted.

Here is how to handle the pulses, where simply invoking the passive result for an unforced path would be insufficient. Work with expectations of bounded continuous products. Vary one strictly positive gap between consecutive events, or the initial gap from time zero. Fix all other gaps for the moment. On the grid, insert three auxiliary readings in that gap, leaving a buffer of $`\Delta`$ at either end. The two gaps between the auxiliaries are initially arbitrary positive integer multiples of $`\Delta`$.

Use the [angular lemma and left-to-right argument](frontier-grid-law.md#3-recovering-all-products-of-readings) on these two internal gaps. The buffers guarantee the hypotheses at both ends even if a pulse or a measurement occurs on the far side of the buffer. A positive-time transition turns the incoming measure with all polynomial moments into a rapidly decreasing smooth density, by the Gaussian derivative bounds. Bounded multipliers and translations preserve the moment condition, and the outgoing buffer smooths every bounded test with bounded derivatives of every positive order after smoothing. The first auxiliary reading can restrict itself to high cosine modes to free the first gap. Then restrict the second to high modes to free the second gap, leaving the last test unrestricted.

Take the third test equal to one, let the first internal gap tend to zero and keep the sum of the internal gaps fixed and positive. The identity

```math
 1=2\cos^2(m\theta)-\cos(2m\theta)
```

removes the first two auxiliary factors, using any sufficiently high integer $`m`$. For the single $`2m`$ term simply use a constant second test and let the first internal gap vary, leaving the other at a grid value. This last argument directly works for total internal length greater than $`\Delta`$, which suffices. Thus equality for the original word holds for every length of the chosen gap greater than $`3\Delta`$. By the analyticity in Step 1 it holds for every strictly positive length.

Apply this argument by induction on the number of gaps allowed arbitrary lengths. In the induction step the auxiliaries replace the chosen still-clocked gap by four clocked gaps, so all previously freed gaps are admissible by the preceding step. The cost is at most three new readings per freed original gap. No two events need occur at one grid tick. Taking limits after all gaps are free recovers precisely the experiments used above. This reduction need not preserve the number of readings at six on the grid.

## Why the restrictions matter

- Without vertical motion of the actuator, reflecting height in the model and in its initial distribution keeps the data unchanged. The determinant in Step 3 vanishes identically.
- Without the horizontal calibration in Step 1, the three-angle inverse is unavailable. The [passive result](frontier-noise-loops.md) imposes an orientation condition and has additional ambiguities.
- A nonzero horizontal field **with compact support in height** supplies an entire Fourier transform for one test. Dropping compact support allows a horizontal subsystem independent of height and a completely invisible vertical dynamics.
- At positive noise the proof can use remote excursions of extremely small probability. No stable inversion estimate follows from taking a reciprocal of a Gaussian or continuing a distribution analytically.

[Van Handel](https://arxiv.org/abs/0708.3412) treats observability and filtering, and [Albeverio and Marinelli](https://doi.org/10.1016/j.spa.2005.04.008) reconstruct drifts using spatially restricted transition data. The phase relation used here is related to [uniqueness from higher-order autocorrelations](https://doi.org/10.1364/JOSAA.9.000388). The present proof obtains the inner products, the extra multiplication and the translations from one controlled scalar sensor. Run [actuator.py](../research/frontier/actuator.py) to check the inverse, the moment expansion, the commutator and a finite version of the phase argument.
