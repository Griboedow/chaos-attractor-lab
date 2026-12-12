# Can weak physical noise reveal a hidden attractor?

[Observation studies](frontier-hidden.md) · [Rotating drifts](frontier-noise-loops.md) · [Local identification](frontier-noise-rigidity.md) · [Seven-sheet geometry](frontier-three.md) · [Finite checks](../research/frontier/noise.py)

Two three-dimensional attractors have exactly the same deterministic scalar recordings. Introduce weak isotropic Brownian noise **into the motion** and the scalar record acquires a second source of information. Its local fluctuations measure distance from the sensor axis. For the point and line examples this breaks the ambiguity even if the strength of the noise is unknown.

There is a distinction between the probability law of a recording and one realization of it. One can identify a model from the exact law on an arbitrarily short interval and still have positive error with a single record lasting forever. Both statements can hold for the very same two starting points.

## Which experiment gives which conclusion?

The [thin hyperbolic pair](frontier-plykin.md) and [pair of solids](frontier-solid.md) use a common angle measurement. The deterministic stationary measures below are the projections of their specified full-support ergodic law on the regular cover. We use these measures as **initial** distributions when adding noise. They need not be stationary for the new stochastic equations.

| Experiment | What is given | Conclusion |
| --- | --- | --- |
| Deterministic angle, including all times | Either specified law | Identical signal laws |
| Independent errors added to the readings | Same error law in both models | Identical laws still |
| Isotropic state noise, arbitrary allowed angle placements | Specified initial laws, unknown positive noise strengths tending to zero, vanishing sampling mesh, growing duration | Total variation tends to one at any relative rates |
| Global isotropic state noise, arbitrary allowed angle placements | Specified initial laws, two unknown positive strengths | At most finitely many pairs of strengths can give equal laws on any initial interval of positive length |
| Global isotropic state noise, [strictly rotating fields](frontier-noise-loops.md) cut off in the attracting neighborhoods | Arbitrary starting laws on the attractors, strengths positive and possibly different | Different laws on **every** positive initial interval, with no genericity requirement |
| Isotropic state noise, generic radial placements | Full-support initial laws on the two attractors, strengths positive and possibly different | Different laws on **every** positive time interval starting at zero |
| Isotropic state noise, unknown drift satisfying the [global conditions](frontier-noise-rigidity.md#experiment-and-hypotheses) | Exact short-time scalar law, unknown positive strength and compact initial law in the active domain | Entire drift, initial law and noise strength determined up to specified similarities |
| One infinite noisy recording, compactly supported drifts | Same starting horizontal coordinates in noise units up to reflection | No error-free decision, even if the two laws differ |
| Spatially adapted noise lifted from the common base | Same base diffusion and initial base law | Exact agreement at all strengths up to the common exit |

The weak-noise result assumes a known common deterministic base and ideal scalar sampling. The last row uses a different physical covariance. The conclusions for independent measurement errors and state noise refer to separate experiments.

## An angular sensor becomes a radial measurement

Use $`r=\sqrt{x^2+y^2}`$ and let $`B`$ be standard Brownian motion in ordinary three-space. With $`b`$ a smooth compactly supported field, write

```math
 dP_t=b(P_t)\,dt+\sigma\,dB_t,\qquad
 H_t=h(P_t),\quad h(x,y,z)=x/r .
```

Assume compact initial support away from the axis, independent of $`B`$. For $`\sigma>0`$ paths avoid the axis almost surely, as proved in the [rigidity article](frontier-noise-rigidity.md#experiment-and-hypotheses). By Itô's formula the quadratic variation of the measured path satisfies

```math
 \frac{d[H]_t}{dt}
 =\sigma^2 |\nabla h(P_t)|^2
 =\sigma^2\,\frac{1-H_t^2}{r(P_t)^2}.
```

This derivative is continuous. Quadratic variation is observable from an exact continuous record, for example along dyadic partitions by localization on compact sets away from the axis. Indeed for bounded coefficients the squared-increment sums for the martingale part differ from its integrated variance by a martingale with expected squared maximum of order the mesh, by Itô isometry and the maximal inequality. The finite-variation part contributes a quantity tending to zero by Cauchy–Schwarz. The dyadic bounds are summable for every fixed error tolerance.

At any strictly positive fixed time, $`y\ne0`$ almost surely. Therefore the exact record determines $`r/\sigma`$ at all positive rational times simultaneously and by continuity along the whole path, including the initial point. It also determines $`(x/\sigma,|y|/\sigma)`$. This is a pathwise statement. The [stronger recovery of an unknown field](frontier-noise-rigidity.md) uses joint probability laws.

## A deterministic obstruction to matching radii

Use either seven-sheet pair in its angle placement. Write $`K`$ for the common observed attractor and $`A_P,A_L`$ for its point and line covers. At a given base state, the physical azimuth is identical on every sheet of both systems. We use the placements with strictly positive angular speed, available by keeping the phase correction sufficiently small in $`C^1`$. The seven readings at times $`i/13`$, $`0\le i\le6`$, embed the common base in a neighborhood of the observed set, with the boundary interpretation of the solid construction. Six readings at $`i/5`$ can be used when the [explicit design](frontier-solid.md#six-angle-readings-or-five-scalar-readings) is used instead. All these conditions persist under the radial changes of placement in the rigidity article since they preserve the exact angle along each deterministic trajectory.

For an unperturbed trajectory $`P^0`$ define its normalized integrated variance by

```math
 A(t)=\int_0^t|\nabla h(P_s^0)|^2\,ds,\qquad
 I(t)=A(t)/A(1).
```

The denominator is positive and uniformly bounded below on either compact attractor by strict angular motion and continuity.

**Lemma.** For almost every point start under the specified deterministic law there is no line start anywhere on the other attractor with the same pair of functions $`(H^0,I)`$ for all positive times. The converse holds as well.

**Proof.** Equal angles as readings force the same base trajectory by delay recovery. Equality of $`I`$ then implies that the two radii are proportional by one fixed positive constant throughout the trajectory. Differentiate and cancel $`1-(H^0)^2`$ wherever it is positive, then use continuity at the isolated extrema.

The regular cover has a full-support ergodic invariant probability. Its typical points have dense positive trajectories by the ergodic theorem on a countable open basis. A point start typical for its projected law admits such a lift, and all its lifts are dense since deck transformations commute with time. A frame on the regular cover labels both fibers by the points and lines of the Fano plane. Once the labels of two starts are chosen in one frame, flowing the frame keeps the labels fixed. A proportionality along the dense lifted trajectory therefore holds, with the same constant, at **every** regular frame by continuity.

Changing the frame runs through the orbit of the label pair under $`\mathrm{GL}(3,2)`$. The two possible orbits are incidence and nonincidence, by choosing bases adapted to a point and a plane in binary three-space. In either orbit, any two points have a common line neighbor. In the first graph the line is their span. In the second graph two of the seven lines avoid both points, since the two sets of three incident lines overlap in one. Each line also has a point neighbor. Thus proportionality on one orbit forces the radius to be constant over all seven point labels at each base state. The same holds for the lines.

All seven points on a fiber now share their two horizontal coordinates. Their heights are distinct by embeddedness. Sorting by height defines seven continuous sections of the covering, since the strict order persists in a covering chart. Each section is relatively open and closed in the total space, which contradicts connectedness. This proves the lemma.

## Discrete sampling at arbitrarily weak noise

Total variation distance between two probability measures is the supremum of the absolute difference of their probabilities of one event, with maximum one. For equal prior odds the smallest classification error is half of one minus that distance.

**Theorem.** In both seven-sheet examples let $`\sigma_{P,n},\sigma_{L,n}>0`$ tend to zero. Sample on any common deterministic time grids beginning at zero whose final times tend to infinity and whose mesh tends to zero on every fixed finite initial interval. Use the specified initial laws. The total variation distance of the two scalar sample-vector laws tends to one. **No comparison of the two noise strengths or rate relation between sampling, duration and noise is required.** The conclusion is unchanged by stopping on exit from fixed neighborhoods of the attractors or by arbitrary smooth extensions of the equations and measurements outside such neighborhoods giving global solutions.

The key is to remove deterministic motion before estimating fluctuations. A raw sum of squared increments would also count the smooth motion of the noiseless signal, which can dominate the physical noise at coarse sampling relative to $`\sigma`$.

**Step 1. Fit the common motion.** Work on any fixed time interval $`[0,T]`$ with $`T>1`$. All probabilistic estimates below are on this interval, using the strength $`\sigma`$ of whichever model generated the data. For estimates only, couple the noisy and noiseless solutions from the same start. Bounded drift derivatives and Grönwall give

```math
 \sup_{t\le T}|P_t^\sigma-P_t^0|=O_{\mathbb P}(\sigma).
```

Here $`O_{\mathbb P}(\sigma)`$ denotes boundedness in probability after division by $`\sigma`$. With probability tending to one the whole path stays in a fixed compact neighborhood away from the axis. We can work with bounded smooth cutoffs of the sensor there. For stopped or extended experiments the same coupling up to first exit has probability tending to one of lasting throughout this fixed interval.

Take the grid times nearest the prescribed embedding times. The deterministic delay maps at those **actual** times retain a common Lipschitz bound for the inverse on $`K`$. Indeed the maps converge in $`C^1`$ in a neighborhood of the compact set. Full rank yields a uniform local lower bound for distances in finitely many small charts by projecting onto three independent components and comparing with the derivative at the chart center. Pairs away from the diagonal have a positive separation by compactness and injectivity. This also works for the thin set by restriction from its ambient charts.

Choose a base state $`\widehat q`$ minimizing the Euclidean discrepancy of the deterministic delay vector and the measured one. A measurable minimizer can be obtained by nested finite compact covers of $`K`$ of decreasing mesh, at each step retaining the first child on which the same minimum is attained. If $`q_0`$ is the true initial base state, the triangle inequality and inverse bound give

```math
 \mathrm{dist}(\widehat q,q_0)=O_{\mathbb P}(\sigma).
```

The procedure uses the same base model for both hypotheses. Write $`g(q,t)`$ for its deterministic scalar output from $`q`$. Its time derivative is uniformly Lipschitz in $`q`$ on any fixed finite interval.

**Step 2. Estimate integrated variance from residuals.** At the grid points use residuals $`H_t^\sigma-g(\widehat q,t)`$. Divide the cumulative sum of their squared increments by the same sum up to time one, using linear interpolation of cumulative sums and an arbitrary convention for a zero denominator. This estimator never uses $`\sigma`$.

For the proof divide the residual by $`\sigma`$. Up to an irrelevant initial constant its increments are those of

```math
 M_t+\int_0^t a_s\,ds,\qquad
 M_t=\int_0^t\nabla h(P_s^\sigma)\cdot dB_s,\qquad
 a_s=\frac{(b\cdot\nabla h+\sigma^2\Delta h/2)(P_s^\sigma)
                -\partial_s g(\widehat q,s)}{\sigma}.
```

Here and below use bounded smooth cutoffs when needed, as in Step 1. We have $`\sup|a_s|=O_{\mathbb P}(1)`$ because $`\partial_s g(q_0,s)=(b\cdot\nabla h)(P_s^0)`$. The fit can use future data. The integral with $`a_s`$ is an ordinary time integral and no adaptedness of the fit is required.

For mesh $`\delta`$, the sum of squared increments of the time integral is at most $`T\delta\sup|a_s|^2`$. The martingale squared increments have cumulative sums differing from $`\int_0^t|\nabla h(P_s^\sigma)|^2ds`$ at grid times by $`O_{\mathbb P}(\sqrt\delta)`$ uniformly. Indeed the error at the nodes is the martingale obtained by integrating $`2(M_s-M_{t_i})\,dM_s`$ on each grid interval starting at $`t_i`$. Its final second moment is bounded by a constant times $`T\delta`$ by Itô isometry, and the maximal inequality applies. Cauchy–Schwarz bounds the cross term by $`O_{\mathbb P}(\sqrt\delta)`$ too.

The integrated variance differs uniformly from $`A(t)`$ by $`O_{\mathbb P}(\sigma)`$. Interpolation adds at most a constant times the mesh to the integral comparison. Thus the normalized estimator converges uniformly in probability to $`I`$ on this interval. More precisely its uniform error is $`O_{\mathbb P}(\sigma+\sqrt\delta)`$. The same procedure uses only observed values and the common model because the factor $`1/\sigma^2`$ cancels. Linear interpolation of the raw signal converges to $`H^0`$ as well.

**Step 3. Separate the laws.** For fixed integer $`T>1`$ let $`\mathcal L_T`$ be the compact set of all noiseless line pairs $`(H^0,I)`$ on $`[0,T]`$. Under the point law, the probabilities of membership in $`\mathcal L_T`$ decrease to zero as $`T`$ increases. Indeed a match for each such $`T`$ gives a match for all times by nested compactness of the sets of possible line starts, contradicting the lemma almost surely.

Given an error tolerance, choose $`T`$ so this probability is smaller than the tolerance, then a small positive distance threshold so the probability of being within twice that distance is also small. Test whether the estimated pair lies within the threshold of $`\mathcal L_T`$ in uniform norm. Its probability tends to one on the line side and its upper limit is small on the point side by Step 2. The tolerance was arbitrary. Only fixed horizons were used before passing to the limit, so no long-time shadowing estimate is being assumed.

## Can exact agreement recur at other strengths?

For the same specified initial laws, the global angular sensor and smooth compactly supported drifts, **only finitely many pairs of positive strengths can give identical recording laws**. This holds for every allowed placement. The exceptional set is the same for every positive length of the observation interval starting at zero. Two complementary results exclude every exceptional pair. The [exterior excursion theorem](frontier-noise-loops.md) uses strict positive rotation wherever the compactly supported drift is nonzero and a cutoff inside a uniformly attracted neighborhood. It works even for arbitrary starting laws on the attractors. The [local theorem](frontier-noise-rigidity.md) uses generic radial placements and also works for stopped observations with full-support initial laws.

First the law of $`r(P_0)/\sigma`$ fixes the only possible ratio. Taking expectations gives

```math
 \frac{\sigma_L}{\sigma_P}
 =\frac{\mathbb E_L r(P_0)}{\mathbb E_P r(P_0)}=k>0 .
```

For bounded continuous functions $`f_j`$ of the scalar readings, each expectation of their product is real analytic in $`D=\sigma^2/2>0`$ and all strictly positive successive time gaps, including the gap before the first reading. To see this, write $`H_{Dt}^{\rm heat}`$ for the Gaussian heat kernel operator in three dimensions and $`V_b=b\cdot\nabla`$. The state transition operator has the expansion over $`s_0+\cdots+s_n=t`$, all $`s_j>0`$,

```math
 \sum_{n\ge0}\int
 H_{D s_0}^{\rm heat}V_b H_{D s_1}^{\rm heat}\cdots
 V_b H_{D s_n}^{\rm heat}\,ds_1\cdots ds_n .
```

For real positive parameters, apply Itô's formula to the heat evolution backward from the final test function. This gives the heat term plus the time convolution of the transition operator with $`V_b H_{Ds}^{\rm heat}`$. Iteration gives the series. One can first use smooth bounded tests with bounded derivatives, then identify the transition kernels by equality on smooth compactly supported tests. Every term is an integral kernel of finite total variation with the bounds below, so the resulting identity holds for bounded Borel tests. The remainder with an initial transition operator tends to zero by its contraction bound and the same integrable estimates.

Substitute $`s_i=t u_i`$ and take $`t,D`$ complex locally near any positive pair, keeping $`Dt`$ in the right half-plane. Direct integration of the absolute Gaussian kernel and its spatial derivative bounds each heat operator by a local constant and each differentiated one by a constant times $`u_i^{-1/2}`$ on bounded functions. These kernels are holomorphic locally in $`L^1`$ by the Gaussian bound. The simplex integral of $`\prod_{i=1}^n u_i^{-1/2}`$ equals $`\pi^{n/2}/\Gamma(1+n/2)`$ by the beta integral. Thus the series converges locally uniformly in operator norm. Products with bounded observation multipliers and integration against a fixed initial law preserve analyticity.

Consequently equality on an arbitrarily short initial time window extends to all positive times by the identity theorem, with time zero supplied by continuity. Now compare both processes at times $`t/\sigma_P^2`$. In the new time variable the two noise strengths are fixed at $`1,k`$ and both drifts are multiplied by $`\lambda=1/\sigma_P^2`$. The same series, with an extra factor $`\lambda^n`$ in each term, is entire in $`\lambda`$, including at zero.

The discrete weak-noise theorem rules out identical laws for all sufficiently large $`\lambda`$. Otherwise choose a sequence tending to infinity and sample the identical laws on increasingly fine grids of increasing duration, contradicting total variation tending to one. For one large $`\lambda`$ take a finite product of bounded continuous tests separating the laws in rescaled time. Such a product exists by continuity of paths and polynomial approximation on a compact scalar cube. Keep that product and its rescaled sample times fixed. The difference of its expectations is an entire function that is nonzero at the chosen parameter. Its zeros on the remaining compact parameter interval, including zero, are finite. Every exceptional pair must give such a zero. This argument makes no analyticity assumption on the spatial drift and supplies no numerical bound on the number of exceptions.

## What one infinite record can and cannot decide

For the global angular experiment with arbitrary smooth compactly supported drift in three-space and any positive strength, let $`\nu`$ be the initial law of $`(x/\sigma,|y|/\sigma)`$. For two such experiments the scalar path laws on **the entire positive half-line** are mutually absolutely continuous exactly when the two $`\nu`$ are. They are mutually singular exactly when the two $`\nu`$ are. The same statements hold on every time interval $`[0,T]`$ with $`T>0`$.

For the proof normalize space by $`\sigma`$. On finite intervals the state law is equivalent to that of Brownian motion from the same starting law by Girsanov. In dimension three this equivalence extends to infinite time for compactly supported drift. Enclose its support in a ball of radius $`a`$, and take a larger concentric radius $`b`$. The process leaves the larger ball almost surely after any visit to the smaller one. In successive unit intervals, an increment of the driving Brownian motion longer than $`2b`$ plus the drift bound forces exit. At radius $`b`$ the probability of returning to radius $`a`$ is $`a/b`$ by the harmonic function $`1/r`$ of three-dimensional distance, since the motion outside the smaller ball is free. The strong Markov property gives only finitely many returns from the larger radius almost surely. Thus the integrated squared normalized drift along the state path is finite, both under the drift law and under Brownian motion.

Stop when this integrated squared drift reaches $`n`$. The Girsanov exponential for the stopped change of drift is uniformly integrable on the whole half-line, since its quadratic energy is bounded by $`n`$ (its second moment is bounded by $`e^n`$). Its limit is strictly positive by convergence of the stochastic integral of bounded quadratic variation. The two full path laws are therefore equivalent on the event that the stopping time is infinite, by coupling with the stopped dynamics until that time. The union of these events has full probability on each side.

Projecting to the angle now gives a law equivalent to a Brownian mixture whose conditional distribution depends only on the two initial normalized horizontal coordinates with the second taken in absolute value. This follows by reflection and independence of the third Brownian component. The value of that pair is itself measurable from the observed record by quadratic variation and continuity. Hence absolute continuity passes both ways between the mixture laws and their initial projected laws. Singularity of the projected laws gives singularity of the mixtures. Conversely any nonzero common submeasure of the projected laws gives a nonzero common Brownian mixture submeasure. This proves the classification.

**Example with both phenomena at once.** Take generic independent placements of the two seven-sheet systems and select one point and one line start over a common observed state. Rescale one entire placement about the origin so the two starting radii agree. This preserves the deterministic angle records, and the scaled curl vector $`S`$ of the [rigidity proof](frontier-noise-rigidity.md#experiment-and-hypotheses) stays unchanged at corresponding material points because the spatial derivative factors cancel. Choose genericity jointly so the two compact starting sets have disjoint matrix images before scaling. With equal positive strengths, the recording laws then differ on every positive time interval, yet are equivalent on the entire half-line. Under either hypothesis a decision rule with zero error under one law must make an error with probability one under the other. The argument uses global free space. In a confining noise model the finite-occupation step would need replacement.

## When noise preserves indistinguishability

**Identical measurement errors.** Adding an independent process to equal-law deterministic records preserves equality of law by convolution. Conversely independent calibrated Gaussian measurement errors cannot make unequal finite-dimensional laws exactly equal. Their characteristic functions never vanish. Distinguishability of laws says little about numerical conditioning of the deconvolution.

**State noise adapted to a covering.** On a common open base neighborhood choose a smooth Riemannian metric. Use the deterministic base flow generator plus $`\sigma^2\Delta_g/2`$ with the diffusion sign convention, and pull the metric and vector field back along the finite covers. Up to exit from that neighborhood, the projected process has exactly the base law for every strength. In fact every base diffusion path lifts uniquely from each sheet by path lifting. On each covering chart the lifted generator has the stated form because the covering is a local isometry. The projected sensor and the stopping time therefore match path by path for coupled lifts. The noise is nondegenerate in all three directions. In the Euclidean embeddings it generally has spatially varying covariance and a metric-dependent first-order term. The same construction on the closed [geodesic examples](frontier-five.md) needs no stopping.

**An exceptional Euclidean example in three dimensions.** Place a compactly supported realization of a single thin example entirely above $`z=0`$, with support away from that plane. Add its reflected copy below. The sum is a smooth field equivariant under $`z\mapsto-z`$. The upper attractor alone and the union of both attractors are compact neighborhood-attracting sets of positive entropy. They are nonhomeomorphic by connectedness. Compare the upper starting law with its equal mixture with the reflected law. Ordinary isotropic state noise of any strength preserves equality of the angular recording laws by reflection, including after exits from the original neighborhoods. This example uses one field and different initial laws. The union loses transitivity, and $`W`$ repeats on reflected points. It shows why neither arbitrary attracting sets nor arbitrary placements can be covered by the generic recovery theorem.

**Connected transitive examples with ordinary isotropic noise in five dimensions.** Adjoin two independent coordinates $`v\in\mathbb R^2`$ to a single three-dimensional seven-sheet solid. In one model use $`\dot v=-v`$. In the other use

```math
 \dot v=\frac{1-|v|^2}{1+|v|^2}v+\omega Jv,\qquad
 J(v_1,v_2)=(-v_2,v_1).
```

The radial equation gives an attracting unit circle for starts in any sufficiently small annulus around it. The product attractors are the original solid times a point and times a circle, of dimensions three and four. Both are connected and have positive entropy. Choose $`\omega`$ with no nonzero integer multiple among the frequencies of flow eigenfunctions for the ergodic solid law. There are only countably many such frequencies by orthogonality in separable $`L^2`$. Expanding an invariant function on the product in circle Fourier modes thus leaves only the constant mode, which is constant by ergodicity. The full-support product measure is ergodic, giving dense trajectories. Under ordinary isotropic Brownian motion in all five coordinates, the first three coordinates have the same closed dynamics in the two models. Their angular records agree at every intensity for matching projected starts. This last example deliberately leaves an independent factor unobserved, so its delay rank cannot resolve the full product.

## Scope and reproduction

[Clark and Crisan on identifying diffusions](https://doi.org/10.1007/s00440-025-01454-w) and [Singer and Coifman on local covariance geometry](https://web.math.princeton.edu/~amits/publications/NLICA.pdf) give relevant precedents. The [companion proof](frontier-noise-rigidity.md#prior-work-and-checks) describes the operator-algebra context. The claims here concern these particular experiments and sufficient hypotheses. No priority claim or universal threshold for arbitrary sensors is made.

Run `python research/frontier/noise.py` for [exact finite checks](../research/frontier/noise.py) of the incidence graphs and the differential identities used here. The estimates, measure equivalence and identification of the drift use the proofs above and in the companion article.
