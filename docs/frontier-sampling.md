# Two clock intervals can recover a continuous observation law

[Five questions](frontier-observability.md) · [One confined trajectory](frontier-one-path.md) · [Equal spacing in free space](frontier-grid-law.md) · [A lower bound on time](frontier-alias.md) · [Exact checks](../research/frontier/sampling.py)

A camera can switch between two delays, say 100 and $`100\sqrt2`$ seconds. It never needs a short sampling interval to identify a **law** in the models below. For a trapped diffusion even a single predetermined infinite schedule can suffice. The delays may both exceed any prescribed number. Exact timing matters.

The argument applies to bounded sensors more generally. It uses no rotation, finite-dimensional parametrization, band limit or diagonalization of the unknown generator. The ratio of delays matters because we can skip intermediate readings. The available long intervals are numerous enough to characterize a holomorphic function even though they have no finite accumulation point.

## The sampling theorem

Consider either of the following models in $`\mathbb R^m`$, allowing different parameters, initial laws and bounded Borel sensors in a comparison.

```math
 dX_t=(-\kappa X_t+b(X_t))\,dt+\sigma\,dB_t,\qquad
 Y_t=h(X_t).
```

Assume a smooth compactly supported perturbation $`b`$, independent initial state and standard Brownian motion, $`\sigma>0`$ and $`\kappa\ge0`$. For $`\kappa>0`$ take compact initial support or a stationary start. More generally the exponential moment in the [time analyticity proof](frontier-one-path.md#analyticity-in-time) suffices in noise units. For $`\kappa=0`$ any initial law works.

**Theorem.** Fix $`A,B>0`$ with $`A/B`$ irrational. Suppose that for each finite word of gaps chosen from $`A,B`$, the observations made at its successive partial sums have identical joint laws in two models. Then the joint laws at **every** finite list of positive times agree. This includes the law on continuous paths when the recording is almost surely continuous at all times including zero. For general sensors one may include time zero explicitly on both sides.

This hypothesis concerns exact distributions under one fixed initial probability in each model. It also holds if the entire data stream includes the realized independent gap choices, each choice having positive probability, independent of the diffusion. Condition on each finite word. More generally:

- Continuous timing jitter whose recorded independent gaps have support accumulating at an interior positive time works by ordinary real analyticity and continuity. The same holds for a countable gap distribution with such an accumulation point.
- In the two-delay theorem it suffices to have the joint laws for a countable set of allowed gaps whose **distinct positive sums** $`s`$ satisfy $`\sum_{s>1}s^{-p}=\infty`$ for some $`1\lt p\lt \infty`$. For two incommensurable delays one can use any $`1\lt p\le2`$.
- Both statements use knowledge of timing. Separate experiments on just the two regular grids do not provide the mixed words used in the proof.

## A uniqueness set far from zero

For a fixed list of bounded tests of the readings, let $`F`$ be the difference of the expectations of their product. Treat it as a function of one positive time gap at a time, keeping all other gaps fixed. This includes the time to the first reading. On each sector

```math
 z=a+w,\qquad |\arg w|\lt \frac{\pi}{2p},\qquad a>0,\quad p>1 ,
```

it extends holomorphically with a bound $`C e^{C|w|}`$ for some finite $`C`$. Here and below a gap is an increment, so varying it translates all later observation times together.

Here is a verification. Advance a fixed time $`a`$ before the complex part of the gap. In the trapped case this gives an $`L^2`$ initial density in normalized Gaussian coordinates, also for the first gap, by the [Mehler and Girsanov bounds](frontier-one-path.md#analyticity-in-time). Later bounded multipliers and real transition operators act boundedly there. The expansion on that page controls the $`n`$th operator term by

```math
 C\, \frac{(C\sqrt{|w|})^n}{\Gamma(1+n/2)}
```

since $`\Re w`$ is bounded below by a positive multiple of $`|w|`$ in the sector. In free space use the [heat expansion](frontier-noise.md#can-exact-agreement-recur-at-other-strengths) on bounded functions. Scaling the complex Gaussian gives a bounded kernel norm in $`L^1`$ and derivative norm at most $`C|w|^{-1/2}`$ on that sector. The simplex integral gives the same displayed bound. Summing even and odd terms separately proves the exponential bound. These arguments work in any fixed finite dimension.

Choose $`0\lt a\lt 1`$. If $`F`$ vanishes at every admissible sum greater than one, form

```math
 G(u)=e^{-K u^{1/p}}F(a+u^{1/p}),\qquad \Re u>0,
```

with the principal power. For large enough real $`K`$ the function is bounded and holomorphic. Unless it vanishes identically, its zeros at $`u=(s-a)^p`$ tending to infinity must have summable reciprocals.

For completeness, choose $`u_0>0`$ with $`G(u_0)\ne0`$ and map the half-plane to the disk by $`r=(u-u_0)/(u+u_0)`$. Divide the bounded disk function by the disk Blaschke factors for any finite list of zeros, retaining its norm bound by the maximum principle on circles tending to the unit circle. Evaluation at zero shows that the product of their moduli is bounded below by $`|G(u_0)|/\|G\|_\infty`$. Hence the sum of $`1-|r|`$ is finite, proving the assertion. A finite accumulation point would give uniqueness immediately. The divergence assumption therefore forces $`F`$ to vanish identically, first on the sector and then at every positive time by analyticity.

For the two delays the numbers $`nA+mB`$ for nonnegative integers $`n,m`$ are distinct. On each diagonal $`n+m=j`$ there are $`j+1`$ values at most $`j\max(A,B)`$, so the required series diverges at $`p=2`$. Every finite list of positive sums can be used as consecutive gaps by discarding intervening readings. First free one gap by uniqueness while keeping the others in the sum set. Repeat one gap at a time. This proves equality of all the joint laws. Boundedness permits using only products of powers, by polynomial approximation.

## A predetermined schedule for one particle

Assume now that $`\kappa>0`$ and the observed paths are continuous almost surely, as in the angular experiment. The following **one** infinite schedule recovers the stationary recording law from any start for which the observations are defined. Neither the schedule nor the estimators require a mixing rate.

Enumerate all nonempty finite words on $`A,B`$ as $`w_1,w_2,\ldots`$. At stage $`j`$ visit words one through $`j`$ in order. When visiting a word of duration $`L`$ at elapsed time $`s`$, repeat it

```math
 k=j+\lceil s/L\rceil
```

times in succession. Record the initial value and the value at the end of each gap. Within that block estimate a word moment by averaging over its $`k`$ copies.

To see why this works, fix one word and a monomial $`f`$ of its readings. On stationary paths write $`f(t)`$ for that monomial starting at time $`t`$. For any fixed $`L>0`$ the path shift by $`L`$ is ergodic by the [positive transition kernel argument](frontier-one-path.md#from-one-record-to-a-stationary-law) with $`L`$ in place of one. Birkhoff's theorem gives, almost surely,

```math
 \frac1N\sum_{n=0}^{N-1}f(nL+r)\longrightarrow \mathbb E f(0)
 \quad\text{uniformly for }0\le r\le L.
```

Indeed use successively finer finite grids in $`r`$. The error is bounded by the average of the corresponding moduli of continuity of $`r\mapsto f(nL+r)`$ on that interval. Their Birkhoff limits tend to zero by bounded convergence. All these assertions involve a countable set of tests. From a nonstationary start, drop the first shift. The state at time $`L`$ has law equivalent to stationarity, giving the same almost sure conclusions.

Write $`s=nL+r`$, $`0\le r\lt L`$. The block average is a difference of two prefix sums divided by $`k`$. Since $`k\ge n`$ and $`k\to\infty`$ on successive visits, uniform convergence proves consistency. Countably many such limits determine all stationary word laws. The sampling theorem identifies the continuous stationary law. As usual the reconstruction of a law from this countable data is unique on the stated model family.

In three dimensions the [one-path theorem](frontier-one-path.md) now identifies the trap strength and the smooth perturbation up to the stated similarities when the horizontal curl of that perturbation is nonzero somewhere. The measurable selection argument there applies directly with the countable stationary word moments replacing its rational-time moments. They are Borel in the parameters by exactly the same fixed-time approximation. For a schedule in which the exceptional gaps can have zero asymptotic density, see the [confined sampling results](frontier-grid-trap.md).

## Scope

This is a distributional sampling statement. It does not bound the statistical error from a fixed number of frames. The block schedule can grow extremely fast. Two delays rounded to a common clock tick have rational ratio and the proof by counting sums then fails.

There are [exact aliases for linear rotations and exponentially close examples with compact support](frontier-alias.md). In three-dimensional free space the [single-grid theorem](frontier-grid-law.md) for the cosine of azimuth uses stronger spatial information than holomorphy alone. Compare [Beutler on nonperiodic sampling](https://deepblue.lib.umich.edu/bitstream/handle/2027.42/33420/0000822.pdf) and [sampling via Koopman operators](https://ieeexplore.ieee.org/document/10549777/). The argument here concerns full joint laws and the possible sample times form a uniqueness set by the classical Blaschke condition.
