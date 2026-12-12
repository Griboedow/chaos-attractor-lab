# A deterministic clock for the optical singularity

[Two relay models](coupled-operators-research.md) · [Physical-time certificates](flow-closures.md#coupled-optical-relays) · [Archived starts](#which-trajectories-change)

**Result.** In each of Cases 1026 and 3054 a change of time supported in an arbitrarily small ball gives a unique, continuous, complete flow with a compact global attractor of zero volume. Its attracting set is exactly the same for every ball size. Both archived binary trajectories are preserved as oriented curves, with identical omega-limit sets. For any prescribed finite horizon the clocks can even agree throughout that horizon, with an explicit size bound below.

The clock changes elapsed times close to the singular switch. The result distinguishes a property of the orbit geometry from a property of the original physical-time equation. In particular it provides no proof that an archived start is dense on the global attracting set.

## Why an ordinary continuation is problematic

Use the [model and notation of the optical certificates](flow-closures.md#both-archived-starts-avoid-the-singularity-forever). The two threshold displacements are $`x=x_--\delta_-`$ and $`y=x_+-\delta_+`$. The only state of simultaneous vanishing displacement, velocity and acceleration in both oscillators is

```math
E=(\delta_-,0,\delta_-,\delta_+,0,\delta_+).
```

At every other state the adjacent switching signs are fixed by the first nonzero derivatives. Switches are isolated, with unique forward and backward solutions, including at a quadratic touch. Binary equations here and below hold almost everywhere in time.

Both entry and departure through infinitely many switches are real possibilities. A [uniform exit-time construction](flow-closures.md#why-the-graph-convention-matters) gives a nonstationary path departing from $`E`$. To obtain an incoming path, reverse time and reflect the second coordinate. In $`X(s)=x(-s)`$, $`Y(s)=-y(-s)`$ the two leading jerk forcings away from the thresholds are

```math
k\big(H(Y)-(1-\delta_-)\big),\qquad
k\big(H(-X)-\delta_+\big).
```

All other terms vanish at the origin. The exit proof requires only the sign pattern and the four positive one-sided forcing magnitudes. It therefore applies with $`1-\delta_-`$ in place of $`\delta_-`$. Undoing the reflection and time reversal gives a nonconstant incoming path, remaining arbitrarily close to $`E`$ over its final segment. All its switches sufficiently far from the endpoint are isolated. There must be infinitely many approaching the endpoint by the same sign contradiction used for departure. This incoming path has $`F<0`$ before arrival because the variation-of-constants formula with terminal value zero integrates a strictly positive contribution from $`U`$.

The closed relay graph allows waiting at $`E`$, whereas strictly binary inputs cannot hold it there. The closed graph's compact global attracting set $`K`$ contains $`E`$. Every bounded complete history ending there must be stationary. Hence $`K`$ cannot be invariant with equality under any strictly binary continuation in the original time.

## A unique complete flow

Let $`Z`$ be the six-dimensional state and $`V`$ the binary branch velocity. Fix any $`\epsilon>0`$. Define

```math
a_\epsilon(Z)=\min\left(1,\frac{\|Z-E\|}{\epsilon}\right),\qquad
\frac{dZ}{ds}=a_\epsilon(Z)V(Z).
```

At $`E`$ prescribe zero velocity. Use Euclidean distance. Away from $`E`$ the positive speed simply changes the parameter by $`dt/ds=a_\epsilon`$. Thus the local solutions, including grazing contacts, remain unique there. In a bounded neighborhood of $`E`$ the magnitude of the new field is bounded by a constant times $`\|Z-E\|`$. Grönwall's inequality in both directions prevents arrival or departure in finite new time. This gives uniqueness at $`E`$ as well. Linear growth at infinity and local continuation away from $`E`$ give existence for all real times.

The flow is continuous. On each bounded time window solutions from a bounded set have uniformly bounded derivatives. Under uniform convergence, take weak-star subsequential limits of the two heating inputs. At points away from their respective thresholds the inputs have the prescribed binary values. The speed factor converges uniformly. Thus a limit solves the speed-scaled closed graph, which is single-valued in its trajectories by the uniqueness just proved. Compactness and uniqueness imply continuous dependence.

## Exactly the same global attracting set

Characterize $`K`$ as the time-zero states of bounded complete solutions of the original closed graph. A nonstationary bounded complete trajectory in the new clock never meets $`E`$. Parametrize it by the old time using $`dt/ds=a_\epsilon`$. If either endpoint of the old time interval is finite, bounded old velocities give a limiting state there. It must be $`E`$ because any other limit would keep the speed bounded below. Extend at such endpoints by the stationary graph solution. This proves inclusion of every new complete bounded trajectory in $`K`$.

Conversely, take a complete bounded graph trajectory through a point of $`K`$ distinct from $`E`$. Restrict to the maximal interval through that point avoiding $`E`$, and use $`ds/dt=1/a_\epsilon`$. Infinite old endpoints are still infinite. At a finite endpoint $`t_*`$, bounded velocities give $`\|Z(t)-E\|\le M|t-t_*|`$. Integration of $`1/a_\epsilon`$ therefore diverges. This yields a complete bounded trajectory in the new clock. The point $`E`$ itself is stationary. Thus the two sets of time-zero states agree exactly.

For uniform absorption, write the old equation as $`\dot Z=LZ+u`$, with $`L`$ exponentially stable and $`u`$ bounded. The positive definite matrix

```math
P=\int_0^\infty \exp(L^\top t)\exp(Lt)\,dt
```

satisfies $`L^\top P+PL=-I`$. The old derivative of $`Z^\top PZ`$ is at most $`-\|Z\|^2+2\|P\|\|Z\|\sup\|u\|`$. Choose a large sublevel ellipsoid containing the speed-change ball in its interior and making this derivative at most $`-1`$ outside. There the clocks coincide. Hence the ellipsoid is positively invariant and absorbs all bounded sets uniformly. Its nested forward images intersect precisely in the bounded complete states, by invertibility. They attract the ellipsoid uniformly by compactness. This proves global attraction of $`K`$ for the new single-valued flow. The [zero-volume proof](flow-closures.md#the-attracting-sets-of-both-relay-models-have-zero-volume) applies to the same set.

## Which trajectories change

Both [archived](../results/light-operators/coupled-cpu-1026.json) [starts](../results/light-operators/coupled-cpu-3054.json) have $`F(0)>0`$. In old time $`F(t)\ge e^{-bt}F(0)>0`$, excluding every finite arrival at $`E`$. Since $`s(t)\ge t`$, the two full forward trajectories coincide as oriented point sets with the same limit points at infinity. This holds for every $`\epsilon>0`$.

For a quantitative finite-window bound set $`\Delta=\|Z-E\|\le1`$. Each acceleration has magnitude at most $`(2k+b)\Delta`$. From $`F=D'+D-W+U`$ one obtains

```math
F\le (8k+4b+2)\Delta^2+2k\Delta\le (10k+4b+2)\Delta.
```

Consequently the two time parameters coincide from zero through any horizon $`T>0`$ whenever

```math
\epsilon\le
\begin{cases}
e^{-bT}/300 &\text{for Case 1026},\\
e^{-bT}/1500 &\text{for Case 3054}.
\end{cases}
```

Indeed the initial lower bounds are 2.61 and 60.39 respectively, and $`10k+4b+2`$ is less than 752 and 86110 respectively. Outside the unit ball the speed is already one for these choices. Inside it the preceding inequality proves the required separation.

Every certified regular periodic orbit likewise has positive distance from $`E`$. A sufficiently small clock-change ball leaves the vector field unchanged on a neighborhood of that orbit, so its physical period and stability are preserved there. No uniform separation of the two irregular archived trajectories from $`E`$ for all physical times is inferred.
