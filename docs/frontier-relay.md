# Can an optical relay settle at the singular switch?

[Physical equations](coupled-operators-research.md) · [Finite-time uniqueness](flow-closures.md#both-archived-starts-avoid-the-singularity-forever) · [Change of clock](frontier-flow-clock.md) · [Attraction audit](attraction-audit.md#optical-relay)

**Cases 1026 and 3054, in original physical time.** The starts with $`F>0`$ converging to the singular switch $`E`$ form a set of **Hausdorff dimension exactly four** in six dimensions. Such starts exist arbitrarily close to $`E`$. Their presence [excludes any compact binary attractor for the entire positive region](#consequence-for-the-original-binary-law). Locally, all starts that stay sufficiently close forever lie on a single Lipschitz graph. The global measure-zero conclusion includes grazing and simultaneous contacts.

Every trajectory with $`F(0)>0`$, including each [archived](../results/light-operators/coupled-cpu-1026.json) [start](../results/light-operators/coupled-cpu-3054.json), satisfies the following dichotomy. Write $`\alpha=(b+1)/2`$ and use $`t`$ in the original thermal units.

| Asymptotic behavior | Exact test |
|---|---|
| Convergence to $`E`$ | $`e^{\alpha t}F(t)\to C\in(0,\infty)`$ |
| All other trajectories | $`e^{\alpha t}F(t)\to+\infty`$ |

In the first case each relay switches on the order of $`e^{\alpha t/3}`$ times during $`[t,t+1]`$. In the second case arbitrarily close returns to $`E`$ would require a nonconstant bounded complete trajectory converging to $`E`$ in the same omega-limit set. These are restrictions on possible failures of separation. A null exceptional set can contain a specific decimal initial state. The proof leaves the two individual basins open.

## A bound on the state from the scalar observable

Use threshold displacements $`x,y`$ and the [identities for the optical relay](flow-closures.md#both-archived-starts-avoid-the-singularity-forever). Writing $`f=H(y)-\delta_-`$ and $`g=H(-x)-\delta_+`$, the equations and observables are

```math
\begin{aligned}
P(\partial_t)x&=kf,\qquad P(\partial_t)y=kg,\qquad
P(s)=s^3+(b+1)s^2+(k+b)s+k,\\
U&=k(fy-gx),\quad D=xy'-yx',\quad W=x''y'-y''x',\\
F&=D'+D-W+U,\qquad F'=-bF+(b-1)U,\\
D''&=F-2U-(b+2)D'-(k+b+1)D.
\end{aligned}
```

Here $`k>0`$, $`b>1`$ and both thresholds are strictly interior to $`[0,1]`$. Thus $`U`$ is comparable to $`|x|+|y|`$. All estimates below allow the closed graph on the switching planes. For $`F(0)>0`$ its trajectory is the unique binary one throughout the future. All forward trajectories under consideration are bounded, uniformly for bounded sets of starts.

Define a size adapted to a bounded jerk by

```math
r=\max_{z=x,y}\left\{|z|^{1/3},\ |z'|^{1/2},\ |z''|\right\}.
```

**Interior estimate.** On a fixed bounded set of states, if $`0\le F\le M`$ throughout $`[s-1,s+1]`$ for sufficiently small $`M>0`$, then $`r(s)\le C_0 M^{1/3}`$. Constants below may depend on the state bound and parameters.

First $`\int_{s-1}^{s+1} U\,dt=O(M)`$ by the scalar equation. At any point of this interval take a one-sided subinterval of length $`\ell=M^{1/4}`$ going into the interval. Scale time by $`\ell`$ and divide each displacement by $`\ell^3`$. On the unit interval the scaled displacement has bounded integral of its absolute value and bounded third derivative. Subtract the quadratic Taylor polynomial at the starting endpoint. The remainder is uniformly bounded, hence the polynomial has bounded integral norm and therefore bounded coefficients. This gives $`r=O(M^{1/4})`$ even at the endpoints.

Suppose the interior estimate fails along a sequence with $`M\to0`$ and $`r(s)/M^{1/3}\to\infty`$. Maximize $`r(u)d(u)`$ on each interval, with $`d`$ the distance to its boundary. At a maximizer put $`h=r(u)`$. Then $`h\ge r(s)`$, $`h\to0`$ and

```math
\frac{d(u)}h\ge\frac{r(s)}{h^2}\longrightarrow\infty .
```

Within distance $`d(u)/2`$ of $`u`$ we have $`r\le2h`$. Rescale $`z(u+h\tau)=h^3 Z(\tau)`$ for both displacements. The rescaled positions and first two derivatives are uniformly bounded on expanding intervals, with uniformly bounded third derivatives. Take a subsequential limit on the whole line in $`C^2`$ on compact intervals. Its size at zero is one.

In this scaling $`D=h^5\widetilde D`$, $`U=h^3\widetilde U`$ and $`F/h^3\to0`$ uniformly. The equation for $`D''`$ passes to the limit by integration and gives

```math
\widetilde D''=-2\widetilde U\le0 .
```

A bounded concave function on the line is constant. Thus both limiting displacements vanish identically, contradicting the size at zero. This proves the estimate.

## The exact decay exponent

The combination

```math
\begin{aligned}
c&=(b-1)/2,\qquad \lambda=(b+3)/2,\qquad
\Gamma=k+(1-b^2)/4,\\
Q&=F+c(D'+\lambda D),\qquad Q'=-\alpha Q-c\Gamma D
\end{aligned}
```

eliminates $`U`$ exactly. On the interior of a segment with $`0\le F\le M`$ at distance at least one from its endpoints, the estimate gives

```math
Q-F=O(M^{4/3}),\qquad Q'+\alpha Q=O(M^{5/3}).
```

First suppose $`F(t)\to0`$. Write $`M_t=\sup_{u\ge t} F(u)`$. Since $`F'\ge-bF`$, on $`[t-1,\infty)`$ we have $`F\le e^b M_t`$. The two error bounds hold for every $`u\ge t`$ with $`M_t`$ in place of $`M`$, after adjusting constants. Integrating the equation for $`Q`$ yields

```math
F(u)=e^{-\alpha(u-t)}F(t)+O(M_t^{4/3})\qquad (u\ge t).
```

Hence $`M_t\le F(t)+O(M_t^{4/3})`$ and $`M_t\le2F(t)`$ eventually. In particular $`Q\sim F>0`$ and $`Q'/Q=-\alpha+O(Q^{2/3})`$. First this gives exponential decay at least at rate $`\alpha/2`$. The error is then integrable, so $`e^{\alpha t}Q(t)`$ has a finite strictly positive limit. The same holds for $`F`$. The interior estimate gives convergence of the state to $`E`$. Conversely convergence to $`E`$ implies $`F\to0`$ by continuity.

To rule out bounded subsequences of the rescaled observable in every other case, fix a late time $`T`$ and put $`M_j=\max_{[T-j,T]} F`$ for integers $`j\ge1`$. We have $`M_1\le e^b F(T)`$. If $`T-j-2\ge0`$, then $`F\le e^{2b}M_j`$ on $`[T-j-2,T]`$. As long as $`M_j`$ is below a fixed small threshold, integrate the two error bounds backwards from $`T-j`$ for at most one unit to get

```math
M_{j+1}\le e^\alpha M_j+C_1M_j^{4/3},\qquad
M_{j+1}^{-1/3}\ge e^{-\alpha/3}M_j^{-1/3}-C_2 .
```

The second inequality uses the tangent bound for $`(1+u)^{-1/3}`$. Summing the geometric series gives

```math
M_j^{-1/3}\ge e^{-b/3} e^{-\alpha(j-1)/3}F(T)^{-1/3}-C_3 .
```

If $`e^{\alpha T} F(T)\le B`$ along an unbounded sequence, the right side is at least $`c_B e^{\alpha(T-j)/3}-C_3`$, with $`c_B>0`$. For $`T-j`$ sufficiently large this keeps every step below the required small threshold by induction. Given any sufficiently large $`s`$, take such a $`T>s+1`$ and $`j=\lceil T-s\rceil`$. We get $`F(s)=O(e^{-\alpha s})`$. This proves the dichotomy.

The same estimate gives $`F(t)\ge c_*e^{-\alpha t}`$ uniformly for starts in any fixed compact subset of $`\{F>0\}`$. Otherwise a sequence with $`e^{\alpha T}F(T)\to0`$ would give $`M_j\to0`$ all the way back to $`j=\lfloor T\rfloor-1`$, contradicting the uniform positive lower bound at time two.

## Switch counts and recurrent visits

When $`F\to0`$, take $`h=e^{-\alpha t/3}`$ and use $`z(t+h\tau)=h^3 Z(\tau)`$ throughout the next physical unit of time. The scaled states and jerks are uniformly bounded and $`F/h^3`$ is bounded above and bounded away from zero. The equations become

```math
L_h X=k f,\qquad L_h Y=k g,\qquad
L_h=\partial_\tau^3+h(b+1)\partial_\tau^2+h^2(k+b)\partial_\tau+h^3 k.
```

Each input must take both binary values on every sufficiently long fixed interval of scaled time. Integrate the corresponding jerk equation there. The change in acceleration is bounded and the lower-order terms are $`O(h)`$ per unit time. Neither nonzero constant forcing can persist. This gives the lower switch count.

There is a uniform upper bound on the number of contacts on any scaled unit interval. Otherwise translate offending intervals to $`[0,1]`$ and pass to a $`C^2`$ limit. The lower bound on $`F/h^3`$ excludes simultaneous vanishing of the six scaled coordinates at any time. At each point, if a displacement or either of its first two derivatives is nonzero, its sign or that derivative's sign persists locally for the sequence. Repeated application of Rolle's theorem bounds its zeros there by two. If all three vanish, the other displacement has the preceding bound, splitting the neighborhood into at most three open pieces on each of which the first jerk has a strict constant sign for small $`h`$. On each such piece there are at most three zeros of the first displacement. A finite subcover gives the contradiction. The two counts prove the claimed order $`h^{-1}`$.

There is no nonconstant bounded complete trajectory with $`0\le F\le\epsilon`$ for all time when $`\epsilon`$ is sufficiently small. Indeed with $`M=\sup_{\mathbb R}F`$ the two error bounds for $`Q`$ hold globally. Integrating from the infinite past yields $`M\le C M^{4/3}`$ and thus $`M=0`$. The equation for $`F`$ forces the state to be $`E`$. Consequently any bounded forward trajectory confined to this strip converges to $`E`$, by taking limits of translates on expanding time intervals as in the [closed graph compactness proof](flow-closures.md#global-scope-and-the-singular-switch).

Suppose a trajectory with $`F(0)>0`$ visits arbitrarily close to $`E`$ at late times but does not converge there. It must leave the strip infinitely often. Before a sequence of visits with $`F(t_n)\to0`$ take the last entry times $`s_n`$ with $`F(s_n)=\epsilon`$, choosing $`s_n\to\infty`$. Since $`F(t_n)\ge\epsilon e^{-b(t_n-s_n)}`$, the durations tend to infinity. A limit of translates by $`s_n`$ is a bounded complete trajectory entirely in the original omega-limit set. Its future has $`0\lt F\le\epsilon`$ and so converges to $`E`$ with the rate and switch counts just proved. Its past also has $`F>0`$ at every finite time unless it departs from $`E`$ after a stationary past under the closed law.

## A graph containing all nearby starts that stay nearby

Here is a separate geometric argument. It uses two trajectories of the original closed relay graph and works for any $`k>0`$ and strictly interior thresholds. Choose a small **fixed** $`h>0`$ and use the same constant rescaling as above. The neighborhood is $`r\le h`$, so all six scaled coordinates are at most one in absolute value. Let $`S_h`$ be the scaled initial states of trajectories remaining there forever. We prove that $`S_h`$ is a Lipschitz graph over a subset of a four-dimensional plane.

### A lower bound on differences of the two inputs

There exists $`H_0`$ independent of small $`h`$ such that on every scaled interval of length $`H_0`$ each displacement takes both a nonnegative and a nonpositive value. Otherwise one constant input persists throughout, contradicting the same integrated jerk estimate used for the switch counts. Suppose on such an interval two copies of a displacement satisfy $`Z_1-Z_2\ge\rho>0`$. Then

```math
\int \big(H(Z_1)-H(Z_2)\big)\,d\tau\ \ge\ \rho/3 .
```

Indeed $`Z_1`$ goes between a value at most zero and one at least $`\rho`$ in some time order. It spends at least $`\rho/3`$ time crossing the middle third, by the unit speed bound. On this part the inputs differ by one. Everywhere else the difference is nonnegative. This argument also applies after reflection and allows arbitrary graph values at zero.

For two such trajectories let $`q,w`$ be the differences of their scaled displacements. The forcing of $`L_h q`$ is nonnegative wherever $`w>0`$, and that of $`L_h w`$ is nonpositive wherever $`q>0`$. These statements and the integral lower bounds for the absolute forcings, including the factor $`k`$, persist under the quarter turns $`(q,w)\mapsto(-w,q)`$. Only open intervals of strict signs will be used.

### Exact coordinates on a short interval

Fix a large constant $`L`$ to be chosen below. On each interval beginning at a new time origin we use a triangular change of variables, initially the identity. Let $`\phi_0,\phi_1,\phi_2`$ solve $`L_h\phi=0`$ with initial jets the three coordinate vectors in order, and write

```math
\phi=\phi_0,\qquad
\psi=(\phi_1/\phi)',\qquad
\chi=\left((\phi_2/\phi)'/\psi\right)',\qquad
u=\int_0^\tau\chi(v)\,dv .
```

For the first difference define $`Q=q/\phi`$, $`P=Q'/\psi`$, $`A=P'/\chi`$, where primes here denote scaled time $`\tau`$. Use $`R,S,B`$ for the corresponding coordinates of $`w`$. At $`h=0`$ all three weights are one. On $`[0,2L]`$ they and the transformation matrix converge uniformly to the unit weights and identity matrix as $`h\to0`$, as do the inverse weights and inverse matrix. Differentiating $`A`$ gives $`A'=L_h q/(\phi\psi\chi)`$ since the leading coefficient agrees and the expression annihilates all three fundamental solutions. Thus on $`q,w>0`$, with dots now denoting $`u`$ derivatives,

```math
\dot Q=\omega P,\quad \dot P=A,\quad \dot A\ge0,\qquad
\dot R=\omega S,\quad \dot S=B,\quad \dot B\le0,\qquad
\omega=\psi/\chi.
```

Require $`0.99\le\omega\le1.01`$ and the same bounds for $`\phi,\psi,\chi`$. We can use the whole interval $`0\le u\le L`$. Whenever $`R\ge\rho>0`$ for a $`u`$ interval of length $`2H_0`$, the integral estimate gives an increase of $`A`$ by at least $`k\rho/5`$. The analogous condition on $`Q`$ decreases $`B`$ by at least $`k\rho/5`$. The weight bounds account for changing coordinates and time.

### A forced crossing within a fixed time

Start with $`Q\ge0`$, $`P,A>0`$, $`R>0`$ and either $`S\ge0`$ or $`S\lt0,\ B\le0`$. Until $`R`$ first vanishes, $`Q`$ is positive after the start. We claim the crossing occurs by $`u=L`$ for a single choice of $`L`$ and all sufficiently small $`h`$.

Otherwise let $`M=\max_{[0,L]} R>0`$. Since $`B`$ is nonincreasing, $`S`$ is concave. The rising part of $`R`$ comes first, possibly empty, and $`S`$ is nonincreasing on the strictly falling part. On $`[L/8,L/2]`$ one has $`R\ge M/100`$. To see this, on a rise ending at a maximum at $`v`$ use $`S(\theta u)\ge\theta S(u)`$ for $`0\le\theta\le1`$ and $`0\le u\le v`$. At $`\theta v`$ the accumulated rise is at least $`(0.99/1.01)\theta^2`$ times the full rise. On a fall from the maximum the loss before $`L/2`$ is at most $`(1.01/0.99)/2`$ times the total loss, by monotonicity of $`-S`$.

Throughout the sign interval,

```math
S(u)\le 3M/u,\qquad B(u)\le 3M/u^2 \qquad(u>0).
```

For positive $`S(u)`$ integrate its lower chord from zero, where $`S(0)\ge0`$ in this case. For positive $`B(u)`$ use $`S(v)\ge vB(u)`$ up to $`u`$. Both estimates follow from $`R\le M`$.

Take $`L`$ so large that $`[L/8,L/4]`$ and $`[L/3,L/2]`$ each contain an interval of length $`2H_0`$. The first interval gives $`A(L/4)\ge kM/500`$. Hence $`Q(L/3)\ge c_1 ML^2`$ for a constant $`c_1>0`$ independent of $`L,h,M`$. On the second interval this implies

```math
B(L/2)\le 27 M/L^2-c_2 ML^2,\qquad c_2>0 .
```

Using $`S(L/2)\le6M/L`$ and integrating twice on $`[L/2,L]`$ gives $`R(L)\le M+C M-c_3 ML^4`$ for large $`L`$, with $`c_3>0`$. This contradiction fixes $`L`$ independently of the size of the difference. All further smallness requirements on $`h`$ are imposed after fixing $`L`$.

### Successive crossings force unbounded velocities

At a crossing with duration $`T\le L`$ in the $`u`$ clock, $`S(T)\lt0`$ and $`B(T)\lt0`$ if $`S(0)\ge0`$. Indeed the integral of $`\omega S`$ is negative, and concavity forces the strict terminal signs. Moreover $`-B(T)\ge |S(T)|/L`$. For first intervals with $`S(0)\lt0`$ we will impose $`B(0)\le-|S(0)|`$ so the same terminal bound holds with $`L+1`$ in place of $`L`$ by integrating $`B`$.

To repeat the argument, rotate $`(q,w)`$ to $`(-w,q)`$ at the crossing and restart the triangular coordinates at identity. The following details ensure the signs survive the restart.

- On the first interval assume $`P(0)\ge Q(0)/4`$ and $`A(0)\ge P(0)/4`$. On later intervals $`Q(0)=0`$ and we will have $`A(0)\ge P(0)/(2L+2)`$, with $`L\ge2`$.
- At the crossing $`P(T)\le(3L+2) A(T)`$ and $`Q(T)\le(4+1.01L)P(T)`$ by monotonicity. The inverse triangular matrix therefore takes the increasing triple to a strictly positive triple. Its displacement and velocity are at least $`0.9Q(T)`$ and $`0.9P(T)`$ respectively for sufficiently small $`h`$.
- The decreasing triple has $`R(T)=0`$. After inversion and reflection its displacement is zero and its velocity is at least $`0.9|S(T)|`$. Its acceleration is at least the new velocity divided by $`2L+2`$ by the terminal bound and uniform closeness of the triangular inverse to identity.

This proves continuation by induction, with each successive crossing occurring in finite time. It remains to rule out indefinitely many of them even if the durations tend to zero.

Number the intervals from zero. Let $`p_i>0`$ be the initial increasing velocity $`P(0)`$ on interval $`i`$ and $`T_i`$ its duration. For $`i\ge1`$ the decreasing pair at the start has

```math
S(0)\ge0.9p_{i-1},\qquad R(0)\ge0.9\cdot0.99\, T_{i-1}p_{i-1}.
```

Concavity bounds $`S`$ below by the chord between its endpoints. Integrating with the weight $`\omega`$ gives

```math
-R(0)\ge\frac{T_i}{2}\big(0.99S(0)+1.01 S(T_i)\big).
```

Thus $`p_{i+1}\ge 0.9|S(T_i)|\ge1.5(T_{i-1}/T_i)p_{i-1}`$, even discarding the positive term involving $`S(0)`$. Multiplication for $`i=1,\ldots,n`$ gives

```math
p_np_{n+1}\ge 1.5^n(T_0/T_n)p_0p_1.
```

This is impossible since $`T_n\le L`$ and all initial velocities are differences of two numbers of absolute value at most one.

### Two excluded directions and the dimension bound

Consider the two-plane parametrized, up to scale, by the six components

```math
\cos(\theta+j\pi/6),\qquad j=0,\ldots,5,
```

in the order $`(q,q',q'',w,w',w'')`$. Quarter turns of the two triples act by angle shifts of $`\pi/2`$. Rotate a direction so that $`-\pi/2\le\theta\le0`$. Then $`q,w\ge0`$, $`q',q''\ge1/2`$ and if $`w'\le0`$ then $`w''\le-1/2`$ and $`|w'|\le1/2`$, with the two equalities never simultaneous. At $`w=0`$ rotate once more to put the zero in $`q`$. These inequalities give all first-interval assumptions above. The first-interval assumptions hold in an open cone about the plane with the choice of rotation made according to the signs of the two positions. Indeed at either endpoint the adjacent orientation satisfies the same strict derivative margins, and elsewhere this follows by continuity and compactness of the circle.

No nonzero difference of two states in $`S_h`$ can lie in this cone. Orthogonal projection to the complementary four-plane therefore bounds distances below by a uniform positive multiple of their original values. It is injective with Lipschitz inverse on its image. This proves the graph assertion. The constant scaling and the linear change from acceleration to thermal displacement are invertible, so the dimension bound also holds in the original coordinates.

### Global dimension including grazing contacts

A convergent trajectory eventually stays in the small neighborhood. For starts with $`F>0`$ there are only finitely many contacts before any such integer entry time. To pull the graph back through these contacts, stratify trajectories by the sequence of affine branches, the groups of simultaneous contacts and the orders of the zeros. This is a countable list. An endpoint on a switching plane is included by recording the branch immediately inside the time interval.

For any one such itinerary, start from the final state and integrate its last affine branch backwards. At the previous interior contact choose one switching displacement $`z`$. If its order is $`m`$, solve for the flight length using the zero of $`z^{(m-1)}`$ on the affine extension of this branch. Its derivative in the flight length is nonzero. Indeed the only possible orders are one, two and three, since at a vanishing displacement, velocity and acceleration the one-sided jerk of the branch is a nonzero constant forcing. For simultaneous contacts use just one of the recorded equations to recover the common time.

The implicit function theorem now gives a smooth local extension of that flight length on this stratum. It can ignore the other contact equations off the stratum. Iterate through all interior contacts and integrate the remaining known time on the earliest branch. This gives a smooth extension of the backward state map locally on each recorded itinerary. Countably many neighborhoods suffice by second countability in the space of final states and ordered contact times. This argument needs no regularity of the hitting time across changes of itinerary.

Each such map is locally Lipschitz and the final states form a subset of the four-dimensional graph. Taking the countable union over charts, itineraries and integer entry times gives Hausdorff dimension at most four, hence zero six-dimensional volume. This argument applies to the actual relay with no change in its speed.

## Existence of convergent trajectories and the matching lower bound

The upper bound is attained. In fact for a nonempty open set of four initial derivatives there is a choice of the two initial positions that keeps the trajectory close to $`E`$ forever with $`F(0)>0`$. We use a first exit map to prove this without selecting a numerical trajectory.

### An exit surface with nonzero position

Fix small $`h,\eta>0`$ and start with $`r(0)\le\eta h`$, $`F(0)>0`$. Until the first time $`r=h`$ we have, uniformly even over long intervals,

```math
0\lt F/h^3\le C(\eta^3+h).
```

Indeed $`F(0)=O(\eta^3 h^3)`$, $`D=O(h^5)`$ and $`Q-F=O(h^4)`$ for the scalar combination in the decay proof. Integrating its stable linear equation gives the bound.

For each fixed $`0<a\le1`$, on $`ah\le r\le h`$ up to and including that first time, all three quantities

```math
D/h^5,\qquad D'/h^4,\qquad D''/h^3
```

are strictly negative and bounded away from zero for all sufficiently small $`\eta,h`$. To prove it, suppose otherwise and translate an offending time to zero in the constant $`h`$ scaling along a sequence $`\eta,h\to0`$. The earlier scaled states have size at most one. By compactness, take a limit backwards either to a finite initial time or to $`-\infty`$. In the finite case the limit starts at rest at the origin and the limiting duration is positive by the uniform speed bound. In both cases the terminal size is at least $`a`$. The limiting equation is again $`\widetilde D''=-2\widetilde U`$ by the uniform bound on $`F/h^3`$.

In the finite case $`\widetilde D,\widetilde D'`$ start at zero. In the infinite case boundedness implies $`\widetilde D'\le0`$ by concavity. The bounded derivative implies integrability of $`\widetilde U`$ over the past, so this uniformly Lipschitz function tends to zero there. Both displacements then tend to zero and so does $`\widetilde D`$. In either case nonzero terminal size requires a nonzero displacement somewhere strictly before the endpoint. Integrating gives $`\widetilde D'(0)\lt0`$ and $`\widetilde D(0)\lt0`$. In particular the terminal displacements cannot both vanish, hence $`\widetilde D''(0)\lt0`$. Convergence of the second derivative follows directly from the equation for $`D`$ and continuity of $`U`$. This proves all three strict bounds.

First choose $`\delta>0`$ so that at the first time $`r=h`$ one has $`D'/h^4\le-2\delta`$, using the bound for $`a=1`$. As $`|D'|\le2r^4`$, reaching

```math
D'=-\delta h^4
```

requires $`r/h\ge(\delta/2)^{1/4}`$. Apply the bounds again with this smaller $`a`$, reducing the allowed $`\eta,h`$ as needed. The trajectory starts strictly above this surface, and any first crossing before leaving has $`D''\lt0`$ and $`D\lt0`$. It is transverse and has nonzero position vector $`(x,y)`$. Every trajectory reaching $`r=h`$ first crosses the surface at a strictly earlier time.

### Winding on a disk of starts

Fix such a small $`\eta`$ and use the scaled coordinates at time zero. Let $`(X,Y)`$ run over a closed disk of positive radius less than $`\eta^3/2`$ centered at zero. For the moment set the four scaled derivatives to zero. On the boundary circle, in the limiting equations $`L_0=\partial_\tau^3`$, the trajectory never has both positions zero and reaches size greater than one in finite time.

Indeed by a quarter turn arrange that the first position is nonnegative and the second strictly positive. Until the second crosses down, the first has strictly positive constant jerk and increases, and the second has strictly negative constant jerk. At the crossing rotate again. The new first coordinate starts at zero with positive velocity and acceleration, and the other starts with all three coordinates positive. This pattern repeats. If a pair of successive full durations is $`T_i,T_{i+1}`$ and the increasing coordinate's successive jerk magnitudes are $`c_i,d_i`$, its acceleration at the end of the first interval is at least $`c_i T_i`$. Its return to zero at the end of the next requires

```math
0\ge \tfrac12 c_i T_i T_{i+1}^2-\tfrac16 d_i T_{i+1}^3 .
```

Thus $`T_{i+1}\ge3(c_i/d_i)T_i`$. Four successive ratios of forcing magnitudes multiply to one. The durations cannot stay bounded, and the accelerations cannot stay within the unit bound. This also proves uniqueness along the boundary trajectories by the forced sign sequence, including an initial vanishing coordinate.

For all sufficiently small $`h>0`$ and small perturbations of the four scaled derivatives, every boundary trajectory still reaches size one and avoids simultaneous vanishing of the positions up to that time. Otherwise take a converging subsequence of boundary points with $`h`$ and derivative perturbations tending to zero. On a fixed finite interval extending to a time when the limiting size exceeds one, the scaled states are uniformly bounded by linear growth. Compactness and the closed graph property give the unique limiting trajectory just described. Its position norm has a positive minimum on that interval, a contradiction.

Choose an open ball of sufficiently small scaled derivatives with

```math
X''Y'-Y''X'\lt0 .
```

For instance center it at $`(X',X'',Y',Y'')=(p,0,0,p)`$ with $`p>0`$ small. Choose it small enough to ensure $`r(0)\le\eta h`$ throughout the disk. Since $`U/h^3`$ is bounded below by a positive constant times $`|X|+|Y|`$ and $`(D'+D)/h^3=O(h)(|X|+|Y|)`$, every start on the disk has $`F(0)>0`$ for sufficiently small $`h`$.

Fix the derivatives in that ball. If every start on the disk hit the exit surface, its first hitting time would be continuous. The finite-time flow is continuous at these starts by closed graph compactness and uniqueness for $`F>0`$. Strict crossing and the strict initial inequality then give continuity of the first time even through intervening relay tangencies. At the hitting time normalize the nonzero position vector to unit length. This gives a continuous map from the disk to the circle. On the boundary, following the trajectories through fractions of their hitting times gives a homotopy to the initial radial map, since the positions never vanish simultaneously. Its winding is one, impossible for a map extending over the disk.

Thus some start never hits the surface and stays in $`r\le h`$ forever. Taking $`h`$ small enough puts it in the strip of the convergence proof. Its trajectory converges to $`E`$ while $`F>0`$ at all finite times. Projection onto the four derivatives therefore covers an open ball. This gives the matching Hausdorff dimension lower bound four, and such starts exist arbitrarily close to $`E`$.

## Consequence for the original binary law

No compact invariant set in the original binary law attracts every start with $`F>0`$, even if attraction is only required pointwise. The trajectories just constructed force any such closed set to contain $`E`$. Invariance with equality would then supply a bounded complete binary past ending at $`E`$ by concatenation. The [scalar identity](flow-closures.md#why-the-graph-convention-matters) forces that past to be stationary, which requires fractional inputs and is impossible for the binary law. This rules out global attraction on the positive region. Local attracting sets away from the singular switch can still exist, as the [certified periodic orbit for Case 1026](flow-closures.md#coupled-optical-relays) illustrates.
