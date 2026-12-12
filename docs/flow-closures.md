# Attraction beyond the simulated flow traces

[Case index](attraction-audit.md#case-index) · [Four oscillators](#four-synchronematic-oscillators) · [Slider](#elastomer-slider) · [Optical relays](#coupled-optical-relays) · [Reproduction](#reproduction)

A trap obtained by **running time backwards** separates the four-particle dynamics from a repelling region. The same change of direction in the slider traces every route into its singular switch. These methods give a proper compact attracting set containing the limit set of the recorded initial condition in each model. Neither proof identifies the observed irregular cloud with that entire set.

## Four synchronematic oscillators

**Result for geometry 43.** The [printed-coefficient flow](synchronematic-research.md#exact-model-and-units) on the seven-dimensional torus has a proper connected compact attracting set. Its basin has full volume and contains the [archived initial state](../results/synchronematic/n4-cpu-extended/spectrum.json). The same conclusions hold under the physical half-turn identifications. The proof uses the printed negative third-harmonic sine coefficient in the orientation equation. The alternate positive-sign convention is outside this certificate.

### A repelling region with curved sides

Number the particles from one. Write $`T,C`$ for the two kernels $`F_\theta,F_\chi`$, $`w_{ij}=d_{ij}^{-3}`$ and $`M=\mu_{24}`$. The pair 2 and 4 has the largest weight. Use angular coordinates

```math
\begin{aligned}
d&=\theta_2-\theta_4, & t&=\theta_1-\theta_2, &
a&=\chi_1-\mu_{12},\\
u&=\chi_2-M,& z&=\chi_4-M-\pi .
\end{aligned}
```

Here $`d`$ is an angle, distinct from a distance $`d_{ij}`$. Put $`x=2d`$. The following low-degree function adjusts the width of the block according to the phase and orientation of the first particle.

```math
\begin{aligned}
1000H &= -64x-46x^2+\cos(a)\,G,\\
G&=(187+10x-132x^2)\sin(3t)\\
 &\quad+(-239-66x+123x^2)\sin(t)\\
 &\quad+(161-340x-49x^2)\cos(t)\\
 &\quad+(25+71x-58x^2)\cos(3t).
\end{aligned}
```

Take the closed block given by

```math
|d|\le0.57,\qquad |z|\le0.075,\qquad
|u|\le U(d,t,a)=2\arctan(0.15e^H).
```

All other angles are unrestricted. Each constrained angle uses the principal branch. The [interval check](../research/closures/flows_sync.py) verifies $`0<U<0.47`$ and strict outward motion on every face, including intersections of faces. The coefficients were selected by fitting outward inequalities. Only the interval check enters the proof.

### Checking the signs

The verifier bounds $`|T|<4.31`$ and $`|C|<6.72`$ on a half-circle partitioned into 32,768 equal arcs, sufficient by antiperiodicity. On either phase face the signed contribution from the strong pair is bounded below by

```math
w_{24}\big(T(0.57)-T(-0.57)\big)\cos(0.47)\cos(0.075)
>4.31(w_{12}+w_{14}+w_{23}+w_{34}).
```

This exceeds the other terms combined. On $`|d|\le0.57`$ we have $`-C(d)>2`$. Hence on the two $`z`$ faces the signed contribution of the strong pair is at least $`2w_{24}\sin(0.075)\cos(0.47)`$. The verifier compares this with the sum of the two remaining absolute bounds $`6.72w_{4i}|\sin(M+z-\mu_{4i})|`$, for $`i=1,3`$. Reversing the orientation of a pair axis changes neither product in its field.

For the curved faces use the derivative of $`\log|\tan(u/2)|-H`$. It equals

```math
\frac{\dot u}{\sin u}-H_d\dot d-H_t\dot t-H_a\dot a.
```

The code substitutes $`u=\pm U`$ and evaluates all terms involving particles 1, 2 and 4 together. The absolute error from omitting particle 3 is at most

```math
\begin{aligned}
&4.31\big(w_{23}|H_d-H_t|+w_{43}|H_d|+w_{13}|H_t|\big)\\
&\qquad+6.72\left(w_{13}|H_a|+
  w_{23}\left|\frac{\sin(M+u-\mu_{23})}{\sin u}\right|\right).
\end{aligned}
```

After subtraction the result exceeds **1/10** on both faces. Adaptive dyadic subdivision covers the $`(d,t,a)`$ domain with 23,566 accepted boxes in the reference run. Each box uses the entire interval for $`z`$. Simultaneously changing $`a,t`$ by $`\pi`$ preserves the equations and the width, so it suffices to cover $`|a|\le\pi/2`$. No angular assumption on particle 3 is needed.

### Volume and the basin

The divergence contribution of an unordered pair $`i,j`$ is

```math
-2w_{ij} g(\theta_j-\theta_i)\cos(\chi_i-\mu_{ij})\cos(\chi_j-\mu_{ij}),
\quad g(s)=7.421\cos s-2.073\cos(3s).
```

This follows by differentiating the kernels. The common phase direction contributes zero trace since the field is translation invariant in that direction. We have $`g(d)>5.3`$ in the block and $`|g|<6.75`$ everywhere. The pair 2 and 4 makes a positive contribution. Even after subtracting the maximal errors from the other five pairs, the divergence is greater than **one**.

Include the physical half-turn copies, applying $`(\theta_i,\chi_i)\mapsto(\theta_i+\pi,\chi_i+\pi)`$ independently. There are four disjoint blocks, distinguished by the orientation intervals for particles 2 and 4. The shifts on particles 1 and 3 preserve the primary block. Denote the union by $`B`$ and the complement of its interior by $`N`$. The strict signs imply $`\Phi_s N\subset\mathrm{int}\,N`$ for all positive times $`s`$. The complement is connected. Each block is a product of four circles and a closed three-ball after rescaling the $`u`$ coordinate. Paths crossing the interior may be rerouted on the connected boundary. Equivalently, if $`N`$ were disconnected, attaching each connected block along its connected boundary would preserve a separation, contradicting connectedness of the torus.

The nested images of $`N`$ therefore have a nonempty connected compact intersection $`K`$, invariant with equality and attracting $`N`$ uniformly by compactness. Its complement of attraction consists precisely of points whose entire forward orbits stay in $`B`$. These points remain a positive distance from $`K`$. Liouville's formula gives Jacobian determinant at least $`e^s`$ on the set that has remained inside $`B`$ for time $`s`$. The time map is one-to-one, so this set has volume at most $`e^{-s}\mathrm{vol}(B)`$. The exceptional set has volume zero. At the archived start $`|\sin(\chi_2-M)|>1/2`$, placing it outside all four blocks.

## Elastomer slider

**Result for Case 2222.** On the physical strip $`0\le\phi\le q=I/(1+I)`$ the [slider](lce-slider-research.md#exact-reduction-of-the-printed-equations) has a proper compact attracting set separated from the only singular switch. The regular basin includes the [initial upward section](../results/lce-slider/analytic-2222/spectrum.json), the later upward section used to draw the portrait, and in fact **every** upward crossing in the strip. It contains infinitely many periodic orbits and has positive topological entropy. Only two finite arcs and their common endpoint need to be removed to obtain a continuous forward semiflow. Every compact subset of this regular domain is attracted uniformly.

### Which switches can fail?

Write $`a=\dot v=k(d-u-\phi)-bv`$. On each side the displacement satisfies

```math
u'''=-A a-Bv-W'(u),\qquad
A=b+r,\quad B=k+br,\quad W(u)=kr\left(u^2/2+(q_s-d)u\right)
```

with $`(r,q_s)=(1,0)`$ in darkness and $`(1+I,q)`$ in light. Both formulas give $`W(0)=0`$. At a switch the displacement is twice continuously differentiable. Nonzero velocity gives a crossing. With zero velocity and nonzero acceleration, its sign on both adjacent intervals follows from Taylor's formula. Only $`E=(u,v,\phi)=(0,0,d)`$ is undetermined. An accumulation of switches also forces this state by Rolle's theorem.

For compactness arguments only, allow the thermal derivative on the switching plane to range between the two side values. This closed inclusion is obtained by permitting the light fraction to lie in $`[0,1]`$ there. Uniform limits of bounded solution segments solve the inclusion. Indeed the light fractions have a weak-star convergent subsequence, their limits agree with the fixed branch away from the plane, and the continuous factor $`1-\phi`$ converges uniformly. On regular segments the plane contacts are isolated, so this convention has no effect on the original differential equation almost everywhere. Local uniqueness there gives continuous dependence by the same compactness argument, including at a quadratic touch.

### No hidden accumulation into the singularity

In a neighborhood $`|u|<10^{-8},\ |a|<0.1`$ use

```math
L=va+\frac{b+2}{2}v^2+W(u)+1000uv-ua.
```

On each open branch

```math
\dot L=a^2+(1-r)va+(1000-B)v^2+
(1000+A)ua+Buv+uW'(u).
```

Here $`A<15,\ B<831,\ 0\le r-1<0.01`$ and $`uW'(u)\ge0.18|u|`$. Thus

```math
\dot L\ge \tfrac12a^2+160v^2+0.16|u|.
```

For example, bound the three cross terms respectively by $`a^2/4+0.0001v^2`$, $`a^2/4+1015^2u^2`$ and $`v^2+831^2u^2/4`$. The bound holds almost everywhere, including at times spent at $`E`$. Whenever $`v=0`$ and $`u\ne0`$, $`L>0`$ in this neighborhood since $`W(u)\ge0.18|u|`$.

A nonconstant segment reaching $`E`$ must have $`L<0`$ immediately before first arrival. Hence $`v`$ never vanishes there and $`u`$ has a single sign. In particular there is no incoming accumulation of switches. Also a regular solution cannot stay forever inside a sufficiently small closed ball about $`E`$. Otherwise integrating the inequality and using uniform continuity forces $`u,v,a\to0`$. Again $`L<0`$ eventually, so the velocity has one sign. An eventual single branch would have to tend to its own equilibrium, which lies on the wrong side of the switch.

### Two incoming arcs

Use backward time $`s`$ from $`E`$. In a fixed branch $`\phi=q_s+(d-q_s)e^{rs}`$. The mechanical response has kernel $`e^{bs/2}\sin(\omega s)/\omega`$ with $`\omega=\sqrt{k-b^2/4}`$, forced by $`k(d-\phi)`$. Its sign is positive for $`0<s<\pi/\omega`$.

* Going backwards into light, $`u`$ stays positive until $`\phi`$ exits through zero before $`s=0.04`$.
* Going backwards into darkness, $`u`$ stays negative until a single switch at $`0.46642530<s<0.46642534`$. There $`0.00410<du/ds<0.00411`$ and $`0.000353<\phi<0.000354`$. The **forward** velocity is negative.

The [Arb check](../research/closures/flows_slider.py) proves the second claim using the positive kernel to time 0.1, then covering the remaining interval by cells where either displacement is negative or its derivative is positive and the right endpoint remains negative. It brackets the final simple zero. The free dark solution used there is

```math
\begin{aligned}
u(s)&=d+pe^s+e^{bs/2}(B_0\cos\omega s+C_0\sin\omega s),\\
p&=-kd/(1-b+k),\quad B_0=-d-p,\quad C_0=-(p+bB_0/2)/\omega .
\end{aligned}
```

After this switch, let $`V`$ denote its backward speed, $`\phi_*`$ the thermal state, and $`s`$ the additional backward time in light. The concentration decreases to zero in less than 0.051. Until exit the displacement is bounded below by

```math
\frac{e^{bs/2}\sin(\omega s)}{\omega}
\left[V-\frac{k(\phi_*-d)}{\omega}\tan(\omega s/2)\right]>0.
```

This follows by replacing the force by its lower bound and the kernel exponential by its largest value in the negative integral. The verifier checks the bracket at 0.051. Consequently both arcs exit the strip before backward time **0.518**. There is no nonconstant complete past in the strip reaching $`E`$. A putative past with a final stationary interval would still have a first arrival from one of the two arcs.

### The attracting set

Remove the two closed arcs, including $`E`$, from the strip. The remainder is forward invariant by the first-arrival argument. Solutions exist for all future times there. The mechanical part is a stable linear filter with bounded input. The variation-of-constants formula gives a compact absorbing box, and the closure of its forward reach under the inclusion is bounded. One can also choose a positively invariant absorbing ellipsoid in the mechanical variables by solving the quadratic Lyapunov equation for the stable linear part. Let $`C`$ be this closed ellipsoid times the physical thermal interval.

Choose a radius $`\epsilon>0`$ whose closed ball about $`E`$ lies in the preceding local neighborhood. Let $`Q`$ consist of endpoints of inclusion segments of duration one in $`C`$, ending at distance at least $`\epsilon`$ from $`E`$. It is compact by bounded derivatives and closedness under uniform convergence. Every point in $`Q`$ is regular. If a segment on its way to a removed arc had previously passed through the singularity, its last nonconstant excursion back to the singularity would have both ends there. Backward continuation along either incoming arc rules this out. Thus an endpoint on a removed arc would extend to a first arrival at $`E`$ with a nonconstant past of length at least one, impossible by the exit bounds. Every regular trajectory enters $`Q`$ after absorption, since it cannot stay in the small ball forever. The entrance time is bounded on any compact set of regular initial states by continuous dependence, using a strict exit past radius $`\epsilon`$.

The closed forward hull $`G`$ of $`Q`$ still misses the removed arcs. To see the essential point, suppose states at times $`t_j`$ from $`Q`$ approach $`E`$. Take the last preceding times at distance at least $`\epsilon`$. At those times the states again belong to $`Q`$, by concatenating their length-one histories with the forward arcs. Pass to a convergent subsequence there. A bounded remaining time would give a regular trajectory reaching $`E`$. An unbounded remaining time would give a regular trajectory staying forever in the small ball. Both conclusions are impossible. A limiting state on another part of a removed arc is excluded directly by its length-one past in $`C`$.

Thus $`G`$ is compact and forward invariant in the regular domain. The intersection of its nested time images is nonempty, invariant with equality and attracts all regular compact sets uniformly. In particular it attracts a neighborhood of itself and stays a positive distance from the singular switch. The strip boundaries cannot occur on a bounded complete regular trajectory. For instance $`\phi=0`$ forces darkness throughout its past by variation of constants, and the only bounded complete past in that affine field is the wrong-side equilibrium. The argument for $`\phi=q`$ is identical. This also supplies a neighborhood in the ambient three-space. The next certificate proves positive entropy independently of the archived simulation.


### Positive entropy on the regular attracting set

The continuous flow on the compact attracting set has **positive topological entropy**. A subsystem of its upward return admits the following five-symbol itineraries. The self-loop and the five-step loop may be chosen independently after each return to A. This concerns an invariant subset and does not establish a positive exponent for a particular recorded trajectory.

Use $`(U,V,Y)=10^6(u,v,\phi-d)`$ and, at $`U=0,V>0`$, let $`X=(V-2Y)/100`$. The [interval certificate](../research/closures/flows_entropy.py) uses these disjoint closed rectangles in the section.

| Rectangle | Horizontal $`X`$ | Vertical $`Y`$ | Covered rectangles |
|---|---:|---:|---|
| A | [2.83, 3.54] | [−1, 4] | A, B |
| B | [2.38, 2.70] | [0, 4] | C |
| C | [3.97, 4.18] | [−3, 1] | D |
| D | [0.85, 0.99] | [−1.5, 2.8] | E |
| E | [2.78, 3.37] | [10, 14] | A |

Here the letter E names a rectangle disjoint from the singular switch. For each arrow the first return is continuous throughout the source. Its image lies strictly within the target's vertical range. The image of the left edge lies strictly to the right of the target and that of the right edge strictly to the left. The two flights per return last respectively less than 0.03 and between 0.11 and 0.57. All the indicated crossings are transverse.

#### Verifying each arrow

On a branch write $`Q=10^6(q_s-d)`$, $`\alpha=b/2`$, $`\omega=\sqrt{k-\alpha^2}`$, and set

```math
g(t)=e^{-\alpha t}\sin(\omega t)/\omega,\quad
a(t)=e^{-\alpha t}\cos(\omega t)+\alpha g(t),\quad
B=-\frac{k(Y_0-Q)}{r^2-br+k}.
```

Starting from a crossing, the exact solution satisfies

```math
\begin{aligned}
Y(t)&=Q+(Y_0-Q)e^{-rt},\\
U(t)&=Be^{-rt}-Q+(Q-B)a(t)+(V_0+rB)g(t),\qquad V(t)=U'(t).
\end{aligned}
```

Bisection proposes a time $`t`$. Interval bounds certify a radius $`R>0`$ such that throughout the input cell $`|U(t)|<R\inf |V|`$, with the infimum over the cell and $`[t-R,t+R]`$. The velocity has the required strict sign on this interval, proving existence and uniqueness of a root there for each input.

In light the root is the first one. While $`0<t<\pi/\omega`$ the convolution formula gives

```math
\frac{d}{dt}\frac{U(t)}{g(t)}=
-\frac{k\omega}{\sin^2(\omega t)}
\int_0^t e^{\alpha s}Y(s)\sin(\omega s)\,ds.
```

The integrand has at most one sign change, from negative to positive, since $`Y`$ increases. Thus the quotient starts at $`V_0>0`$ and either decreases or first increases and then decreases. In darkness the kernel and $`Y`$ stay positive through 0.11, proving negative displacement there since $`V_0<0`$. The remaining interval up to $`t-R`$ is checked in subintervals by direct evaluation, the mean value theorem, or positivity of velocity with negative right endpoint.

For propagation through a root, differentiate the fixed-time solution with respect to the two section coordinates. Correct its last two rows by subtracting the first row multiplied respectively by $`V'/V`$ and $`Y'/V`$ at the crossing. This is implicit differentiation of $`U=0`$. The code encloses these derivatives over the whole input cell and time bracket. The mean value theorem bounds the image from the center and the derivative, with the center's own flight-time error included. Applying this twice and checking the stated edge and height inequalities on subdivisions gives the table.

#### From coverings to dynamics

For any cyclic word of allowed transitions, identify each source and target rectangle separately with $`[-1,1]^2`$. Write $`(f_i,g_i)`$ for the return expressed in these coordinates for transition $`i`$. On the product of the closed squares use the continuous map with components

```math
x'_i=\mathrm{clip}_{[-1,1]}(x_i+f_i(x_i,y_i)-x_{i+1}),
\qquad y'_{i+1}=g_i(x_i,y_i)
```

with indices taken cyclically. Brouwer's theorem gives a fixed point. The strict edge inequalities exclude $`x_i=\pm1`$, so the fixed point realizes the exact itinerary. In particular there are infinitely many distinct periodic orbits, by taking cyclic words with one excursion through B and arbitrarily many consecutive visits to A. Every allowed bi-infinite path is a limit of periodic words because the graph is strongly connected. Compactness of the product of the rectangles and continuity of the returns then give a realizing trajectory. These trajectories stay on the attracting set. They have complete pasts in the compact union of the regular flight segments, which is attracted uniformly.

For a quantitative bound let $`\rho>1`$ solve $`\rho^5=\rho^4+1`$. The number of length-$`n`$ loops based at A grows at least as $`c\rho^n`$ for some $`c>0`$, by splitting according to the first loop of length one or five and applying induction. Distinct such words give distinct section itineraries. They are also uniformly distinguishable in continuous time. Indeed choose a small $`\eta<0.11/4`$ so the displacements at times $`-\eta,+\eta`$ around each upward crossing have opposite strict signs bounded away from zero, by compactness and transversality. Take $`\eta`$ small enough that motion over this time is less than a quarter of the distance between distinct rectangles. Two uniformly close trajectories through time $`0.60n+2\eta`$, both starting on the section, must then match every one of their first $`n`$ upward returns within $`\eta`$ and in the same rectangle. Each crossing forces a nearby crossing of the other trajectory by the two signs. Matching is unique and ordered by the spacing bound, applied in both directions. The words must agree. Hence distinct words give separated trajectories, proving

```math
h_{\mathrm{top}}(\Phi_1)\ \ge\ \frac{\log \rho}{0.60}.
```

Uniform continuity of the flow on the compact attracting set over times between zero and one allows the separation test to be made at integer times by reducing the separation distance.

## Coupled optical relays

**Results for the ideal binary law.** At [Case 1026](../results/light-operators/coupled-cpu-1026.json) there is a locally attracting periodic orbit. At [Case 3054](../results/light-operators/coupled-cpu-3054.json) the two cycles below are unstable. These claims concern exact first crossings in the [six-dimensional relay](coupled-operators-research.md), without smoothing the switch. They do not determine the limit sets of the archived starts.

Use $`m`$ for a crossing by $`x_-`$ and $`p`$ for one by $`x_+`$. Start on $`m\uparrow`$ with $`x_+>\delta_+`$. Each period is within $`10^{-12}`$ of the displayed value in thermal time.

| Case | Successive events | Least period | Certified return-map information |
|---|---|---:|---|
| 1026 | p↓ p↑ p↓ m↓ p↑ m↑ | 1.83788614044437 | Seventh power of the derivative has maximum absolute row sum below 0.9 |
| 3054 | m↓ p↓ p↑ m↑ | 0.17231548591616 | Real multipliers in (−3.29, −3.28) and (−1.20, −1.19) |
| 3054 | m↓ p↓ p↑ m↑ | 0.10233635516499 | Real multipliers in (−14.29, −14.28) and (−3.79, −3.78) |

### Multiple shooting with a certified event order

In the coordinate order $`(x_-,v_-,y_-,x_+,v_+,y_+)`$ the linear part $`L`$ consists of two identical diagonal blocks

```math
\begin{pmatrix}0&1&0\\-k&-b&k\\0&0&-1\end{pmatrix}.
```

Write $`P(t)=\exp(Lt)`$. The equilibrium $`e_i`$ of each extended affine branch has triples $`(h,0,h)`$ for its two heating inputs, initially 1 and 0. At an event, flip the input to the other oscillator. Use five free initial section coordinates and the successive flight times as unknowns. With cumulative times $`s_i`$, the endpoint of flight $`i`$ is

```math
x_i=e_i+P(s_i)(x_0-e_1)+
\sum_{j=1}^{i-1}P(s_i-s_j)(e_j-e_{j+1}).
```

The square residual $`R`$ imposes each switch position and closure of the five free coordinates. The [verifier](../research/closures/flows_optical.py) differentiates this expression using $`P'=LP`$. The center $`z`$ in each test is a vector of exact decimals. Take a box of radius $`10^{-10}`$ in every coordinate. Let $`C`$ be the inverse of the midpoint matrix of the derivative enclosure at the center. For $`J`$ enclosing all derivatives on the box, the code checks

```math
\|I-CJ\|_\infty<1/2,\qquad
-CR(z)+(I-CJ)[-10^{-10},10^{-10}]^n
\subset(-10^{-10},10^{-10})^n.
```

Hence $`w\mapsto w-CR(w)`$ has a unique fixed point there by contraction. The correction enclosure is refined three times, keeping the whole segment to the initial center in each derivative evaluation.

To certify the flights, divide each time interval in normalized dyadic cells. The signed distance of each position from its switch must have the prescribed strict sign. On the cell touching an imposed zero one may instead verify the velocity sign on the whole cell and integrate from the zero. This proves that each flight ends at the first event, that all events are transverse and that none are simultaneous. There is only one upward minus crossing per word, establishing minimality of the period.

For a flight lasting $`t`$, with incoming endpoint vector field $`f`$ and target position covector $`n^\top`$, the endpoint derivative is

```math
\left(I-\frac{fn^\top}{n^\top f}\right)P(t).
```

This follows by implicit differentiation of the hitting time. Multiply in flight order and restrict the result to the five section coordinates. At Case 1026 the seventh iterate is a contraction in a neighborhood by continuity. The intervening returns are continuous, giving local asymptotic stability for the original return and thus the periodic orbit. At Case 3054 the interval characteristic polynomial has opposite signs at the two ends of each listed interval. Each orbit is Lyapunov unstable by the linear instability criterion for a differentiable map. Uniform attraction of a neighborhood would imply Lyapunov stability by continuity over the finite initial time interval, so neither of these two cycles is such an attractor.

### Global scope and the singular switch

For both cases a separate result holds for the **closed relay graph**. Permit either heating fraction to range over $`[0,1]`$ when its controlling position equals threshold. In this interpretation the set $`K`$ of time-zero states of bounded complete solutions is a proper compact global attracting set. Its basin includes both archived starts. This conclusion uses all continuations at a singular switch.

Indeed, the linear part is exponentially stable and the two inputs are bounded. Variation of constants gives a uniform absorbing ball and bounds any bounded complete solution by the same constant. Solutions exist by taking limits of continuous relay approximations on compact time intervals. Bounded derivatives and weak-star compactness of the heating inputs give subsequences converging to solutions of the closed graph, since the input away from a threshold is eventually fixed locally. The same compactness argument for solutions on expanding intervals proves that $`K`$ is compact. It contains the certified cycles. Concatenating a complete past with any future proves forward invariance, and shifting a complete solution proves the converse inclusion. If attraction from a bounded set failed, shifting offending trajectories by times tending to infinity and extracting a diagonal limit would give a bounded complete solution with its time-zero state separated from $`K`$. This is impossible. In particular every global binary trajectory has all its limit points in $`K`$.

The closed and binary laws agree almost everywhere in time away from

```math
E=(\delta_-,0,\delta_-,\delta_+,0,\delta_+).
```

At a threshold, a nonzero velocity or acceleration fixes the adjacent signs in both time directions. If both vanish, the other oscillator still fixes its own sign unless the full state is $`E`$. Thus the input to the degenerate oscillator is determined on each side, with nonzero limiting third derivative $`k(h-\delta_\pm)`$ for binary $`h`$. This again fixes both adjacent signs. Contacts away from $`E`$ are isolated, with local uniqueness forwards and backwards. At $`E`$ the closed graph permits indefinite rest with fractional inputs.

### Both archived starts avoid the singularity forever

For either printed parameter set the **binary** equation has a unique global trajectory from the archived initial state. Its threshold contacts are isolated on every finite interval. This allows isolated tangencies or simultaneous events. It does not assert a uniform lower bound on all future flight times.

Put $`x=x_--\delta_-`$, $`y=x_+-\delta_+`$. Let $`f=H(y)-\delta_-`$, $`g=H(-x)-\delta_+`$. The jerk equations are

```math
P(\partial_t)x=kf,\quad P(\partial_t)y=kg,\qquad
P(s)=s^3+(b+1)s^2+(k+b)s+k .
```

Consider the quantities

```math
\begin{aligned}
U&=k(fy-gx), & D&=xy'-yx',\\
W&=x''y'-y''x', & F&=D'+D-W+U .
\end{aligned}
```

The function $`U`$ is continuous, piecewise linear and nonnegative. It vanishes only at $`x=y=0`$. Its derivative is $`k(fy'-gx')`$ almost everywhere, including under the closed law because an absolutely continuous function has derivative zero almost everywhere on each level set. Substitution gives

```math
\begin{aligned}
D''&=-W-U-(b+1)D'-(k+b)D,\\
W'&=U'-(b+1)W-kD,\\
F'&=-bF+(b-1)U.
\end{aligned}
```

Both cases have $`b>1`$. The [interval check](../research/closures/flows_optical.py) gives $`2.61<F(0)<2.62`$ for Case 1026 and $`60.39<F(0)<60.40`$ for Case 3054. Therefore

```math
F(t)=e^{-bt}F(0)+(b-1)\int_0^t e^{-b(t-s)}U(s)\,ds>0
```

at every finite future time. Since $`F(E)=0`$, all continuations avoid the only singular state. This proves the claim on the whole open set $`F>0`$, with the global bound supplied by the closed graph. On a bounded complete solution the initial term disappears when the lower integration limit tends to minus infinity. Hence $`K`$ is contained in $`\{F>0\}\cup\{E\}`$, and a bounded complete history ending at $`E`$ must have stayed there throughout its past.

### Why the graph convention matters

The optical set $`K`$ cannot itself be invariant with equality under a binary law, even allowing infinitely many switches and imposing the equation only almost everywhere. Indeed $`E\in K`$ has no nonconstant bounded complete past by the identity for $`F`$, and the constant past requires fractional inputs. If the set were invariant with equality, concatenating length-one predecessors of $`E`$ in the set would give precisely such a past.

There is also a genuine nonstationary way out of $`E`$ for the closed graph. Choose a small closed cube about the origin in $`(x,x',x'',y,y',y'')`$. On each open quadrant the sign of $`x^{(3)}`$ equals that of $`y`$, and the sign of $`y^{(3)}`$ is opposite to that of $`x`$. The absolute jerks are between $`3/4`$ and $`5/4`$ of the respective forcing magnitudes $`k|f|,k|g|`$. Such a cube exists by the jerk equations and strict positivity of the four forcing magnitudes.

Start at $`x=0`$ with the other five coordinates positive and arbitrarily small. While both displacements are positive, $`x`$ increases and $`y^{(3)}<0`$. If there is a switch before exit it must be a downward crossing by $`y`$, with $`y',y''<0`$. A strictly decreasing acceleration must become negative before the velocity can decrease past zero. Repeating the argument with signs and coordinates interchanged gives the cyclic order $`y\downarrow,x\downarrow,y\uparrow,x\uparrow`$ until exit.

Let $`\Delta_i`$ be a completed flight. Reflect the coordinate that just crossed at its start so its velocity and acceleration point in the positive direction. Its jerk is at least $`3c_i/4`$ on this flight, then bounded below by $`-5d_i/4`$ on the next, with $`c_i,d_i`$ the corresponding unsigned forcing magnitudes. At the end of the next completed flight this displacement vanishes. Dropping its positive initial displacement and velocity for that second flight gives

```math
0\ge \frac{3 c_i\Delta_i}{8}\Delta_{i+1}^2
       -\frac{5d_i}{24}\Delta_{i+1}^3,\qquad
\Delta_{i+1}\ge\frac{9c_i}{5d_i}\Delta_i .
```

Over four transitions the forcing ratios multiply to one. Thus every fourth duration grows by a factor at least $`(9/5)^4`$. Each individual duration, including the last partial one, is bounded by the acceleration range divided by the common lower jerk bound. Summing four geometric series backwards bounds the exit time independently of the small initial state.

Let the starts converge to $`E`$ and extract a limit of trajectories and exit times by compactness. Bounded speed and a fixed distance to the boundary ensure a positive limiting exit time. The limit starts at $`E`$ and reaches the boundary. From its last visit to $`E`$ before exit, it is a binary solution almost everywhere. There can be no first open flight starting exactly at rest there. Integrating the signed jerks three times would force $`x`$ to have the sign of $`y`$ and $`y`$ the opposite sign of $`x`$. Thus switches accumulate at departure. Prepending the stationary past and extending the future gives a complete bounded closed-graph solution. This proves nonuniqueness for the graph at $`E`$.

### Almost every start has classical flights for all time

A first grazing or simultaneous contact after finitely many transverse nonsimultaneous switches has a null set of possible initial conditions in six dimensions. The terminal state satisfies two independent affine constraints, either a position and velocity or both position constraints. Propagate it backwards in each possible preceding branch, with the total elapsed time as one extra parameter. At earlier transverse switches the implicit function theorem gives smooth hitting times. Countably many words and local charts suffice. Each resulting image has dimension at most five. Starts on either switching plane are already null.

The remaining danger is an infinite sequence of switches in finite time, necessarily accumulating at $`E`$ by local uniqueness and isolation elsewhere. Fix a bounded ball of starts and a finite time horizon $`T`$. All speeds are bounded there by some $`M`$. Up to a first accumulation, the regular time-$`t`$ map is injective by backward uniqueness. Its absolute Jacobian is

```math
\exp[-2(b+1)t].
```

The affine flights have this volume factor by their common trace. At a switch the derivative correction is $`I+(f^+-f^-)n^\top/(n^\top f^-)`$ with determinant one since the changed component is tangential. The formula holds on countably many smooth charts. The lower-dimensional pieces ending exactly at a switch at a prescribed mesh time can be discarded by the same backward parametrization.

If an accumulation occurs by $`T`$, the last mesh point strictly before it on a grid of spacing $`\epsilon`$ maps into the ball of radius $`M\epsilon`$ at $`E`$. The preimages have combined volume at most

```math
(1+T/\epsilon)e^{2(b+1)T}\mathrm{vol}(B_{M\epsilon})=O(\epsilon^5).
```

Let $`\epsilon`$ decrease to zero and exhaust the space and time by countably many bounds. Almost every start therefore has an unambiguous binary trajectory forever. For the two particular archived starts the separate identity above supplies a pointwise guarantee.

### The attracting sets of both relay models have zero volume

Repeat the null-set argument in reversed time on a finite interval. The affine derivatives remain bounded on bounded sets over this interval, and the Jacobian exponent changes sign. Almost every point of the optical attracting set has a unique regular past of length one, lying in the set by complete invariance. The backwards image of this full-volume subset is injective, belongs to the same set and multiplies volume by $`e^{2(b+1)}>1`$. Finiteness of volume forces $`K`$ to have volume zero.

The regular slider attracting set has the same property. In dimension three the grazing states have two affine constraints. Their swept set over time is null by the identical chart argument, and the compact attracting set already avoids the singularity. Thermal switching leaves normal velocity unchanged, so the determinant of each transverse correction is one. Backwards volume growth over a unit interval is at least $`e^{b+1}`$ since each branch has divergence $`-b-r`$. This again forces zero ambient volume.

## Reproduction

Run from the repository root with Python 3.12 and `python-flint==0.9.0`.

```sh
python research/closures/flows_sync.py
python research/closures/flows_slider.py
python research/closures/flows_entropy.py
python research/closures/flows_optical.py
```

The programs read the archived parameters directly. All decisive numerical inequalities use outward enclosures. The reference run covers 23,566 curved-face cells for the oscillators, eight dark-branch cells and 181 section cells for the slider and respectively 197, 725 and 1,062 flight cells for the optical words. A failed bound raises an exception. These checks cover the finite computations in the proofs above, with the compactness and dynamical arguments given separately.
