# Two cubic flows behind one scalar record

[Research guide](frontier-hidden.md) · [Symbolic checks](../research/frontier/cubic.py) · [Thin transitive examples](frontier-plykin.md)

Two real polynomial flows in three-space can have **connected neighborhood attractors of different topology**, positive topological entropy and exactly the same scalar records for all time. Both vector fields have total degree three, which is [sharp for the constant angular velocity construction](#why-this-angular-construction-needs-degree-three). The common sensor is the squared distance to a fixed axis. The first pair has no equilibrium on either attracting set. Four sufficiently close samples identify the full state in the first system and leave exactly three possibilities in the second. [One timed kick](#a-single-kick-or-weak-isotropic-noise) distinguishes all four possible states. Weak isotropic noise also separates the two systems in law.

The distinction uses the **whole attracting sets**. They attract uniformly from open neighborhoods and contain suspended horseshoes. They also contain attracting periodic orbits in the first construction, or a sink in the globally dissipative variant. In particular these sets are not transitive. The proof gives no chaotic physical measure. The [thin hyperbolic pair](frontier-plykin.md) also has transitivity and matching of marked periods.

## The equations

Write $`w=x+iy`$, $`S=x^2+y^2`$. Choose $`j=1`$ or $`3`$. Put

```math
 \begin{aligned}
 P(S,z)&=A'(z)-S,\qquad
 Q(S,z)=2a A(z)-2(a-1)zS,\\
 B(S,z)&=P(S,z)-\frac{\epsilon}{2a}F(z),\\
 \dot x&=x B(S,z)-(\Omega/j)y,\\
 \dot y&=y B(S,z)+(\Omega/j)x,\\
 \dot z&=Q(S,z)+\epsilon L C_j(x,y),\\
 C_1&=x(x^2+y^2),\qquad C_3=x(x^2-3y^2).
 \end{aligned}
```

Use these two choices of coefficients in separate experiments.

| Version | $`a`$ | $`A(z)`$ | $`F(z)`$ | First Betti numbers |
| --- | ---: | --- | --- | --- |
| Annular | $`8/5`$ | $`z^3+3z^2-11z/5+3/4`$ | $`10^{-6}-(z-1)^2`$ | 2 and 4 |
| Globally dissipative | $`2`$ | $`-z^3+10z^2-7z+3`$ | $`1`$ | 1 and 3 |

**Parameter quantifiers.** In either row one can take every sufficiently large $`\Omega`$ outside a locally finite exceptional set of frequencies in the large-frequency range, then every sufficiently large $`L>0`$, then every sufficiently small $`\epsilon>0`$. The choices for the two values of $`j`$ are identical. In particular rational coefficients exist. This is an existence theorem and a selection rule. No specific numerical triple of parameters is certified here. The annular proof needs only the local flow on a compact trapping region. The second version attracts all bounded initial conditions to an absorbing ball, while the two sets compared inside the balls are local attractors.

## Exact records and their multiplicities

For $`S>0`$ write $`q=\log |w|`$, $`\theta=j\arg w\bmod 2\pi`$. Both equations become

```math
 \dot q=B,\qquad
 \dot z=Q+\epsilon L S^{3/2}\cos\theta,\qquad
 \dot\theta=\Omega,\qquad S=e^{2q}.
```

Thus $`\pi(w,z)=(w^3/|w|^2,z)`$ maps the $`j=3`$ system to the $`j=1`$ system, commuting with physical time and preserving the scalar sensor $`S`$. This is a smooth triple covering away from the axis. The continuous extension fixing the axis still commutes with the flows by the equations there. We construct a compact trapping region $`W`$ downstairs and take its full preimage upstairs. Their maximal invariant sets project onto each other. Indeed every off-axis orbit lifts and cannot meet the invariant axis in finite time. Axis orbits lift on the axis itself.

In the annular construction $`z>0`$ everywhere. The value of $`S`$ and its first derivative give $`q,\dot q`$. At fixed $`S`$ the derivative of $`B`$ in $`z`$ is strictly positive on $`z>0`$ for small $`\epsilon`$, so these data recover $`z`$ smoothly. One more derivative recovers $`\dot z`$, hence $`\cos\theta`$. A third derivative of $`S`$ recovers $`\sin\theta`$ by differentiating this last formula. This gives a smooth inverse on the base in local coordinates, including when either trigonometric component vanishes. The four-entry derivative record embeds the compact base region. Consequently any four distinct sufficiently close sample times starting at zero give an embedding too. Replace the entries by successive divided differences. These converge in $`C^1`$ to the derivative record with the factorial normalizations by the integral or mean-value formula, uniformly in the relative gaps. Embeddings of a compact manifold with boundary are open in $`C^1`$. See the [general sampling argument](frontier-twelve.md#from-derivatives-to-irregularly-spaced-values).

Thus the common scalar record sees the positive-entropy dynamics. The threefold ambiguity persists for the entire noiseless signal. Each closed orbit of the base with angular winding $`m`$ has $`\gcd(m,3)`$ lifts, with periods multiplied by $`3/\gcd(m,3)`$. In particular the periodic saddle continuing the unperturbed saddle below makes one clock turn, so it lifts to one orbit with three times its primitive period. The marked data therefore differ even though all scalar histories agree.

## A Hamiltonian well inside the cubic system

Use $`\epsilon=0`$ for now. In $`(q,z)`$ define

```math
 H=S^{-a}(A(z)-zS),\qquad \rho=S^{-a}.
```

Then $`H_z=\rho P`$, $`H_q=-\rho Q`$. Planar area weighted by $`\rho`$ is preserved. With the full perturbation its instantaneous divergence relative to this area is **exactly** $`\epsilon F(z)`$. Indeed the forcing in $`\dot z`$ has no $`z`$ dependence and $`\partial_q\rho=-2a\rho`$.

For $`z>0`$ with $`A(z)>0`$ the unique radial minimum is at $`S_c=aA/((a-1)z)`$, and the minimum is

```math
 V(z)=-\frac{(a-1)^{a-1}z^a}{a^a A(z)^{a-1}} .
```

Its derivative has sign opposite to that of $`D=aA-(a-1)zA'`$. At a critical point $`S_c=A'`$. In the annular case $`D=-(z-1)(z-2)(z-3)/5`$. There are centers at $`z=1,3`$ and a hyperbolic saddle at $`z=2`$. The radial second derivative at the minimum is positive and the critical points of $`V`$ are nondegenerate. Here $`A>1/3`$ on the positive ray by completing the square in the quadratic and lower terms. The function $`V`$ tends to zero at both ends of this ray. Each strictly negative sublevel within $`z>0`$ is compact. This follows first from the bound on $`z`$ supplied by $`V`$ and then from the radial formula.

Write $`E_s=V(2)`$, $`S_s=A'(2)`$. The level $`E_s`$ contains two homoclinic loops meeting at the saddle. The left loop goes around the center at $`z=1`$. In particular the bounded planar component enclosed by each left periodic oval $`V(1)\lt E\lt E_s`$ is a disk. These facts follow by following the two radial roots over the corresponding interval where $`V(z)\le E`$. On the open left loop $`S\lt S_s`$. Indeed $`A'`$ is increasing on the positive ray, so $`H(S_s,z)>H(S_s,2)`$ for $`0\lt z\lt 2`$. The leftmost point of the loop lies at the radial minimum, below $`S_s`$. Neither branch can cross $`S_s`$.

For the dissipative row $`D=(z+3)(z-1)(z-2)`$. The same left well and saddle exist. On $`[0,2]`$ the polynomial $`A`$ is positive, as follows on $`[0,1]`$ from $`A\ge9z^2-7z+3`$ and on $`[1,2]`$ from $`A'>0`$. Here $`S_s=21`$, $`E_s=-1/21`$ and the left loop is particularly simple,

```math
 2S=21z\ \pm\ (2-z)\sqrt{21(4z-3)},\qquad 3/4\le z\le 2 .
```

Again $`S\lt S_s`$ off the saddle. No second well is needed in this row.

## The transverse homoclinic intersection

We give details of the frequency choices since a resonance of winding divisible by three and a transverse intersection must occur in the **same** system. The first-order calculations are the usual homoclinic and [subharmonic Melnikov method](https://doi.org/10.1137/S0036139995281317).

Along the exact perturbed equations $`\dot H=\epsilon G`$, where

```math
 G=\rho\left(\frac{QF}{2a}+L P S^{3/2}\cos\theta\right).
```

Let $`\gamma(t)`$ be the unperturbed left homoclinic, with a choice of time origin on a transverse section. The time-$`2\pi/\Omega`$ map has a hyperbolic fixed point at the saddle, persisting as a periodic saddle under small perturbation. At the section, the first variation of the unstable minus stable energy gap at phase $`\alpha`$ is

```math
 M(\alpha)=\int_{\mathbb R}
      G(\gamma(t),\alpha+\Omega t)\,dt .
```

To justify the formula, take the intersections of the nearby stable and unstable surfaces with the section at fixed phase. Subtract the energy of the periodic saddle with that phase. Integrate the difference of the energy derivatives backwards for the unstable branch and forwards for the stable branch. The subtracted terms cancel at the section. In the tails the differences of $`G`$ decay uniformly exponentially by hyperbolicity, and on bounded time intervals the branches converge smoothly. At zero perturbation $`P=Q=0`$ at the saddle, giving the displayed integral after division by $`\epsilon`$. The gap divided by $`\epsilon`$ extends smoothly through zero by smooth dependence of local invariant manifolds and their finite continuations to the section. Thus a simple zero gives a transverse intersection for all sufficiently small $`\epsilon>0`$.

Put $`b=3/2-a\ne0`$. The complex coefficient of the forcing in this integral, apart from $`L`$, is

```math
 C(\Omega)=\int_{\mathbb R} S^b P e^{i\Omega t}\,dt
  =\frac{-i\Omega}{2b}
    \int_{\mathbb R}(S^b-S_s^b)e^{i\Omega t}\,dt .
```

This follows by integrating the derivative of $`S^b`$. The last integrand without the exponential has a strict sign off the saddle, since $`S\lt S_s`$ there. It decays exponentially in both tails. Its Fourier transform is analytic in a strip and nonzero at zero frequency. Hence only a locally finite set of positive frequencies can annul $`C`$. At any other fixed frequency take $`L`$ large enough that the sinusoid exceeds the absolute value of the constant term. The simple zeros then give a transverse homoclinic orbit. By the [Birkhoff–Smale theorem, Theorem 5.3 in these notes](https://birnir.math.ucsb.edu/files/bjorn/class-documents/main.pdf#page=96), an iterate of the return map has a horseshoe in every sufficiently small neighborhood of the saddle and this orbit. Its suspension gives positive topological entropy.

## Resonant holes

Let $`T(E)`$ be the period on the left oval. It is analytic for $`V(1)\lt E\lt E_s`$, by analytic dependence of the orbit and transverse return time. It tends to infinity at the saddle. For each positive integer $`m`$ write

```math
 C_m(E)=\int_0^{T(E)} S^b P e^{2\pi i m t/T(E)}\,dt
   =\frac{-2\pi i m}{2b T(E)}
      \int_0^{T(E)}(S^b-S_s^b)e^{2\pi i m t/T(E)}\,dt .
```

Choose the time origin at the leftmost point of each oval. The last integral tends to the strictly signed homoclinic integral at frequency zero. For details, near the saddle take smooth Morse coordinates $`u,v`$ with $`H-E_s=-uv`$ and the left interior in the positive quadrant. The area form there is a smooth nonvanishing multiple of $`du\,dv`$. After interchanging coordinates if necessary, the equations are $`\dot u=c(u,v)u,\ \dot v=-c(u,v)v`$, with $`c`$ bounded above and bounded below by a positive constant. The flight time through a small square tends to infinity as $`uv`$ tends to zero. The integral of $`u+v`$ over this passage is at most twice the side length divided by the lower bound on $`c`$. This bounds the integral of $`|S^b-S_s^b|`$ by a constant times the side length. Away from the square use continuous dependence for bounded times, taking negative times for the returning half of the oval by periodicity of the exponential. This proves the claimed limit. Each analytic $`C_m`$ therefore has isolated zeros.

Fix any desired finite number $`n\ge1`$ of resonances. Choose a compact energy interval of positive length near the left center on which $`T'`$ never vanishes and $`F`$ is positive on the whole family of ovals. This is possible since $`T`$ is analytic and nonconstant, and $`F(1)>0`$. For every sufficiently large $`\Omega`$, the range of $`\Omega T(E)/(2\pi)`$ there contains at least $`n`$ distinct interior multiples of three. At these resonances

```math
 T(E_m)=2\pi m/\Omega,\qquad 3\mid m .
```

On any bounded frequency interval only finitely many $`m`$ occur. Excluding the finitely many corresponding zeros of $`C_m(E_m)`$ on that interval, together with the homoclinic exceptions, leaves the asserted choice of frequencies. We also exclude return times $`2\pi/\Omega`$ which give a unit multiplier at the right center in the annular version. Taking $`\Omega`$ sufficiently large avoids this.

For a chosen resonance use a time coordinate $`s`$ modulo one around the unperturbed oval, normalized by its period and starting at the leftmost point. Work on the clock section $`\theta=0`$. The map returning after $`m`$ clock turns has unperturbed expression

```math
 (E,s)\longmapsto (E,s+T(E_m)/T(E)).
```

At $`E=E_m`$ its first energy variation is

```math
 M_m(s)=\int_0^{T(E_m)}\frac{\rho QF}{2a}\,dt
           + L\mathrm{Re}\big(e^{-2\pi i m s} C_m(E_m)\big).
```

The formula follows by integrating $`\dot H`$ for this finite time, shifting the initial phase on the oval by $`sT(E_m)`$. Take $`L`$ large enough for simple zeros at **every** selected resonance and for the homoclinic intersection. Solve the phase increment equation with increment one and the zero energy increment equation divided by $`\epsilon`$. At a simple zero their Jacobian is invertible, since the phase derivative with respect to energy is $`d=-T'(E_m)/T(E_m)\ne0`$. The implicit function theorem supplies periodic orbits. Their primitive clock periods remain $`m`$ by continuity, since none of the first $`m-1`$ returns fixes the limiting point.

Both signs of $`M_m'`$ occur at the simple zeros. Choose $`d M_m'(s)\lt0`$. For the derivative of the returning map at that branch, the diagonal entries are $`1+O(\epsilon)`$, and the off-diagonal entries are $`\epsilon M_m'(s)+O(\epsilon^2)`$ and $`d+O(\epsilon)`$. Its eigenvalue discriminant is therefore negative. The determinant at the periodic point is

```math
 \exp\left(\epsilon\int_0^{T(E_m)}F(z(t))\,dt\right)>1
```

by the weighted area formula, since the orbit stays in the region $`F>0`$. Both eigenvalues have modulus greater than one. This produces a repelling orbit of each requested winding. Its three lifts are disjoint repelling orbits since $`3\mid m`$.

Each orbit admits a small smooth solid tube with the flow strictly outward along its boundary. To see this, in the two transverse coordinates at clock time $`t`$ let $`U(s,t)`$ be the linearized propagation from $`t`$ to $`s`$. It contracts exponentially backwards. The periodic quadratic form

```math
 v\longmapsto\int_{-\infty}^t \|U(s,t)v\|^2\,ds
```

has derivative $`\|v\|^2`$ along the linearized flow. Its sufficiently small positive levels have the same strict sign for the nonlinear flow about the orbit by the quadratic Taylor remainder of the vector field. Choose disjoint tubes, away from the saddle and its homoclinic orbit. These compact constructions persist for sufficiently small perturbations.

## An outer trapping boundary

### Annular version

Choose $`E_o`$ with $`E_s\lt E_o\lt0`$ sufficiently close to zero. The outer planar sublevel disk $`D_o`$ in $`z>0`$ contains both wells. The integral of $`\rho F`$ over the disk is strictly negative. Indeed the integral of $`\rho`$ over the entire negative region on this ray is

```math
 \frac1{2a}\int_0^\infty \left(\frac z{A(z)}\right)^a dz \lt 4 ,
```

using $`A>1/3`$ up to one and $`A\ge z^3`$ thereafter. The rectangle $`2\le z\le3,\ 50\le S\le100`$ is strictly inside the negative region and hence inside $`D_o`$ for the chosen energies sufficiently close to zero. There the integral of $`\rho(z-1)^2`$ with respect to $`dq\,dz`$ is at least $`100^{-a}(\log 2)/2>4\cdot10^{-6}`$.

Take the outer oval's period $`T_o`$ with $`\Omega T_o\notin 2\pi\mathbb Z`$. This is possible in the indicated energy interval since the outer period is analytic and diverges at $`E_s`$ by the same saddle calculation. On the outer torus average $`G`$ in both time along the oval and clock phase. The forcing averages to zero. The mean is

```math
 \bar G=\frac1{T_o}\int_{D_o}\rho F\,dq\,dz\lt0 .
```

Indeed $`dt=\rho\,dl/|\nabla H|`$ on the unperturbed oval, where $`dl`$ is arc length. Thus the integral of the autonomous variation is its weighted outward flux by the divergence theorem.

With $`t`$ the oval time modulo $`T_o`$, solve

```math
 (\partial_t+\Omega\partial_\theta)g=\bar G-G
```

on this torus. The constant clock mode has zero mean in $`t`$. For each of the only other modes, of order $`1`$ and $`-1`$, the scalar linear equation has a periodic solution by the choice of $`T_o`$. Extend $`g`$ smoothly to a neighborhood, with a cutoff away from the torus. On the nearby level $`H+\epsilon g=E_o`$ the derivative is $`\epsilon\bar G+O(\epsilon^2)\lt0`$ uniformly. This gives a solid torus with strictly inward boundary, a small deformation of $`D_o\times S^1`$. Its triple preimage is still a connected solid torus by the angular covering.

The right center persists as an attracting periodic orbit. For large $`\Omega`$ the unperturbed derivative over one clock cycle has a nonreal conjugate pair and no unit eigenvalue equal to one. The fixed point continues smoothly. The eigenvalues remain nonreal, and now the determinant is below one since $`F(3)\lt0`$. This orbit remains outside the tubes.

### Globally dissipative version

Take $`\epsilon L\lt1/20`$. The highest degree terms in $`(S+z^2)'`$ are

```math
 -2S^2-10Sz^2-8z^4+2\epsilon L z C_j .
```

Since $`2|z C_j|\le z^2 S+S^2`$, these terms are bounded above by $`-(S+z^2)^2`$. Writing $`r=\sqrt{S+z^2}`$, the remaining terms are at most $`120r^3+24r`$. Hence the sphere of radius 128, and every larger sphere, is strictly inward. The ball is absorbing and each forward solution exists for all positive time. Its preimage is the same ball. On the axis only the equilibrium at the unique real root of $`A`$ has a bounded complete orbit. Indeed $`A>0`$ up to its larger critical point and has negative derivative at its root. The root is a sink in the full flow since the transverse real part is $`A'-\epsilon/4\lt0`$ there.

The squared radius still identifies the base trajectory from a whole record. For any two off-axis trajectories with identical $`S(t)`$ the first equation gives identical values of $`A'(z(t))`$. By analyticity either their $`z`$ coordinates agree everywhere or they are reflections about $`c=10/3`$ everywhere. In the latter case summing the two $`z`$ equations gives

```math
 |8A(c)-4cS|\le 2\epsilon L S^{3/2}
```

because $`A''(c)=0`$. Since $`A(c)=1451/27`$, this is impossible at $`S\le30`$. But $`S>30`$ forever is impossible too, since $`\dot q\le 79/3-S`$. Thus $`z`$ agrees, and the cosine and sine of the common phase are recovered as before. The zero record on a compact invariant set comes only from the axial sink.

## What attracts and how to distinguish it

Delete the interior of a single repelling tube from the chosen outer region downstairs, and those of all three preimage tubes upstairs. The compact remainders are connected with strictly inward boundaries. In either version call the remainder $`W_j`$ and set

```math
 K_j=\bigcap_{t\ge0}\Phi_t(W_j).
```

Each $`K_j`$ is compact, connected and invariant with equality by nesting and injectivity. Compact nesting gives uniform attraction of $`W_j`$, and strict entry at the boundary gives attraction of an open neighborhood. The saddle and homoclinic orbit, and a horseshoe close to them, stay in the interior for small enough $`\epsilon`$. For the homoclinic orbit this follows from continuation on a bounded time segment and the local stable and unstable tails. The lifted set has positive entropy by projection onto this factor. Neither the sink nor the attracting periodic orbit described above is removed. Hence neither whole set is transitive.

The inclusion $`\Phi_t W_j\subset W_j`$ is a homotopy equivalence. The forward map is its homotopy inverse, by flowing for the intermediate times. The integer-time images form cofinal compact neighborhoods of $`K_j`$. By [continuity of Čech cohomology](https://webhomes.maths.ed.ac.uk/~v1ranick/papers/eilestee.pdf) its first rational Čech cohomology has the same rank as that of $`W_j`$. Each drilled solid tube increases the first Betti number by one. Indeed $`H_2`$ of the outer solid torus or ball vanishes, and by excision each tube contributes one relative meridian disk in degree two and zero relative homology in degree one. The homology exact sequence gives the claim, regardless of knotting. Starting with rank one or zero respectively proves the two rows of the table.

### An arbitrary finite list in a single cubic field

In the same construction request $`n`$ resonances. Upstairs, drill just **one of the three** preimage tubes for each of any $`r`$ chosen resonances, $`0\le r\le n`$. All these sets project onto the full maximal invariant set of the undrilled base. Indeed the open tubes are backward invariant, so one complete orbit cannot visit two disjoint tubes. If it visits a base tube, choose a lift visiting one of the retained preimage tubes. It can never enter a deleted one. A base orbit visiting no tube lifts without restrictions. Thus all these connected neighborhood attractors have the same signal set and their first Betti numbers run from 1 through $`n+1`$ in the annular version, or 0 through $`n`$ in the dissipative version.

These examples can be nested and have overlapping basins. The differing topology comes from the repelling orbits and their backward basins. The records alone do not measure their multiplicities. There is no continuum of distinct compact invariant neighborhood attractors in a **fixed** second countable metric flow under this uniform definition. Each attractor admits a compact neighborhood within its attracting region chosen as a finite union of closed rational balls in Euclidean space, or closures of finitely many members of a countable relatively compact basis in a locally compact metric space. It is the only maximal invariant set of that neighborhood by uniform attraction. More generally, without local compactness, use finitely many basis opens with union containing the attractor inside a uniformly attracted neighborhood. The same uniqueness of the maximal invariant subset holds directly.

There is also a transitivity obstruction here. On the annular model any two transitive compact invariant sets of **one** lifted flow with equal signal sets must be rotations of one another. A dense orbit on the first gives a dense projected orbit. Its match on the second belongs to the same three-element fiber, hence is the rotation of the first orbit. This gives inclusion of one rotated set in the other. Repeating in reverse gives equality, since all the rotations belong to a finite group. In the dissipative row every compact invariant neighborhood attractor must meet the axis. Otherwise there is a uniformly attracted open set eventually staying in a compact region away from the axis, impossible under the exact positive weighted divergence $`\epsilon`$ in $`(q,z,\theta)`$. Any such attractor then contains the axial sink and cannot be transitive unless it is just the sink.

## A single kick, or weak isotropic noise

Both tests here begin with **four passive samples in the annular example**. These determine $`S,z,\theta`$ on the base, including absolute phase. Wait until $`\theta=\pi/4`$, which takes less than one clock period. Four possibilities remain. No further passive sample can distinguish them.

**One calibrated kick identifies all four.** Translate the state by $`(\delta,0,0)`$ for any nonzero $`\delta`$. Immediately read the same sensor. Its new value is

```math
 S_{\rm new}= S+2\delta x+\delta^2 .
```

The four possibilities for the actual azimuth are $`\pi/4`$ on the base and $`\pi/12,3\pi/4,17\pi/12`$ upstairs. Their cosines have minimum pairwise separation $`(\sqrt6-\sqrt2)/4`$. Hence the four new readings are separated by at least

```math
 |\delta|\sqrt S\,(\sqrt6-\sqrt2)/2.
```

The radius has a strictly positive lower bound on the compact trapping region. The conclusion works for arbitrarily small kicks under exact measurement. The margin shrinks linearly with kick amplitude.

**Ambient noise separates the two systems in law.** Instead of the kick, at the same phase start independent standard Brownian forcing with coefficient $`\sigma>0`$ in each of the three Euclidean coordinates. To avoid any assumption on stochastic completeness of the annular equations, smoothly cut off the drifts away from a neighborhood of the trapping regions. The following short-time coefficients are independent of these extensions. The sensor is still $`S`$. Its quadratic variation rate is $`4\sigma^2 S`$ for either field. Its conditional means agree through order two in time.

In common $`(S,z,\theta)`$ coordinates the generator on a smooth local test function is

```math
 \begin{aligned}
 \mathcal L_j={}&2SB\partial_S+(Q+\epsilon L S^{3/2}\cos\theta)\partial_z
                    +\Omega\partial_\theta\\
  &+\frac{\sigma^2}{2}\left(4S\partial_{SS}+4\partial_S
                  +\partial_{zz}+\frac{j^2}{S}\partial_{\theta\theta}\right).
 \end{aligned}
```

This follows by the cylindrical coordinate expression for the Laplacian. First $`\mathcal L_j S=2SB+2\sigma^2`$. The two second iterates coincide too, with angular part $`2\epsilon L S^{5/2}B_z\cos\theta`$. Only the angular second derivative differs at the next step. At the common initial coordinates this gives

```math
 \mathcal L_3^3 S-\mathcal L_1^3 S
   =-8\sigma^2\epsilon L S^{3/2}B_z\cos\theta\ne0 .
```

Iterate [Dynkin's formula](https://lipas.uwasa.fi/~tsottine/lecture_notes/sde_sottinen.pdf) three times. The expected readings differ by this coefficient times $`t^3/6`$ plus $`o(t^3)`$. Indeed the first generator image is bounded and constant outside a compact set, the next two are smooth with compact support, and the original quadratic observation has finite moments over bounded times under the cutoff. Continuity and boundedness of the third image give the remainder. Thus every positive noise intensity separates the two conditional laws for sufficiently short positive times. This conclusion also holds for a mixture of the three possible lifted starting points, since the coefficient is identical for all three. It is an ensemble statement, with no assertion of certain identification from one noisy trace.

## Why this angular construction needs degree three

Within the following class the degree bound is sharp. Suppose a polynomial vector field of degree at most two on $`\mathbb R^3`$ has **constant angular velocity** about the vertical axis and projects through $`(r,\varphi,z)\mapsto(r,j\varphi,z)`$ to another polynomial field, with integer $`j\ge2`$. The projection identity is required away from the axis. It suffices to require it on any nonempty open subset there, by real analyticity and connectedness. Every compact invariant set on either side has zero topological entropy.

Indeed write the constant angular velocity upstairs as $`\omega`$. Subtract the planar rotation $`(-\omega y,\omega x)`$ from the first two components, leaving $`U,V`$. Since $`xV-yU=0`$, polynomial divisibility gives $`(U,V)=(xP_0,yP_0)`$ with $`P_0`$ affine. The projection is a local diffeomorphism off the axis, so all rotations through multiples of $`2\pi/j`$ preserve the field in the equivariant sense. In particular $`P_0`$ is invariant and thus depends only on $`z`$. The third component is a rotation-invariant polynomial for the same finite group. Through degree two, its only terms are a polynomial in $`z`$ and a multiple of $`S`$, with one possible exception when $`j=2`$. This follows by decomposing the terms in the plane into angular harmonics of orders zero, one and two. The exception consists of $`a_0(x^2-y^2)+2b_0xy`$. In quotient coordinates $`(X,Y)=(r\cos(2\varphi),r\sin(2\varphi))`$ this becomes $`\sqrt{X^2+Y^2}(a_0X+b_0Y)`$, incompatible with a polynomial on each coordinate axis unless both coefficients vanish.

Thus on both sides $`(S,z)`$ evolves by an autonomous planar polynomial equation and the angle rotates independently at constant speed. Given a compact invariant set, its planar projection is a compact invariant set for a surface flow. Cut the planar field off outside a larger disk and extend by zero on the two-sphere. [Young's zero-entropy theorem for continuous surface flows](https://doi.org/10.1016/0040-9383(77)90053-2) applies, or use the [positive-entropy dimension argument](frontier-three-limit.md#a-separate-dimension-bound-for-positive-entropy) in dimension two. The product of this compact projected system with a circle rotation has zero entropy. Its continuous image under $`(S,z,\varphi)\mapsto(\sqrt S\cos\varphi,\sqrt S\sin\varphi,z)`$ contains the original set, including any axis points. This proves the bound. It does not exclude other quadratic designs with variable angular velocity or a different observation map.

## Prior work and checks

Discrete symmetry projections and lifts of three-dimensional differential equations were studied by [Letellier and Gilmore](https://chaosbook.org/library/GL-Let01.pdf) and in [*The Symmetry of Chaos*, chapter 6](https://academic.oup.com/book/54776/chapter-abstract/422685974). The Hamiltonian perturbation arguments use standard [Melnikov theory](https://doi.org/10.1137/S0036139995281317). The claims to compare here are the simultaneous cubic degree bound on both sides, the scalar observability proof, the controllable list of resonant holes and their topological effect in the presence of a horseshoe. No priority claim is made.

Run `python research/frontier/cubic.py` from the repository root. The [symbolic verifier](../research/frontier/cubic.py) checks identities, inequalities and lifting arithmetic. It does not replace the analytic perturbation and topological proofs. No portrait or numerical simulation of an uncertified parameter choice is used.
