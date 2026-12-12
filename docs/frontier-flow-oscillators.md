# A smaller attracting set for the four oscillators

[Lab](../README.md) · [Model](synchronematic-research.md#exact-model-and-units) · [Earlier absorbing region](flow-closures.md#four-synchronematic-oscillators) · [Verifier](../research/frontier/flow_sync.py)

**Geometry 43.** A compact connected attracting set locks the relative phase of oscillators 2 and 4 to within 0.57 radians. The set has zero seven-dimensional volume and no equilibria. The relative phase of oscillators 4 and 3 winds forever, strictly faster than $`1/4`$ radian per unit time. These statements hold for the two different coefficient conventions in the source audit. Each of the two archived initial conditions enters the corresponding trapping region in at most one time unit.

This settles one identification question. With the printed coefficients the archived trajectory's omega limit **cannot equal** the [earlier larger attracting set](flow-closures.md#volume-and-the-basin). Whether it fills this smaller set, and whether there is positive entropy, remain separate questions.

## Two equations and two recorded starts

Keep all four centers fixed at the recorded geometry. The records use different origins, so the verifier compares pair displacement vectors. Use $`T=F_\theta`$, $`C=F_\chi`$. In the table the first four values multiply $`\cos x,\sin x,\cos 3x,\sin 3x`$ in $`T`$, the next four in $`C`$.

| Convention | Coefficients of $`T`$ | Coefficients of $`C`$ | Certified entry time |
|---|---|---|---:|
| [Printed equations](../results/synchronematic/n4-cpu-extended/spectrum.json) | 2.921, 2.070, −0.781, 0.312 | −5.351, 0.223, 3.009, −1.359 | 1/2 |
| [Repository NumPy branch](../results/synchronematic/n4-repository-cpu/spectrum.json) | 2.92076, 2.06954, −0.78064, 0.312294 | −5.35098, 0.222, 3.00884, 1.359334 | 1 |

The trapping, divergence and winding inequalities hold even when each of the eight coefficients varies independently between the displayed endpoint values. The finite-time entry calculations are separate for the two recorded choices. This robustness result does not decide which coefficient convention best represents a physical oscillator.

## The forward block

Number particles from one. The weights $`w_{ij}`$ are inverse cubes of the center distances, $`\mu_{ij}`$ are the bearings and $`M=\mu_{24}`$. This time place **both** orientations of the strong pair near $`M+\pi`$. Write

```math
\begin{aligned}
d&=\theta_2-\theta_4, & t&=\theta_1-\theta_2, &
a&=\chi_1-\mu_{12},\\
u&=\chi_2-M-\pi, & z&=\chi_4-M-\pi, & x&=2d.
\end{aligned}
```

Use principal representatives for constrained angles. Define

```math
\begin{aligned}
1000H&=-57+39x-63x^2+\cos(a)\,G,\\
G&=(135-106x-115x^2)\sin(3t)\\
 &\quad+(-353-86x+166x^2)\sin t\\
 &\quad+(118-247x-66x^2)\cos t\\
 &\quad+(-13+170x-33x^2)\cos(3t),\\
U&=2\arctan(0.15 e^H).
\end{aligned}
```

The closed block $`P`$ has three constraints,

```math
|d|\le0.57,\qquad |z|\le0.075,\qquad |u|\le U(d,t,a).
```

The remaining angles have no constraints. The verifier gives $`-0.675<H<0.46`$ and $`0.15<U<0.47`$. The recorded alternative start uses the half-turn copy obtained by shifting $`\theta_4,\chi_4`$ together by $`\pi`$. These simultaneous half turns are physical identifications of the equations.

## Checking all boundary faces

On the entire circle $`|T|<4.32`$, $`|C|<7.04`$. For $`|d|\le0.57`$, $`T(d)>1.13`$ and $`-C(d)>1.92`$. Set $`D=0.57`$, $`R=0.075`$. On each phase face the signed inward contribution from the strong pair exceeds the sum of all possible opposing contributions, by

```math
w_{24}(T(D)-T(-D))\cos(0.47)\cos(R)
> 4.32(w_{12}+w_{14}+w_{23}+w_{43}).
```

The same comparison on each $`z=\pm R`$ face is

```math
1.92w_{24}\sin(R)\cos(0.47)>
7.04\sum_{j=1,3} w_{4j}|\sin(M+z-\mu_{4j})|.
```

For the curved faces use $`\log|\tan(u/2)|-H`$. Its directional derivative in the **negative** of the forward field is

```math
-\dot u/\sin u + H_d\dot d + H_t\dot t + H_a\dot a.
```

On each face substitute $`u=\pm U`$. Evaluate the part from particles 1, 2 and 4 using the equations and subtract the following upper bound on the absolute contribution of particle 3,

```math
4.32(w_{23}|H_d-H_t|+w_{43}|H_d|+w_{13}|H_t|)
+7.04\left(w_{13}|H_a|+w_{23}
\left|\frac{\sin(M+u-\mu_{23})}{\sin u}\right|\right).
```

The result exceeds $`1/100`$ uniformly. This proves strict inward motion in positive time, including intersections of faces. The sign of the terms from the pair 1 and 4 in this negative field differs from that in the [earlier calculation](flow-closures.md#checking-the-signs). Keeping that sign is essential.

The test covers $`(d,t,a)`$ by dyadic subdivision (1,159,220 accepted cells), taking the full interval for $`z`$ in every cell. The half-turn of oscillator 1 leaves $`H`$ invariant, so $`|a|\le\pi/2`$ suffices. The last coefficient of $`C`$ has opposite signs in the two conventions. For fixed coordinates the tested directional derivative is affine in this coefficient. Checking its two endpoints with the remaining coefficients in independent intervals covers the full range without treating two occurrences of the same coefficient as unrelated.

## Certifying entry into the block

The computation uses eight unreduced angles. Subtraction of the common phase velocity has no effect on a phase difference. The global kernel and weight bounds give component speeds below 11. For step $`h=1/100`$ use a box about the current interval enclosure with 0.11 added to each radius. It contains every intermediate state during that step.

Let $`V`$ denote the unreduced vector field. At any initial box $`X`$ compute normalized derivatives $`b_k`$ recursively by truncated power series,

```math
b_0=X,\qquad
b_{k+1}=\frac1{k+1}[s^k]\,
 V\!\left(\sum_{j=0}^k b_j s^j\right).
```

This follows by comparing coefficients of $`x'=V(x)`$. The verifier uses $`b_0,\dots,b_9`$ at the current box and $`b_{10}`$ evaluated on the expanded box. Taylor's theorem with remainder gives the enclosure at the next time by evaluating this polynomial at $`h`$. Every arithmetic operation on coefficients uses outward Arb enclosures. The two starting vectors and both parameter sets are read or specified at printed precision, with the corresponding machine input values enclosed as well.

After 50 and 100 steps respectively the verifier certifies

```math
|d|<0.15,\qquad |u|<0.11,\qquad |z|<0.052.
```

The last coefficient sign is **fixed** during each integration. Because $`U>0.15`$, both trajectories are then strictly inside the block in their respective coordinates. Continuous dependence over these finite times also certifies an open neighborhood of each start in the basin.

## Volume and winding

Write $`b_1,b_3`$ for the sine coefficients of $`T`$ and $`c_1,c_3`$ for the cosine coefficients of $`C`$. The pair contribution to divergence on the seven-dimensional torus is

```math
-2w_{ij}g(\theta_j-\theta_i)\cos(\chi_i-\mu_{ij})\cos(\chi_j-\mu_{ij}),
\quad g(v)=(b_1-c_1)\cos v+(3b_3-c_3)\cos(3v).
```

This follows by differentiation, since the common translation direction contributes zero trace. The verifier establishes $`g(d)>5.3`$ on the constrained interval and $`|g|<6.75`$ everywhere. The strong pair has both cosines negative in primary coordinates, so even after taking the worst possible signs for every other pair,

```math
\mathrm{div}\,V\le
-2w_{24}(5.3)\cos(0.47)\cos(0.075)
+2(6.75)\sum_{\{i,j\}\ne\{2,4\},\, i\lt j} w_{ij}<-1.
```

The nested images of $`P`$ have a compact connected nonempty intersection $`K_+`$. It is invariant with equality and attracts $`P`$ uniformly by compactness, including a neighborhood of itself by strict inward motion. Liouville's formula bounds the volume of $`\Phi_s P`$ by $`e^{-s}\mathrm{vol}(P)`$, so $`K_+`$ has zero volume.

The angular speed bound follows from

```math
\frac{d}{ds}(\theta_4-\theta_3)
\ge 1.13 w_{24}\cos(0.47)\cos(0.075)
-4.32(w_{14}+w_{43}+w_{13}+w_{23}+w_{43})>\frac14.
```

The weight of pair 3 and 4 occurs in both velocities. Every trajectory in the block returns to the section $`\theta_4-\theta_3=0\bmod2\pi`$ in at most $`8\pi`$ units. The lower speed bound also rules out convergence to an equilibrium. The four physical half-turn copies are disjoint in the seven-torus, with their own invariant attracting sets, and correspond to the same trap after physical identification.

## Why the earlier attracting set is too large

First, $`K_+`$ projects onto an entire four-torus. Choose the free coordinates $`t,\theta_3-\theta_2,\chi_1,\chi_3`$. Inside $`P`$ fix $`d=u=z=0`$ to get a four-torus of initial states. Flow this torus for any finite time and project back to the free coordinates. This map is homotopic to the identity by varying the elapsed time. It is onto by degree one. The compact nested images of $`P`$ thus meet every fixed projection fiber, so their intersection meets it as well. In particular $`K_+`$ has Hausdorff dimension at least four.

Now use the printed coefficients and denote the earlier complement of the reverse block by $`N`$ and its attracting set by $`K_-`$. The whole forward block lies in $`N`$. In a reverse-block copy near the same two orientation centers, the phase difference would have to be within 0.57 of $`\pi`$, incompatible with $`P`$. Therefore $`K_+\subset K_-`$.

The larger set projects onto a six-torus. Fix $`\chi_2=M+\pi/2`$, leaving the other six independent coordinates free. This entire torus lies in $`N`$. Apply the preceding projection argument, now dropping just $`\chi_2`$. Thus $`K_-`$ contains every value of $`\chi_4`$ in its projection, while $`K_+`$ keeps $`\chi_4`$ in a single short arc. Even after including all half-turn copies the resulting arcs omit open intervals. The inclusion is strict in either interpretation.

The printed archived trajectory has its entire omega limit in $`K_+`$. It cannot fill $`K_-`$. This is an exclusion about the complete attracting sets, independent of the apparent dimension of any three-coordinate rendering.

## Reproduction

Run from the repository root with Python 3.12 and `python-flint==0.9.0`.

```sh
python research/frontier/flow_sync.py
```

The verifier uses the angle and interval conventions of the [earlier script](../research/closures/flows_sync.py). It checks the kernel bounds, all faces, divergence, phase speed and both finite-time entries. The fitted polynomial serves only to specify the block. The test makes no use of sampled long-run trajectories.
