# The same periodic data, from positive volume to zero

[Lab](../README.md) · [Exact gap checks and sampler](../research/frontier/volume.py) · [All binary64 starts](frontier-observations.md) · [A different ambiguity in the plane](frontier-combs.md)

**What can a perfect periodic-orbit census miss?** Even with every multiplier at every differentiable periodic point, every Lyapunov exponent of the physical measure and the full Hausdorff dimension, it can miss whether the attracting set occupies any volume.

For every integer $`N\ge1`$ we construct a continuum of autonomous Lipschitz maps indexed by $`q\in[0,1]`$. Their phase space is $`\mathbb R/\mathbb Z\times\mathbb R^2`$. Each has a compact connected global attractor, with empty interior and Hausdorff dimension three. The restrictions to the attractors are topologically conjugate. These are the data they share.

| Quantity | Value |
| --- | --- |
| Topological entropy | $`\log 4`$ |
| Fixed points of iterate $`n`$ | $`4^n-1`$, including one common pinch point |
| Multipliers of iterate $`n`$ at every other such point | $`4^n,2^{-n},2^{-n}`$ |
| Physical Lyapunov spectrum | $`\log4,-\log2,-\log2`$ |
| Distance between trajectories from **any common start**, at **all times** | at most $`2^{1-N}`$ in the product maximum metric |

At $`q=0`$ the volume in these coordinates is **one eighth** and the physical measure is absolutely continuous. For every $`q>0`$ the volume is **zero** and the measure is singular. Even among the zero-volume examples there are continuum many distinct bi-Lipschitz types. The distinction is visible in a logarithmic correction to the critical Hausdorff gauge.

## A history stored in a Cantor set

Start with $`[0,1]`$. At stage $`j\ge1`$ delete the open central fraction $`p_j`$ from every surviving interval, where

```math
 p_j=\begin{cases}
 (j+1)^{-2}, & j\le N,\\
 (1-q)(j+1)^{-2}+q/((N+1)(j+1)),& j>N.
 \end{cases}
```

Write $`C_q`$ for the limit. Set $`W_j=\prod_{i=1}^j(1-p_i)`$, $`W_0=1`$, $`\ell_j=2^{-j}W_j`$ and $`g_j=\ell_{j-1}p_j`$. These are total remaining length, single interval length and single gap length, respectively. Every point in $`C_q`$ has a unique infinite left/right address. The set is compact, perfect and nowhere dense.

When $`q=0`$, telescoping gives $`W_j=(j+2)/(2j+2)`$. For any $`q`$, putting $`\beta=q/(N+1)`$ gives

```math
 W_j\sim c_q(j+1)^{-\beta},\qquad 0\lt c_q<\infty.
```

Indeed $`p_j-\beta/(j+1)`$ is summable and the sum of the squares converges. Expand $`\log(1-p_j)=-p_j+O(p_j^2)`$ and use the convergent difference between harmonic sums and logarithms. Hence $`|C_0|=1/2`$ while $`|C_q|=0`$ for all other cases.

## Two differentiable prefix maps

For bit $`i`$ define $`\phi_i`$ on $`C_q`$ by prepending $`i`$ to the address. It sends the endpoints of any stage-$`j`$ gap to those of a stage-$`j+1`$ gap. To extend it, put $`\rho_j=g_{j+1}/g_j`$. Since

```math
 \rho_j=\tfrac12(1-p_j)p_{j+1}/p_j,\qquad
 1/6\le \rho_j<1/2,\qquad \rho_j\to 1/2,
```

the following continuous derivative is everywhere between $`1/12`$ and $`1/2`$. Use value $`1/2`$ on $`C_q`$ and on each gap with fractional position $`s\in(0,1)`$ use

```math
 \frac12-\left(\frac12-\rho_j\right)\frac54\left(1-(2s-1)^4\right).
```

For the ratio bound, $`p_j`$ decreases, $`p_j\le1/4`$ and $`p_{j+1}/p_j\ge((j+1)/(j+2))^2`$, including the transition at $`N`$. Continuity at accumulation points follows from $`\rho_j\to1/2`$.

This prescribed derivative integrates to the desired prefix map. On a gap the integral is the new gap length, since the averaging factor has integral one. On any level-$`j`$ interval the remaining Cantor portion has length $`2^{-j}|C_q|`$. Its contribution is exactly the Cantor length in the target level-$`j+1`$ interval. Add the integrals over all gaps inside that interval. Thus the endpoints match throughout, once the leftmost endpoint is fixed at zero for $`i=0`$ and $`1-\ell_1`$ for $`i=1`$. Continuity and density of endpoints in $`C_q`$ prove the claim, even in the positive-length case.

Outside $`[0,1]`$, clamp $`x`$ to the nearest endpoint $`e`$ and use $`\phi_i(e)+(x-e)/(2(1+|x-e|))`$. The two functions are globally continuously differentiable, bounded between $`-1/2`$ and $`3/2`$, and contract distances by at least a factor of two. Both $`\phi_i`$ and $`x\phi_i'(x)`$ are bounded.

## The map and its exact attracting set

For a phase $`t\in[0,1)`$ put $`Tt=4t\bmod1`$, $`h(t)=\sin(\pi t)`$, and write $`\lfloor4t\rfloor=2i+j`$. Define

```math
 F_q(t,w)=
 \left(Tt,\ h(Tt)\left(\phi_i(w_1/h(t)),\phi_j(w_2/h(t))\right)\right).
```

At $`t=0`$ set the new vector to zero. At each seam the scale $`h(Tt)`$ vanishes. The one-sided values therefore agree. On each open sector the derivatives are bounded by the bounds on the prefix functions, $`x\phi_i'(x)`$ and $`h(Tt)/h(t)\le4`$. Segment integration sector by sector proves global Lipschitz continuity. At the pinch take $`w=0`$ and approach phase zero from either side. The two one-sided derivatives of each fiber coordinate are zero and $`-4\pi(1-\ell_1)`$, so differentiability fails there.

The attracting set is exactly

```math
 A_q=\{(t,h(t)u,h(t)v):u,v\in C_q\}.
```

It is compact and path connected, since every fixed-address curve contains the pinch. Every nonpinched point has a preimage obtained by reading its two leading bits, deleting them and putting the indicated digit before its phase. The pinch maps to itself. This proves equality invariance. The block $`S^1\times[-1,2]^2`$ traps strictly, even absorbing the whole phase space in one update. In the normalized coordinates $`w/h(t)`$ the first update gives bounded coordinates. Each subsequent update contracts distances to a corresponding address by a factor at most one half, or hits the pinch permanently. This proves uniform attraction. The complement is dense in every nonzero slice. Integration gives volume $`|C_q|^2\int_0^1 h(t)^2\,dt=|C_q|^2/2`$.

Changing the two addresses to the same addresses in a different $`C_{q'}`$ defines a homeomorphism of attracting sets. It respects the dynamics including the pinch. Even with **identical ambient initial states** the trajectories stay uniformly close. Indeed, the two prefix maps for a fixed bit agree off the level-$`N-1`$ intervals, as the earlier gaps and their images agree. Each of these intervals is sent into the same level-$`N`$ interval under either parameter. The uniform difference is at most $`2^{-N}`$. In normalized coordinates the error therefore obeys $`e_{n+1}\le e_n/2+2^{-N}`$ until a seam resets it to zero. Rescaling cannot increase the error. All finite approximations through level $`N`$ agree exactly.

## Entropy, periodic points and physical measure

Code a two-sided sequence of four symbols by using its future as base-four phase digits and splitting each successive past digit into the two address bits, most recent first. This is a continuous surjection onto $`A_q`$. Leading-digit ambiguity affects the update only when the image is pinched. The full shift therefore factors onto this map. The phase map is itself a factor, so both entropy bounds are $`\log4`$. The coding also gives mixing and dense periodic points.

There are $`4^n-1`$ base fixed points of $`T^n`$. Every nonzero one has a unique periodic lift by contraction, and the zero phase contributes only the pinch. Near a nonpinched periodic orbit use normalized coordinates. The return is locally a product, with base derivative $`4^n`$ and two fiber derivatives $`2^{-n}`$ by the prescribed derivatives on $`C_q`$. These statements include **all** periodic points in the phase space, by global attraction.

Take the uniform independent law on two-sided four-symbol sequences. It projects to uniform phase independent of two fair Cantor addresses. This invariant probability has full support. The ergodic theorem on the shift gives generic points almost everywhere. By disintegration, for almost every phase at least one choice of past is generic. All states above that phase have the same limiting time averages by contraction. This proves a full Lebesgue basin. For $`q=0`$, equal cylinder masses are normalized length on $`C_0`$. Thus the density is $`4/h(t)^2`$ on the attracting set away from the pinch and zero elsewhere. For $`q>0`$ the support has volume zero.

For almost every phase the normalized chart and inverse have subexponential derivative growth along the orbit. Indeed the probability that $`h(T^n t)<e^{-\varepsilon n}`$ is summable for every positive $`\varepsilon`$. Apply Borel–Cantelli for a countable sequence tending to zero. The fibers are bounded on the attracting set, so changing charts leaves the three exponents unchanged. The normalized derivative on the support is diagonal away from the seams, with entries $`4,1/2,1/2`$.

## Full dimension, distinct metric geometries

For small radii define $`f_\beta(r)=r^3(\log(e/r))^{2\beta}`$. The Hausdorff measure with this gauge is strictly positive and finite on $`A_q`$. For the upper bound cover the phase by $`O(1/\ell_n)`$ arcs and the fibers by $`4^n`$ pairs of cylinders. Each piece has diameter $`O(\ell_n)`$. The resulting cost is bounded because

```math
 4^n\ell_n^2(\log(e/\ell_n))^{2\beta}=O(1).
```

For the lower bound restrict the physical measure to phases between one quarter and three quarters. The product parametrization there is bi-Lipschitz. Take $`\ell_n\le r<\ell_{n-1}`$. Each coordinate interval of length $`O(r)`$ meets only a bounded number of level-$`n`$ intervals, since their interiors are disjoint and $`\ell_{n-1}/\ell_n\le8/3`$. A ball has mass at most a constant times $`r4^{-n}`$, bounded by a constant times $`f_\beta(r)`$. Summing over any cover gives the lower bound. This proves dimension three. Different powers of the logarithm have ratios tending to zero or infinity. A bi-Lipschitz map can change this gauge cost by only a constant factor, so different $`q`$ yield inequivalent metric spaces.

## A three-dimensional drawing

The portraits embed a smaller absorbing block in ordinary space. For $`\theta=2\pi t`$ rotate $`w-h(t)(1/2,1/2)`$ by $`7\theta`$ to obtain $`(u,v)`$. Set

```math
 \rho=4+1.3\cos(5\theta)+u,\qquad
 (X,Y,Z)=(\rho\cos\theta,\rho\sin\theta,1.3\sin(5\theta)+v).
```

The drawing uses the smaller absorbing block $`S^1\times[-1/2,3/2]^2`$. There $`\rho\ge4-1.3-1.5\sqrt2>0`$. The angle recovers the phase and the remaining transformations are invertible. This chart is bi-Lipschitz on the smaller block. The Euclidean volume at $`q=0`$ becomes $`\pi`$, since the Jacobian is $`2\pi\rho`$, the two coordinates are symmetric about their midpoint and $`\int h(t)^2\cos(10\pi t)\,dt=0`$. All other members still have zero volume. The drawing samples the limiting Cantor addresses to finite precision. Pixel coverage cannot establish a volume claim.

## Reproduction

Run `python research/frontier/volume.py`. The script checks rational cylinder and gap identities, the integral of the gap profile, equal coarse scales and the finite volume formula. It also supplies the deterministic address sampler for the [paired portrait](../README.md). The limit, dynamics and measure statements use the arguments above.
