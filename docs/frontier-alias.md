# Identifiable at every frame rate, yet hidden for exponentially long times

[Observability](frontier-observability.md) · [Single-grid theorem](frontier-grid-law.md) · [Two clock intervals](frontier-sampling.md) · [Numerical and symbolic checks](../research/frontier/sampling.py)

Suppose an observer knows the exact state at each tick of a camera. How long might it take to tell two compactly supported rotation fields apart? At a fixed frame rate even the full coordinates can be almost useless for a period exponential in the inverse noise variance. In the example below one well-timed **angular** reading off the grid makes the error go to zero.

## One pair of smooth fields for each chosen grid

Fix the spacing $`\Delta>0`$, choose $`\omega>0`$, $`\lambda>0`$, $`0\lt \rho\lt 1/2`$ and work in cylindrical coordinates. Write $`e_r,e_\theta,e_z`$ for the unit vectors. Use a smooth cutoff $`0\le\chi(r,z)\le1`$ equal to one on the closed tube

```math
 |r-1|\le\rho,\qquad |z|\le\rho
```

and supported inside the open tube of twice the radius. For $`j=0,1`$ put

```math
 \omega_j=\omega+\frac{2\pi j}{\Delta},\qquad
 b_j=\chi(r,z)
 \big[-\lambda(r-1)e_r+\omega_j r e_\theta-\lambda z e_z\big].
```

Both fields vanish near the axis and outside a compact set. Both rotate strictly positively wherever nonzero. They have the same attracting unit circle, with a different period. This is a lower bound for drift identification even in a simple periodic system. It does not construct an exponentially hard pair with different attractor topologies.

Start at $`r=1,z=0`$ and the same fixed angle $`\theta_0`$. Give the models independent-coordinate isotropic Brownian noise of the same strength $`\sigma>0`$. Define

```math
 \tau=\frac{\log 4}{\lambda},\qquad C=\frac{\rho^2}{128\tau},\qquad
 \sigma^2\le\frac{\lambda\rho(1-\rho)}4.
```

**Theorem.** For the laws of the full vector of states sampled at $`n\Delta\in[0,T]`$,

```math
 \boxed{\quad
 \|P_0-P_1\|_{\rm TV}
 \le \min\{1,\ 4\lceil T/\tau\rceil e^{-C/\sigma^2}\}.
 \quad}
```

Use total variation normalized to lie in $`[0,1]`$. The bound also applies to the angular readings and to any common observation channel. Even choosing a subset of ticks adaptively from previous readings cannot help. In particular with equal prior odds the optimal error tends to $`1/2`$ as $`\sigma\downarrow0`$ for $`T\le \exp(c/\sigma^2)`$ with any fixed $`0\lt c\lt C`$. Indeed the optimal error is $`(1-\mathrm{TV})/2`$ by taking the set where one likelihood exceeds the other. The bound is conservative and no matching upper time estimate is asserted.

## Coupling until the first excursion

Inside the tube, Itô's formula gives

```math
 \begin{aligned}
 dr &=\left[-\lambda(r-1)+\frac{\sigma^2}{2r}\right]dt+\sigma\,dW_1,\\
 dz &=-\lambda z\,dt+\sigma\,dW_2,\\
 d\theta_j &=\omega_j\,dt+\frac{\sigma}{r}\,dW_3 .
 \end{aligned}
```

The drivers are independent standard Brownian motions by orthogonal rotation of the driving noise and the Brownian martingale characterization. Conversely these equations give the desired Cartesian laws up to exit. Couple both models with exactly the same three drivers there, then extend them by their original SDEs. Radii and heights agree and the angle difference is $`2\pi t/\Delta`$. At each grid time before exit the full observed states are identical.

Divide time into blocks of length $`\tau`$, extending the last block if needed. On a block require both of the first two drivers to have absolute increments from the start bounded by $`\rho/(8\sigma)`$ throughout. Integration by parts gives

```math
 \left|\sigma\int_0^s e^{-\lambda(s-u)}\,dW_u\right|
 \le 2\sigma\sup_{0\le u\le s}|W_u|\le\rho/4
```

with times and drivers reset at the block start. Up to the first exit, the radial Itô correction contributes at most $`\sigma^2/(2\lambda(1-\rho))\le\rho/8`$. If both initial deviations are at most $`\rho/2`$ they stay at most $`7\rho/8`$, ruling out exit by continuity. At the end their bounds improve to $`\rho/8+\rho/4+\rho/8=\rho/2`$, since $`e^{-\lambda\tau}=1/4`$. Induction now works for all the blocks.

The reflection principle for each signed Brownian maximum and the Gaussian tail bound $`\Pr(N(0,1)\ge u)\le e^{-u^2/2}/2`$ for $`u\ge0`$ give a failure probability of at most $`4e^{-C/\sigma^2}`$ per block. Take a union bound and use the coupling inequality to conclude.

## A single off-grid observation

For a fixed $`t_*=(m+1/2)\Delta`$ with a nonnegative integer $`m`$, choose $`\theta_0=-\omega t_*`$. The two noiseless readings are $`+1`$ and $`-1`$. At this fixed time both noisy states converge in probability to their noiseless positions, by the Lipschitz bound and Grönwall's inequality. The sign of this one reading therefore gives error tending to zero. Alternatively use any common starting angle with $`\cos(\theta_0+\omega t_*)\ne0`$.

The same rotating-frame coupling for global linear rotations, without the cutoff and with a common isotropic linear damping, gives exact aliases on the grid forever. Those drifts are outside the compact class. For our compact pair the [single-grid theorem](frontier-grid-law.md) recovers the continuous recording law from the exact discrete one, and [horizontal curl](frontier-grid-curl.md) distinguishes the two fields at each fixed positive noise. Indeed in their common tube the angular velocities differ, and a similarity preserving this unique attracting cycle and the direction of rotation cannot change its period. Thus arbitrarily poor finite-time discrimination is compatible with exact uniqueness.

The relevant clocks in the [trapped problem](frontier-grid-trap.md) have a different spectral analysis. The [two-interval result](frontier-sampling.md) gives another way to rule out exact aliases in both classes.
