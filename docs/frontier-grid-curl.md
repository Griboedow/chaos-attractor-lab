# Identifying a compact drift without a common direction of rotation

[Observability](frontier-observability.md) · [Regular sampling](frontier-grid-law.md) · [Harmonic confinement](frontier-one-path.md) · [Exterior geometry](frontier-noise-loops.md)

A region of clockwise motion can coexist with another of counterclockwise motion. To identify a field in free space it suffices to have **nonzero horizontal curl somewhere**. The full law on an arbitrarily coarse time grid still suffices.

## Statement

Take the experiment of the [angle sampling theorem](frontier-grid-law.md#statement),

```math
 dX_t=b(X_t)\,dt+\sigma\,dW_t,\qquad
 H_t=\frac{x_t}{\sqrt{x_t^2+y_t^2}},\qquad X_t=(x_t,y_t,z_t).
```

Assume a smooth compactly supported velocity field in three-space, positive isotropic noise of possibly unknown strength, and an independent initial law compactly supported away from the sensor axis. Use the same time units in both models and define $`C_b=\partial_x b_y-\partial_y b_x`$.

**Theorem.** Suppose $`C_b`$ is nonzero somewhere in at least one of two models. If their angular laws agree on any positive initial time interval or on any common tail of any regular grid of positive spacing, then for some $`a>0`$, real $`d`$ and signs $`\epsilon,\eta`$,

```math
 F(x,y,z)=(ax,\epsilon ay,\eta az+d),\qquad
 b_2(Fp)=DF\,b_1(p),\qquad \sigma_2=a\sigma_1 .
```

Such changes preserve the law when applied also to the initial distribution. We make no claim of uniqueness of that distribution. All three ambiguities have geometric causes. The cosine ignores the sign of the second horizontal coordinate and all vertical motion, while an overall rescaling of both positions and noise preserves angles.

The [positive rotation case](frontier-noise-loops.md#statement) follows since any horizontal circle meeting a moving point has strictly positive circulation, forcing nonzero curl somewhere inside by Green's theorem. Positive rotation also fixes $`\epsilon=1`$. If the horizontal drift vanishes identically, arbitrary changes to the vertical drift are invisible from the same horizontal start. The present theorem leaves open the full classification when **both** curls vanish.

The new issue is separating the unobserved sign of $`y`$ without prescribing the direction of rotation and without a stationary probability on height. The following proof combines the [sign experiment in a trap](frontier-one-path.md#separating-the-two-horizontal-signs) with two compact height factors surrounding each word of operations.

## 1. Available operations

The [sampling theorem](frontier-grid-law.md) or [analytic continuation in time](frontier-noise.md#can-exact-agreement-recur-at-other-strengths) gives equality of the laws on the full half-line. Divide positions by $`\sigma`$, use $`\beta(u)=b(\sigma u)/\sigma`$ and retain coordinate names. By [quadratic variation](frontier-noise.md#an-angular-sensor-becomes-a-radial-measurement), the angular law gives the law of $`(x,|y|)`$. Take $`o=(R,d_0)`$ with $`d_0>0`$ and $`R`$ greater by more than one than both normalized support radii. Start from the conditional density at a fixed positive time over this folded horizontal point. The hidden variables are the sign $`s=\pm1`$ and height $`z`$, with an unknown conditional probability law.

Here are the operations used below, all acting backward on terminal functions. As in the [bridge proof](frontier-noise-loops.md#transition-densities-and-the-rapid-limit), conditional horizontal endpoint densities are continuous, with strictly positive initial marginal at $`o`$. Division by free horizontal kernels and taking limits are computations on the law. They do not require controlling the particle.

**Waiting.** Wait time $`t>0`$ from $`o`$ to $`o`$ requiring $`x>R-1`$ throughout. This gives the free heat semigroup $`P_t`$ on height, of variance $`t`$, independently of the horizontal path. Requiring in addition $`|y|>0`$ throughout gives identity on the sign after division by the known positive killed horizontal density. Without this additional requirement the sign matrix is $`a_t I+c_t J`$ with known positive coefficients and $`J`$ the exchange of signs. Indeed the first-coordinate kernel is killed at $`R-1`$ and the second-coordinate kernels are the free Gaussian densities for displacements zero and $`2d_0`$. Thus linear combinations give both identity and exchange with the same heat time. Letting time tend to zero realizes pure exchange. Averaging realizes a reset to a uniform sign.

**Rapid loops.** On the open upper half-plane in folded coordinates $`p`$, put

```math
 u_s(p,z)=(\beta_1(p_1,sp_2,z),s\beta_2(p_1,sp_2,z)),\qquad
 v_s(p,z)=\beta_3(p_1,sp_2,z).
```

For a polygonal path $`\ell`$ in this half-plane define $`I_{s,\ell}(z)=\int_\ell u_s(p,z)\cdot dp`$. Prescribe rapid segments along a loop $`\ell`$ based at $`o`$, dividing by the product of free horizontal Gaussian densities for unchanged sign. By the bridge limit this preserves sign and multiplies by $`m_{s,\ell}=\exp I_{s,\ell}`$. Opposite signs at two consecutive vertices cost an extra factor $`e^{-2p_2q_2/t}`$ for segment duration $`t`$, so those contributions vanish. Subtracting identity gives multipliers by $`k_{s,\ell}=m_{s,\ell}-1`$, smooth with compact support in height.

**Interior visits.** Travel rapidly along $`\ell`$ from $`o`$ to an interior point $`p`$ of the half-plane. Evolve for time $`t>0`$ requiring $`|y|>0`$ throughout, observe the folded endpoint $`q`$, weight it by a smooth cutoff compactly supported inside the half-plane and equal to one near $`p`$, then return rapidly via $`[q,p]`$ and the reversed path. Normalize rapid segments as above, and integrate over $`q`$. This preserves the sign. In sign $`s`$ it acts by the [interior visit formula](frontier-one-path.md#interior-visits-and-their-derivatives) with the trap coefficient set to zero. The formula and the following bounds refer only to finite durations and need no stationary law.

For clarity, multiply by $`e^{I}`$, $`I=I_{s,\ell}`$, the expectation at time $`t`$ from the signed position over $`p,z`$, killed at the sign boundary, of

```math
 \chi(q)e^{-I(w)-I_{s,[p,q]}(w)}f(w)
```

for terminal height $`w`$ and height test $`f`$. The killing constraint is observable. Endpoint density continuity follows by the bridge estimate since a Brownian bridge between two positive endpoints has probability zero of touching zero without crossing. All these operations preserve bounded continuous functions. Each visit is bounded on $`L^2(dz)`$ since its vertical kernel is bounded by a constant times $`e^{C|w-z|}g_t(w-z)`$, where $`g_t`$ is the free one-dimensional Gaussian density. This follows by the [full density bound](frontier-noise-loops.md#transition-densities-and-the-rapid-limit) before killing, with $`q`$ in a compact set.

## 2. A global choice of horizontal sign

Consider a finite word $`W`$ in the operations above, with deterministic sign routing by identity or exchange. Use both a first and a last multiplier of the form $`k_{s,\ell}`$. Restore the starting sign at the end if necessary. Differences and linear combinations of multipliers are understood in the corresponding operator products. Write $`W_s`$ for the resulting height operator starting in sign $`s`$ and put

```math
 a_s(W)=\int_{\mathbb R} (W_s1)(z)\,dz .
```

This is finite since the first multiplier has compact support. The law gives the average of these two numbers. Indeed prepend a sign reset and a wait of duration $`t`$, multiply the result by $`\sqrt{2\pi t}`$ and let $`t\to\infty`$. For any integrable $`f`$,

```math
 \sqrt{2\pi t}\,P_t f(z)\ \longrightarrow\ \int f(w)\,dw,
 \qquad
 |\sqrt{2\pi t}\,P_t f(z)|\le \|f\|_1 .
```

Thus the unknown starting probability drops out. The limit is uniform on compact sets by the Gaussian formula.

Place a second such word $`V`$ after $`W`$, separated by a sign-preserving wait of length $`t`$. For this fixed gap first apply the preceding integration procedure to the whole word. Now multiply by $`\sqrt{2\pi t}`$ for the middle gap and let $`t`$ grow. The result is

```math
 \tfrac12\left(a_+(W)a_+(V)+a_-(W)a_-(V)\right).
```

Indeed the normalized middle heat operation on $`V_s1`$ tends uniformly to the corresponding constant on the support of the last multiplier of $`W_s`$. All intervening factors are bounded on bounded functions and the first multiplier controls the outer integral. This is the reason for using compact factors at **both** ends.

Subtracting the product of the averages identifies every pairwise product of the half-differences. Hence all the ordered pairs agree across models up to one global exchange. If some difference is nonzero it fixes all others up to that choice. If all vanish, either choice works. Reflect the second horizontal coordinate of one model if needed.

We may now take the starting sign to be plus and use exchanges to choose either sign independently at each operation. In particular we have equality between models of

```math
 \int_{\mathbb R} k_{s,\ell}(z)
       \big(T k_{s',\ell'}\big)(z)\,dz
```

for any choices of the two ends and all intermediate words $`T`$ in individually signed operations. A sign exchange before the first compact multiplier or after the last is harmless. It just selects that sign or restores the initial one. Equivalently, exchange on both sides of any desired compact multiplier to use its opposite-sign value.

## 3. Identifying the height operators

By nonzero horizontal curl and Green's theorem some signed loop on one side of the folding line has nonzero circulation at some height. Take a small rectangle and an out-and-back connector from $`o`$. For that sign and loop the profile $`k=k_{s,\ell}`$ is nonzero. Its counterpart is nonzero too by the integral of $`k^2`$.

The [height reconstruction](frontier-noise-loops.md#recovering-the-height-coordinate) now applies. We spell out why the two required compact factors do not limit its tests.

- Every continuous function of $`k`$ supported away from the value zero can be approximated uniformly by $`k^2`$ times polynomials in $`k`$. The outputs have common compact support. Thus a single such function can be integrated, and products of such multipliers at opposite ends of arbitrary bounded words are available.
- These scalar integrals determine the range away from zero. Choose a common nonzero interior regular value $`c`$ by Sard's theorem. Multipliers approximating point mass at this value, integrated against Lebesgue measure, converge weakly to the finite measure with weights $`1/|k'(z_i)|`$ at the roots $`k(z_i)=c`$. This is change of variables on the inverse branches. Each model has at least two such heights. Positive heat waits between insertions and on both sides of the middle word give continuous kernels, as follows also by $`L^2`$ continuity of translated Gaussians.
- Place two insertions with a heat wait between them. The largest distance in the resulting finite exponential sum gives the separation of the two extreme heights and the product of their weights. Translate their midpoint to zero separately in each model, writing the endpoints as $`\pm r`$. Repeat with one such pair on either side of $`T`$ and further connecting waits $`u,v>0`$. Taking the coefficients at the largest distance on each side gives equality of the matrix elements $`\langle e_u,T e_v\rangle`$, where $`e_t=g_t(\cdot-r)+g_t(\cdot+r)`$. These vectors span a dense subspace of the even functions by the Fourier and Laplace argument in the linked proof.

Consequently all the signed words have equal compressions to the even height subspace. This conclusion includes the identity, the loop multipliers, each visit and their products with heat waits.

## 4. Recovering the drift

Take the right derivative in the duration of a signed visit at zero. In the notation above it is

```math
 D_{s,\ell,p}=e^I\left(
 \tfrac12\partial_z^2+v_s(p,z)\partial_z
 -\tfrac12\left(\mathrm{div}_p u_s+|u_s|^2\right)(p,z)
 \right)e^{-I}.
```

This follows by the [short visit calculation](frontier-noise-loops.md#a-short-visit-to-the-interior) before averaging the two signs. Killing contributes an exponentially small error by bounded drift and the positive distance to the sign boundary. The argument there by successive differentiation on smooth tests gives the even matrix elements of $`D_i`$ and $`D_iP_t D_j`$ for each positive $`t`$, where the indices may include all signed visit derivatives **and** all signed loop multipliers.

Apply the [reflection argument](frontier-noise-loops.md#resolving-the-remaining-height-reflection) to this family. Its hypotheses hold because the second-order coefficient is constant for visits and zero for multipliers. Each operator on the open positive height half-line has equal diagonal blocks and equal first-order or zeroth-order off-diagonal blocks $`B_i`$ in the even and odd decomposition. Subtracting the known even terms of the products gives $`B_iP_t^-B_j`$ with the odd heat kernel $`g_t(x-y)-g_t(x+y)`$, where here $`x,y`$ are positive heights. The kernel comparison there fixes all off-diagonal blocks up to one simultaneous sign, including when all derivative parts vanish. A single reflection of height implements that sign. All signed loop multipliers and all signed visit derivatives therefore agree in full after this alignment.

Finally take logarithms of the positive loop multipliers. Equality of loop integrals gives a horizontal gradient for the difference of the two drifts. Use a potential $`\phi`$ measured from $`(R,0)`$ in the physical horizontal plane at each height. The integral from the corresponding signed base point to $`(R,0)`$ vanishes along the exterior line, so the two signed formulas give the same smooth straight-segment potential across the fold. It has compact support. The [gradient calculation](frontier-noise-loops.md#separating-the-horizontal-signs-and-removing-a-gradient) applies from this point on without an orientation assumption. Equality of the signed visit derivatives supplies the missing vertical gradient and

```math
 \left(\tfrac12\Delta_{\rm space}+\beta^{(1)}\cdot\nabla\right)e^\phi=0 .
```

The maximum principle forces $`e^\phi=1`$ since it is one outside a compact set. Thus the aligned normalized fields coincide. Undo the vertical isometry, horizontal reflection and normalization to obtain the theorem.
