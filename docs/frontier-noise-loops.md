# Recovering a rotating drift from one angular sensor

[Noise experiments](frontier-noise.md) · [Local identification by derivatives](frontier-noise-rigidity.md) · [Research guide](frontier-hidden.md)

Let a smooth compactly supported velocity field in ordinary space rotate every moving point strictly in the positive direction about a fixed axis. A single scalar observation, the cosine of azimuth, then identifies the field up to scale and a vertical isometry from its **probability law** on any positive time interval with isotropic Brownian forcing. The field can be flat or exactly symmetric on open regions. The argument uses excursions arbitrarily far outside the original attracting region. It requires the global model, and gives no practical accuracy bound for rare excursions.

## Statement

Take the experiment of the [local theorem](frontier-noise-rigidity.md#experiment-and-hypotheses) with a smooth compactly supported drift $`b\not\equiv0`$, positive strength $`\sigma`$, global observation $`h=x/\sqrt{x^2+y^2}`$ and any compact initial law off the axis. Assume

```math
 xb_y-yb_x>0 \qquad \text{wherever } b\ne0 .
```

If the observed laws of two such models agree on $`[0,T]`$ for any $`T>0`$, then for some $`a>0`$, $`d\in\mathbb R`$ and $`\eta=\pm1`$,

```math
 F(x,y,z)=(ax,ay,\eta az+d),\qquad
 b_2(Fp)=DF\,b_1(p),\qquad \sigma_2=a\sigma_1 .
```

These transformations preserve the law when applied also to the initial distribution. The necessity statement concerns the field and the strength. We need no uniqueness of the initial law.

In particular, take **any** of the strictly rotating angle placements of the [thin pair](frontier-plykin.md) or [solid pair](frontier-solid.md). Cut off the field by a nonnegative smooth function supported in a small uniformly attracted neighborhood with strict rotation, equal to one near the attracting set. The angular recording laws then differ for **every** pair of positive strengths and arbitrary initial distributions on the respective attractors. Indeed the attractor is the largest compact invariant set contained in $`\{b\ne0\}`$. On each compact invariant subset there the time change is bounded above and bounded away from zero, so it remains invariant under the original flow and uniform attraction puts it inside the attractor. The asserted similarity would therefore identify nonhomeomorphic sets.

## Exterior experiments obtained from the law

Normalize positions by $`\sigma`$ as in the local theorem. Write $`(X,Z)`$ for horizontal and vertical coordinates in these units and $`\beta`$ for the normalized drift. The diffusion matrix is the identity. By [quadratic variation](frontier-noise.md#an-angular-sensor-becomes-a-radial-measurement), the observed law gives the law of $`(X_1,|X_2|)`$. By [analyticity in time](frontier-noise.md#can-exact-agreement-recur-at-other-strengths), equality extends to the entire positive half-line. Neither step requires the specified stationary initial distributions used elsewhere.

Choose an exterior horizontal point $`o=(R,0)`$ with $`R`$ exceeding both support radii by more than one, so that both drifts vanish on $`X_1>R-1`$. We use conditional densities of horizontal observations, including values on the line $`X_2=0`$. At such an endpoint the folded density is twice the unfurled one by continuity. Divide out that factor. At a fixed positive time start the comparison from $`X=o`$ by taking the joint density there and dividing by its positive marginal. The unobserved height has a conditional probability density $`\rho`$ which may differ between the two systems.

Between visits to $`o`$ one available operation is to wait time $`t>0`$ requiring $`X_1>R-1`$ throughout, ending at $`o`$. Divide by the known positive horizontal Brownian density for this event and endpoint. This leaves precisely the one-dimensional heat operator $`P_t`$ on height, by independence in the exterior. The horizontal density is continuous near the endpoints by the reflection principle.

Another operation is to follow a prescribed horizontal polygonal path rapidly. For a known signed segment $`p\to q`$, condition on the horizontal endpoints and divide the transition density by the free horizontal Gaussian. As the duration goes to zero the resulting operator on the terminal height function becomes multiplication by

```math
 \exp\left(\int_{[p,q]}\beta_h(\ell,z)\cdot d\ell\right),
```

where $`\beta_h`$ is the horizontal drift. The justification below includes the bounds for using several segments in succession.

### Transition densities and the rapid limit

Let $`g_t^{(m)}`$ be the free Gaussian heat kernel in dimension $`m`$ with covariance $`tI`$. The full transition density from $`u=(p,z)`$ to $`u+\delta=(q,w)`$ is $`g_t^{(3)}(\delta)`$ times the following expectation. Put $`\xi_s=u+s\delta+\sqrt t\,B_s`$, where $`B`$ is a standard three-dimensional Brownian bridge on the unit interval. The factor is

```math
 \mathbb E\exp\left(
  \int_0^1\beta(\xi_s)\cdot\delta\,ds+
  \sqrt t\int_0^1\beta(\xi_s)\cdot dB_s-
  \frac t2\int_0^1|\beta(\xi_s)|^2\,ds\right).
```

Indeed condition the [Girsanov density](https://math.stanford.edu/~ryzhik/STANFORD/STANF227-11/notes227-09.pdf) for free Brownian motion on its endpoint. The bridge has the representation $`dB_s=dU_s-B_s\,ds/(1-s)`$ for Brownian motion $`U`$, as follows by solving the linear equation and checking its Gaussian covariance. The variable $`\int_0^1 |B_s|/(1-s)\,ds`$ has all linear exponential moments by Jensen's inequality with probability density $`1/(2\sqrt{1-s})`$, since $`B_s/\sqrt{1-s}`$ is centered Gaussian with covariance $`sI`$. The martingale part has bounded integrand. Thus left-endpoint sums in the density formula converge in probability both under the free measure and for every fixed bridge, with uniformly integrable exponentials at bounded $`t,\delta`$ by the same bounds. Conditioning the sums first and passing to the limit gives the formula, continuous in both endpoints by the bridge representation. Its absolute factor is at most $`C_T e^{\|\beta\|_\infty|\delta|}`$ for $`0\lt t\le T`$.

After division by $`g_t^{(2)}(q-p)`$, integrate against the terminal function using $`w=z+\sqrt t\,N`$ for a standard normal $`N`$. The first term tends to the segment integral and the other terms tend to zero in probability, with uniform exponential moment bounds for fixed horizontal displacement. This proves the claimed limit for bounded continuous functions. In any finite concatenation of rapid segments one can use independent such normals and bridges for each, so all intermediate heights tend to the original height. The same bounds give dominated convergence for concatenations with fixed positive waiting times. They also justify continuity of all endpoint densities used here, including conditioning from the original compact initial law.

### How to keep the missing sign

Use the upper half-plane for the observed horizontal coordinates. Label the two possible signs by $`s=\pm`$. In the upper coordinates write

```math
 b_s(p,z)=(\beta_1(p_1,sp_2,z),s\beta_2(p_1,sp_2,z)),\qquad
 d_s(p,z)=\beta_3(p_1,sp_2,z).
```

Here signs act as numbers. For a path $`\gamma`$ put $`I_{s,\gamma}(z)=\int_\gamma b_s(\ell,z)\cdot d\ell`$. Consider a rapid loop with at least one intermediate vertex from $`o`$ back to $`o`$ with intermediate vertices strictly above the line. Divide by the product of free horizontal Gaussian densities between the observed vertices and by two for the initial choice of sign. Consecutive vertices with positive second coordinates $`v,v'`$ on opposite signed branches cost an additional Gaussian factor $`e^{-2vv'/t}`$ for segment duration $`t`$, so only the two constant signs survive. This gives multiplication by the profile

```math
 m_\gamma(z)=\tfrac12\left(e^{I_{+,\gamma}(z)}+e^{I_{-,\gamma}(z)}\right).
```

At intermediate returns to $`o`$ one can either use the exact endpoint density and restart the two-sign average, or maintain the same sign by approximating the return from the open upper half-plane. In the latter case first take the rapid limit at positive intermediate vertices and only afterwards move them to the boundary. The line integrals are continuous under this approximation. Thus one may concatenate loops **within** a common sign, as well as multiply independently averaged profiles. Piecewise smooth paths along or above the boundary follow by polygonal approximation, including the circular arcs below.

Some $`m_\gamma-1`$ is nonzero. At every height $`z`$ with an active point, take an upper semicircle centered at the origin through the radius of such a point, oriented counterclockwise, reached from and returned to $`o`$ along the boundary line. The difference $`I_{+,\gamma}-I_{-,\gamma}`$ is the full counterclockwise circulation on that circle. It is strictly positive by the angular sign condition. Thus the two exponentials differ, and their average and their mean square (repeat the loop with sign held fixed) cannot both equal one. This argument also identifies the active heights as exactly those where some profile differs from one. All profile differences from one are smooth and compactly supported.

### Observing products

Write $`M_g`$ for multiplication by $`g`$. For any finite word $`T`$ in the heat operators and loop multipliers the law determines $`\int\rho\,T1`$, by the Markov property and the endpoint density operations. The same holds for the additional interior visits constructed below. Linear combinations are allowed. Prepend a free exterior wait of length $`t`$ and multiply by $`\sqrt{2\pi t}`$. Since $`\sqrt{2\pi t}\,P_t\rho\to1`$ pointwise with bound one, this recovers

```math
 \int_{\mathbb R}(T1)(z)\,dz
```

whenever the first and last multiplications are compactly supported. In particular these data no longer depend on the unknown initial height density.

## Recovering the height coordinate

Choose a loop with $`k=m_\gamma-1`$ nonzero. Its counterpart in the second model is nonzero too by the integral of $`k^2`$. The two ranges coincide. Continuous functions of $`k`$ vanishing on a neighborhood of zero can be approximated uniformly on the combined range by polynomials without constant term, with all outputs supported in a common compact set. Thus the integrals of these functions coincide, which tests the range away from zero. Choose a nonzero common regular value $`c`$ strictly inside the range by Sard's theorem. The level set in each model is finite, with at least two points since $`k`$ returns to zero at both ends.

Approximate a unit point mass at $`c`$ by nonnegative continuous functions supported near $`c`$. Substitution on the finitely many inverse branches shows that a multiplication by these functions of $`k`$ under an integral converges to inserting a finite measure

```math
 \nu=\sum_i w_i\delta_{z_i},\qquad k(z_i)=c,\qquad w_i=1/|k'(z_i)|.
```

We use such insertions only separated from one another and the rest of the experiment by positive heat times. The kernels are then continuous near the relevant points and the limits follow by ordinary weak convergence.

Two insertions separated by a heat gap $`t`$, after multiplying by $`\sqrt{2\pi t}`$, give

```math
 \sum_{i,j}w_i w_j e^{-(z_i-z_j)^2/(2t)}.
```

The coefficients at distinct distances are individually determined by linear independence of exponentials in $`1/t`$. In particular the largest distance and the product of the two extreme weights are common to both models. Translate the heights in each so the extreme points are $`-a,a`$ with the same $`a>0`$.

Use such a pair of insertions on each side of an arbitrary middle word $`T`$, with additional positive heat gaps $`u,v`$ connecting the pairs to $`T`$. Extract the coefficient at the largest distance on both sides, varying the two internal heat times independently. Each extreme pair contributes just its weight product and the sum over its two orders. Dividing by the weight products gives

```math
 \langle e_u,T e_v\rangle,\qquad
 e_t(z)=g_t^{(1)}(z-a)+g_t^{(1)}(z+a).
```

Here the inner product is for Lebesgue measure. The span of these functions is dense in the even subspace of $`L^2(\mathbb R)`$. Indeed the Fourier transforms are proportional to $`\cos(a\xi)e^{-t\xi^2/2}`$. Orthogonality of an even function for all $`t>0`$ gives a zero Laplace transform in $`\xi^2`$. One can first include a fixed Gaussian factor to get a finite measure and use polynomial approximation in $`e^{-\xi^2/2}`$. The cosine vanishes only on a null set. Hence for every bounded middle word the two operators have the same compression to the even subspace. This conclusion includes finite positive-duration interior visits as justified below.

### When a loop profile breaks reflection symmetry

Identify functions with pairs of even and odd components on $`z>0`$, with the common normalization making this unitary. Heat has diagonal blocks $`P_t^+,P_t^-`$ with kernels $`g_t^{(1)}(x-y)\pm g_t^{(1)}(x+y)`$, both strictly positive for $`x,y>0`$. A multiplier has equal diagonal blocks given by its even part, and equal off-diagonal blocks given by its odd part.

The even compressions of $`M_m`$ identify each profile's even part. Those of $`M_m P_t M_n`$, subtracting the known even terms, give the products $`m_{\rm odd}(x)n_{\rm odd}(y)`$ by cancellation of the strictly positive odd heat kernel. Continuous kernels are determined pointwise. Thus all profiles agree up to a single simultaneous height reflection, which we now apply if needed.

If some odd part is nonzero, we have equality of **full** bounded middle operators. Indeed the accessible outer vectors include even functions and their products with the known multipliers, by taking linear combinations and limits on both sides of the word. Subtract the even parts to get odd vectors supported on any open interval where one odd multiplier is nonzero on the positive half-line. Applying heat to these gives a dense span of odd functions. Orthogonality would force the heat evolution of an odd function to vanish on that interval, hence everywhere by spatial analyticity of Gaussian convolution, and the original function to vanish by its Fourier transform. This proves the claim. The case where every profile is even is treated separately below.

## A short visit to the interior

Fix a point $`p`$ in the open upper half-plane and a polygonal path $`\gamma`$ from $`o`$ to $`p`$. Take also an optional loop $`\alpha`$ at $`o`$, using the common-sign convention through the loop and the outward path. After arriving rapidly at $`p`$, let the process run freely for time $`t`$. Observe the folded horizontal endpoint $`q`$, weight it by a smooth compactly supported cutoff inside the open upper half-plane and equal to one near $`p`$, and return rapidly along the segment $`q\to p`$ and the reverse of $`\gamma`$. Integrate over $`q`$. In the density normalization divide by the free horizontal factors for the rapid segments only and average the two initial sign choices. Equivalently, first take the rapid limits for each fixed $`q`$ in the support of the cutoff and then integrate.

Call this operator $`T_t`$. For a given initial sign $`s`$ it acts by the following rule.

1. Multiply on the left by $`e^{I_{s,\alpha}+I_{s,\gamma}}`$.
2. Apply the full diffusion semigroup for time $`t`$, started at $`(p_1,sp_2,z)`$, to a terminal function. At horizontal endpoint with folded coordinate $`q`$ and final sign $`s'`$ the terminal function is $`\chi(q)e^{-J_{s'}(q,w)}f(w)`$, where $`J_{s'}(q,w)=I_{s',\gamma}(w)+I_{s',[p,q]}(w)`$.

The operator is bounded on $`L^2`$ by the Gaussian density estimate above and convolution, uniformly for bounded positive times. Indeed the projected vertical kernel is bounded by a constant times $`g_t^{(1)}(w-z)e^{C|w-z|}`$ after the horizontal integration. Exterior heat gaps on both sides give a continuous kernel by continuity of translations of the Gaussian in $`L^2`$. This verifies applicability of the height reconstruction.

For a zero-duration interior visit this operator is $`M_{m_\alpha}`$, with the empty loop giving one. Its right derivative on smooth compactly supported $`f`$ is the differential operator

```math
 \begin{aligned}
 D_{\alpha,\gamma,p}
   &=\tfrac12\sum_{s=\pm}e^{I_{s,\alpha}}D_{s,\gamma,p},\\
 D_{s,\gamma,p}
   &=e^{I_{s,\gamma}}
    \left(\tfrac12\partial_z^2+d_s(p,z)\partial_z
        -\tfrac12(\mathrm{div}_p b_s+|b_s|^2)(p,z)\right)e^{-I_{s,\gamma}} .
 \end{aligned}
```

Indeed $`\nabla_q J_s(p,z)=b_s(p,z)`$ and $`\Delta_q J_s(p,z)=\mathrm{div}_p b_s(p,z)`$ by differentiating the straight-segment integral. Apply the diffusion generator to the indicated terminal function. The cutoff is constant near the initial horizontal position, and the horizontal second derivative and drift give exactly the displayed potential.

The derivatives can be used in matrix elements and also in products $`D_1 P_u D_2`$ with $`u>0`$. For clarity, the terminal function extended across the line is smooth with bounded derivatives for any smooth height test with bounded derivatives. Itô's formula twice gives the first-order expansion with uniform remainder $`O(t^2)`$ controlled by bounded derivatives through order four. For the product first differentiate the inner visit with respect to its time, then the outer one, using boundedness on bounded functions and Gaussian smoothing in between. Testing against smooth compactly supported functions justifies the limits. Thus when some profile is asymmetric, all these differential operators agree in full, and otherwise their even compressions and those of their indicated products agree.

## Resolving the remaining height reflection

Suppose now that **every** $`m_\alpha`$ is even. Each of the differential operators $`D=D_{\alpha,\gamma,p}`$ has leading coefficient $`m_\alpha/2`$. In the even and odd decomposition its matrix on the open positive half-line has the form

```math
 D=\begin{pmatrix} A&B\\ B&A\end{pmatrix},\qquad B=a(x)\partial_x+c(x).
```

Indeed $`\partial_z`$ exchanges even and odd components while multiplication has the block form used above. We work with tests supported away from zero so there are no boundary conditions in these local equalities.

The diagonal block $`A`$ is known from the even compression. For any two visit indices $`i,j`$, the compression of $`D_iP_t D_j`$ therefore determines

```math
 B_i P_t^- B_j
```

after subtraction of $`A_iP_t^+ A_j`$. Take $`t\downarrow0`$ to obtain $`B_iB_j`$ on compactly supported smooth tests in the open half-line. The convergence with derivatives follows by odd extension of the inner test and Gaussian smoothing. In particular $`B_i^2`$ has leading coefficients $`a_i^2`$ and $`a_i a_i'+2a_i c_i`$. Thus $`|a_i|`$ is known, and fixing a sign for $`a_i`$ on a nonzero interval fixes $`c_i`$ there too.

To check the signs globally use the kernel of the displayed product. For $`x,y>0`$ it is

```math
 (a_i(x)\partial_x+c_i(x))
 (-a_j(y)\partial_y+c_j(y)-a_j'(y))
 \left(g_t^{(1)}(x-y)-g_t^{(1)}(x+y)\right).
```

At $`x\ne y`$ divide by $`g_t^{(1)}(x-y)`$ and multiply by $`t^2`$. The limit as $`t\downarrow0`$ is $`(x-y)^2 a_i(x)a_j(y)`$, since the reflected Gaussian is exponentially smaller. Thus all the first-order coefficients agree up to a single simultaneous sign. Changing the height reflection changes exactly this off-diagonal sign for all the operators and preserves the even profiles.

If any $`a_j`$ is nonzero, fix a point $`y`$ in a nonzero interval of it. At a point $`x`$ where $`a_i(x)=0`$, use the same normalized kernel with multiplier $`t`$ instead of $`t^2`$. The limit is $`-(x-y)c_i(x)a_j(y)`$, determining $`c_i(x)`$ by taking $`y\ne x`$. Where $`a_i`$ is nonzero the square already suffices. If every $`a_i`$ vanishes, cancellation of the positive odd heat kernel gives all products $`c_i(x)c_j(y)`$, again fixing all coefficients up to one simultaneous sign. This finishes the reflection case, including the zero operators. Continuity supplies values at height zero. All profiles and all mixed infinitesimal visit operators now agree in full after one common height isometry.

## Separating the horizontal signs and removing a gradient

At an active height, choose a semicircle loop $`\alpha`$ with strictly positive difference of signed circulations as above. Write $`u_\pm=e^{I_{\pm,\alpha}}`$. We know their average and their mean square from the repeated loop, and the ordering $`u_+>u_-`$ by the orientation assumption. Thus the two values agree individually in the models. For any other loop $`\lambda`$, the profiles for that loop and for its same-sign concatenation with $`\alpha`$ give

```math
 e^{I_{+,\lambda}}+e^{I_{-,\lambda}},\qquad
 u_+e^{I_{+,\lambda}}+u_-e^{I_{-,\lambda}} .
```

Invertibility separates the two signs. Likewise the mixed visit operators with empty loop and with $`\alpha`$ separate both $`D_{s,\gamma,p}`$ coefficient by coefficient at that height. At inactive heights both horizontal fields vanish. The conclusions for the operators extend by continuity to the closure of active heights, and in the remaining open intervals both fields vanish with all derivatives. Therefore all signed loop integrals and all signed visit operators coincide everywhere.

Use subscripts 1 and 2 for the models. Vanishing of all horizontal loop integrals of their difference on each closed half-plane shows that

```math
 \beta_{2,h}-\beta_{1,h}=\nabla_h\phi,\qquad
 \phi(p,z)=I_{2,s,\gamma}(z)-I_{1,s,\gamma}(z)
```

in physical horizontal coordinates of sign $`s`$, with path from $`o`$ to the indicated point in folded coordinates. The difference is independent of the path. Taking the straight segment in the true horizontal plane shows that the potential is smooth across the line. It is zero at $`o`$ at every height and hence zero throughout the exterior of a large horizontal disk by connectedness there. It vanishes also at all sufficiently large absolute heights. Thus $`\phi`$ is compactly supported.

In true coordinates put

```math
 V_i=-\tfrac12\left(\mathrm{div}_h\beta_{i,h}+|\beta_{i,h}|^2\right),\qquad
 L_i^v=\tfrac12\partial_z^2+\beta_{i,3}\partial_z+V_i .
```

Equality of the signed operators reads $`L_1^v=e^\phi L_2^v e^{-\phi}`$ at each horizontal point. Comparing first derivatives gives $`\beta_{2,3}=\beta_{1,3}+\partial_z\phi`$. Comparing the constant terms then gives

```math
 \tfrac12\Delta\phi+\beta_1\cdot\nabla\phi+\tfrac12|\nabla\phi|^2=0,
 \qquad
 \left(\tfrac12\Delta+\beta_1\cdot\nabla\right)e^\phi=0 .
```

The latter bounded function is one outside a compact set. It is identically one by the maximum principle, or by applying Itô's formula up to exit from a large ball, which occurs almost surely for bounded drift. It follows that the normalized fields coincide. Undoing the height isometry and the noise normalization proves the theorem.

## Related inverse problems

[Albeverio and Marinelli](https://www.sciencedirect.com/science/article/pii/S0304414905000591) study recovery of a drift from transition densities observed outside a domain. [Clark and Crisan](https://doi.org/10.1007/s00440-025-01454-w) study recovery of diffusion states from imperfect observations. Here the available measurement is one scalar, the vertical coordinate remains hidden everywhere, and equality of recording laws is the hypothesis. The specific argument uses fast horizontal loops to construct functions of height and exterior heat evolution to compare their coordinates. The literature search does not establish historical priority.
