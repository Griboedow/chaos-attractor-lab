# When every binary64 start gives the same orbit

[Tube construction](frontier-volume.md) · [A complementary rounding example](frontier-islands.md#one-rounding-cell-meets-two-basins) · [Proof guide](frontier.md)

**Theorem.** There exist two everywhere differentiable globally Lipschitz maps on $`S^1\times\mathbb R^2`$ such that

- every finite binary64 initial triple gives **exactly the same real trajectory at every future time** in both maps, including the derivative at every visited point,
- the two compact global attracting sets are connected and mixing, with Hausdorff dimension three, dense periodic points and identical periodic multipliers everywhere,
- one attracting set has positive volume, while the other has zero volume.

The conclusion includes subnormal inputs. Take the circle coordinate modulo one. Exclude NaN and infinities. No iteration is rounded in this theorem. The maps are fixed once for the whole finite set of inputs. Their difference concerns initial states outside that set. Exact agreement on a dense set of initial points would force the continuous maps to coincide.

## A differentiable pinch

Use the [prefix functions](frontier-volume.md#two-differentiable-prefix-maps) with common prefix depth $`N`$. Fix a scale $`\lambda\in(7/8,1)`$ and replace the old height function by

```math
 h_\lambda(t)=\lambda\sin^2(\pi t).
```

Everything else in the construction is unchanged. The height ratio is at most 16. At every seam $`t_0\in\{0,1/4,1/2,3/4\}`$, the output vector is bounded by a constant times $`|t-t_0|^2`$, uniformly in both fiber coordinates. Its derivative there is zero, including at the pinch. Away from the seams use the chain rule as before. The whole map is Lipschitz and differentiable everywhere. Its derivative need not be continuous at the pinch.

The previous proofs of attraction, conjugacy, mixing, gauge dimension and periodic counts apply verbatim with these heights. The Borel–Cantelli estimate still holds because the measure of phases with $`h_\lambda(t)<\varepsilon`$ is $`O(\sqrt\varepsilon)`$. Thus even the physical spectra are unchanged. At the pinch the three multipliers of the $`n`$th iterate are now $`4^n,0,0`$ for every member. All other periodic points retain $`4^n,2^{-n},2^{-n}`$. Volume for $`q=0`$ is

```math
 \frac14\int_0^1 h_\lambda(t)^2\,dt=\frac{3\lambda^2}{32}.
```

The same maps at every $`q>0`$ have zero volume. Thus this variant supplies an entire continuum of metrically inequivalent examples.

## Agreement at the origin of each fiber

Write $`Tt=4t\bmod1`$. All finite binary64 numbers are integer multiples of $`2^{-1074}`$, hence $`T^{537}t=0`$ for every binary64 phase. This bound is attained by the smallest positive subnormal phase.

Take **any** permitted scale and $`N=537`$. Every start with binary64 phase and zero fiber coordinates now has the same trajectory and differential for every $`q`$. Indeed the first $`j`$ prefix operations on zero give endpoints of level-$`j`$ intervals, identical through level $`N`$. At such endpoints the normalized derivative is always one half. At the zero phase the state is reset and remains at the common pinch. This part is fully explicit.

## All finite input triples simultaneously

The remaining quantifier requires a choice of scale. The positive-volume reference set $`C_0`$ is independent of $`N`$ and closed with empty interior. Its two prefix maps are strictly increasing on the whole line and also independent of $`N`$.

Choose any finite set of prescribed starts with dyadic phase and arbitrary real fibers. For a nonzero starting fiber coordinate $`w`$ and phase $`t\ne0`$, its normalized value just before the $`j+1`$st update, prior to the first zero phase, is

```math
 f_j(\lambda)=
 \phi_{i_j}^{(0)}\circ\cdots\circ\phi_{i_1}^{(0)}
 \left(\frac{w}{\lambda\sin^2(\pi t)}\right).
```

Here the superscript marks the reference map $`q=0`$, the bits are specified by the initial phase and for $`j=0`$ the composition is empty. The expression is strictly monotone and continuous in $`\lambda`$. Its preimage of $`C_0`$ is closed relative to the scale interval and contains no subinterval. Each experiment has only finitely many relevant times because its phase eventually hits zero. There are finitely many coordinates and starts. Thus the complement of the union of all these bad sets is **open and dense**, and we may choose a single dyadic scale in it.

At this scale every listed reference value is either outside the unit interval or in a gap deleted at a finite level. Take $`N`$ strictly larger than all those levels and at least the maximum time to zero. On the outside extensions the functions agree. On an earlier gap both the gap endpoints and their images agree, as does the full integrated derivative profile. Therefore both value and derivative at every listed input agree for the entire family. Zero starting coordinates were handled by the preceding endpoint argument. Induct on time to obtain equality of all trajectories and of the derivatives at every visited state. The chain rule gives the same derivative for every finite iterate too.

Apply this argument to the finite set of **all** finite binary64 triples. This proves existence without listing that set. The argument does not give a feasible small value of $`N`$ for this last quantifier. In principle one may enumerate dyadic scales, searching in parallel for strict exterior tests or finite gap certificates with strict endpoints for the finitely many reference values. The open dense complement guarantees termination for one of the scales.

The [Lean verification](frontier-grid.md) formalizes the reset time and the all-input argument, with explicit prefix hypotheses.

## A finite precision test cannot determine volume

For the selected scale and depth, the same observation record is compatible with every $`q`$. The two physical measures at $`q=0`$ and $`q=1`$ are mutually singular, since one is absolutely continuous and the other is supported on a volume-zero set. Even so, any deterministic procedure restricted to querying trajectories and their first derivatives from the prescribed starts gets identical answers. It must give the same answer on both systems, so it cannot always decide positive volume correctly.

This concerns information obtainable from a finite initial-state grid. The formulas themselves expose the gap schedule. Knowledge of the formula, access to arbitrary real starts or additional information about the invariant measure changes the problem.
