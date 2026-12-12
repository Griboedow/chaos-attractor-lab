# Open disks in the three-, four- and five-ring attractors

[Case register](attraction-audit.md#case-index) · [Polynomial and annulus proofs](../results/wow_search_20261122/symmetry/README.md) · [Verifier and seeds](../research/closures/annuli.py)

**Every component of each of the three attracting sets has nonempty planar interior.** Each also contains a periodic source and a saddle. The two-ring case has its own [earlier interior and entropy proof](../results/low_hanging_20261122/README.md). Together these results give examples with two, three, four and five components of positive area. A trajectory can visit a much smaller subset of an attracting set.

## Periods in the plane

Let $`\zeta=\exp(2\pi i/n)`$. The polynomial satisfies $`F(\zeta z)=\zeta F(z)`$. For each row we find a solution of $`F^m(z)=\zeta^j z`$ in the first of the [stored annuli in time order](../results/wow_search_20261122/symmetry/annuli.json). The parameters are the exact dyadic values of the hexadecimal inputs. The checker verifies membership in the successive open annuli at every step and excludes $`F^k(z)^n=z^n`$ for $`0<k<m`$. By equivariance, writing any possible return time as a multiple of $`m`$ plus a remainder forces the remainder to vanish. Since $`z\ne0`$, the least period is exactly $`p=mn/\gcd(n,j)`$.

| Case | Rings | Symmetry order | Return m | Turn j | Least period p | Type |
| --- | ---: | ---: | ---: | ---: | ---: | --- |
| 205188 | 3 | 18 | 117 | −10 | 1053 | Source |
| 205188 | 3 | 18 | 129 | 7 | 2322 | Source |
| 205188 | 3 | 18 | 258 | −4 | 2322 | Saddle |
| 5529 | 4 | 18 | 104 | 9 | 208 | Saddle |
| 5529 | 4 | 18 | 284 | −10 | 2556 | Source |
| 5529 | 4 | 18 | 416 | 0 | 416 | Source |
| 202080 | 5 | 20 | 255 | −2 | 2550 | Saddle |
| 202080 | 5 | 20 | 255 | −2 | 2550 | Source |

Case 202080 is particularly instructive. The same turn and return time occur with different unstable dimensions. The two orbits therefore remain distinct even after quotienting by the twenty rotations.

## Existence and stability

Set $`T=\zeta^{-j} F^m`$. Newton's method proposes a center $`c`$. The proof discards the numerical iteration history. In the closed max-norm ball $`B`$ of radius $`r=2^{-2600}`$ around $`c`$, evaluate the polynomial and its real derivative using Arb at 5,400 bits, without recentering. With $`P=(DT(c)-I)^{-1}`$, verify nonsingularity and the row inequalities

```math
 |[P(T(c)-c)]_i| + r\sum_{\ell=1}^2\sup_{x\in B}
 \left|[I-P(DT(x)-I)]_{i\ell}\right| < r .
```

Consequently $`x\mapsto x-P(T(x)-x)`$ is a strict contraction of the box into itself. Its unique fixed point solves the desired equation. The code differentiates using $`F_x=F_z+F_{\bar z}`$ and $`F_y=i(F_z-F_{\bar z})`$. The point residual and the derivative on the entire box are separate evaluations.

Write $`d=\det DT`$ and $`t=\mathrm{tr}\,DT`$. For a source the verifier proves $`|d|>1`$ and $`(1\pm t+d)/d>0`$ for both signs. Indeed the reciprocal eigenvalues have product of absolute value below one, and their monic quadratic is positive at both endpoints of the unit interval $`[-1,1]`$. A real root outside would force another outside on the same side. A conjugate pair would have common modulus below one. For a saddle the verifier proves $`(1-t+d)(1+t+d)<0`$ and $`d\ne0`$. This places one real eigenvalue strictly inside and one strictly outside the unit interval. Since $`F^p=T^{p/m}`$, taking that power preserves the classification.

## Why this proves interior

Let $`N`$ be the union of the trapping annuli and $`K=\bigcap_{k\ge0}F^k(N)`$. A periodic orbit in $`N`$ has predecessors in $`N`$ of all lengths, hence lies in $`K`$. At a source the local inverse of $`F^p`$ exists and its derivative has spectral radius below one. In a suitable norm the inverse is a contraction on a sufficiently small closed ball about the source, entirely inside $`N`$. For instance a linear map $`L`$ with spectral radius below $`a<1`$ contracts in the equivalent norm $`\sup_{k\ge0}a^{-k}\|L^k x\|`$. Continuity gives the local estimate with a slightly larger constant below one.

Every point of the ball now has predecessors of arbitrarily large multiples of $`p`$ inside $`N`$. Nestedness of the images puts the whole ball in $`K`$. The full derivative product is nonsingular, so each step is locally invertible along the cycle. Open source neighborhoods therefore propagate into **every** component in the annular permutation. Each component has positive planar measure and Hausdorff dimension two. No estimate here implies that the sampled orbit has a density, visits these disks, or has two positive Lyapunov exponents.

## Reproduction

Run `python research/closures/annuli.py` with Python and python-flint 0.9. The eight checks use the archived parameters directly. The original annular trapping and connectedness proofs supply the identification of the components.
