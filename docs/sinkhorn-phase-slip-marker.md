# A short-return marker for phase slips in overrelaxed Sinkhorn scaling

In the [four-to-two band example](sinkhorn-band-merging.md), the intermediate row relaxation 2.0195 gives occasional paired changes of phase. A simple test in the three-dimensional log-ratio coordinates often flags those changes before they occur. This is a finite-run numerical result, not a proof of a periodic orbit or a band-merging crisis.

## What was measured

With the column relaxation fixed at 1.90, flag an iterate if it is in the box below and its Euclidean distance to its fourth iterate is at most 0.0452. The bounds are inclusive, and coordinates are ordered as in the paired program, `(x,z,y)`.

```text
x:  [ 0.308,  0.327]
z:  [ 0.400,  0.444]
y:  [-0.030, -0.021]
```

The box and cutoff were selected in exploratory runs and fixed before these six runs. Groups combine flags separated by at most 36 steps. A paired phase change requires confident reversals on both time parities within eight steps. The fixed linear classifier, alignment vote, and treatment of ambiguous and edge samples are in the [runner](../research/sinkhorn-phase-slip-marker/marker.cpp). A group matches if one of its flags falls 8 to 40 steps before the designated parity’s reversal. The lead figures below subtract four steps, since the flag cannot be evaluated until the fourth iterate is available.

| Row relaxation | Arithmetic | Matched changes / paired changes | Matched groups / flag groups | Observed lead |
| --- | --- | ---: | ---: | ---: |
| 2.0195 | 53 significant bits (binary64) | 43 / 45 | 43 / 49 | 14–30 steps |
| 2.0195 | 64 significant bits (extended) | 59 / 61 | 59 / 61 | 14–22 steps |
| 2.0194 | Binary64 | 200 / 253 | 200 / 209 | 10–30 steps |
| 2.0194 | Extended | 218 / 278 | 218 / 224 | 10–34 steps |

At 2.0195, each of six starts was measured for 1.5 million steps after 20,000 warm-up steps. At each comparison rate, the first three starts were measured for 600,000 steps each after the same warm-up. Neither arithmetic found a paired change or a flag in those windows at 2.01955 or 2.020. At 2.01945, binary64 found 12 paired changes and extended precision found none. Different arithmetic produces different trajectories; these finite samples cannot establish a threshold or say that reversals never happen at the other rates.

At 2.0194 the marker misses noticeably more changes. The counts are descriptive, not independent samples or formal confidence intervals. The lag-four distance is not zero, and this calculation does not identify a mediating orbit.

## Reproduce

From the repository root:

```sh
cd research/sinkhorn-phase-slip-marker
g++ -std=c++17 -O3 -ffp-contract=off -DBINARY64 marker.cpp -o marker && ./marker
g++ -std=c++17 -O3 -ffp-contract=off marker.cpp -o marker && ./marker
```

[Binary64 counts](../research/sinkhorn-phase-slip-marker/binary64.csv) · [Extended-precision counts](../research/sinkhorn-phase-slip-marker/extended.csv). The runner reports the mantissa width; `long double` varies by platform. Matching aggregate behavior need not imply matching individual events.

## Exact exclusion of a distinct period-two orbit

The short returns do not identify a mediating orbit. In fact, a distinct
period-two orbit can be excluded globally for the sparse example, and for
a family of kernels with the same support. This statement concerns finite
log-ratio coordinates, not boundary states at infinity.

Let the kernel have rows (A,B), (C,0), and (0,D), with A, B, C, D > 0 and
targets equal to the kernel's row and column sums. Let the row and column
rates be α > 2 and β > 0. Put

```math
m=\min\left(\tfrac12,\frac{C}{A+B+C},\frac{D}{A+B+D}\right).
```

**Proposition.** If (2−β)/β < mα/(α−2), there is no orbit of least period two.
For (A,B,C,D) = (2,4,3,3), m = 1/3, so β ≥ 1.5 suffices for every α > 2.
In particular, this rules out a distinct period-two saddle for the parameters
of the phase-slip experiment. It does not exclude mediation by the stable
manifold of the fixed point, higher-period orbits, or other invariant sets.

**Proof.** In the same anchored coordinates (x,z,y), write

```math
\begin{aligned}
H(y)&=\log\frac{A+B e^y}{A+B}, & J(y)&=H(y)-y,\\
G(x,z)&=\log\frac{B+D}{A+C}+\log(A+C e^x)-\log(B+D e^z).
\end{aligned}
```

The row step sends (x,z) to (1−α)(x,z) + α(H(y),J(y)). The column
step sends y to (1−β)y + βG(x⁺,z⁺), using the updated row state.

Suppose two states with indices 0 and 1 map to each other. If y₀ = y₁,
subtracting the row equations gives x₀ = x₁ and z₀ = z₁, since α ≠ 2.
Otherwise assume δ = y₁−y₀ > 0 by swapping the labels. Adding the row
equations gives the midpoint bounds

```math
\frac{x_0+x_1}{2}=\frac{H(y_0)+H(y_1)}2\ge\log\frac{A}{A+B},
\qquad
\frac{z_0+z_1}{2}=\frac{J(y_0)+J(y_1)}2\ge\log\frac{B}{A+B}.
```

Subtracting them shows
x₁−x₀ = α[H(y₁)−H(y₀)]/(α−2) > 0 and
z₀−z₁ = α[J(y₀)−J(y₁)]/(α−2) > 0.
Here H increases, J decreases, and H−J = y; the two positive displacements
therefore sum to αδ/(α−2).

Let σ(t) = 1/(1+e⁻ᵗ). Its average over any interval centered at c is
at least min(σ(c),1/2). Indeed, averaging the pair at offsets t and −t
uses the identity

```math
\sigma(c+t)+\sigma(c-t)=1+\frac{\sinh c}{\cosh c+\cosh t}.
```

For c ≥ 0 this is at least 1, and for c < 0 it is at least its value
at t = 0. The derivatives of the x and z logarithms in G are logistics
shifted by log(C/A) and log(D/B). The midpoint bounds imply average
derivatives of at least m on the respective intervals. Thus

```math
G(x_1,z_1)-G(x_0,z_0)
\ \ge\ m[(x_1-x_0)+(z_0-z_1)]
\ =\ \frac{m\alpha}{\alpha-2}\delta.
```

But subtracting the two column equations gives
(2−β)δ = β[G(x₁,z₁)−G(x₀,z₀)]. Dividing by βδ contradicts the stated
strict inequality. ∎

At row rate exactly 2, the conclusion changes: [there is a complete curve of two-cycles](sinkhorn-period-two-boundary.md), with a numerical period-four branch approaching one pair on it.
