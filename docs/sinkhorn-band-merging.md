# A four-to-two band transition in overrelaxed Sinkhorn matrix scaling

A sparse integer matrix gives a short, reproducible example of a change in the geometry of a three-dimensional Sinkhorn iteration. With column relaxation fixed at 1.90, reducing row relaxation from 2.020 to 2.019 changes four apparently separated cyclic phase bands into two alternating bands. Two finite-time Lyapunov exponents remain positive at both settings. This is a numerical observation, not a proof of an attractor, hyperchaos, or a particular bifurcation mechanism.

![Two common projections of the same sparse matrix at row rates 2.019 and 2.020. Two color classes alternate at 2.019; the four time residues give four separated samples at 2.020.](assets/sinkhorn-four-to-two.webp)

Each row shows 240,000 consecutive post-warm-up states from the archived Case 987 start, with a shared rigid PCA rotation, origin and axis scales. Colors mark iteration residues. A return to a color does not mean a return to the same point.

## Map and parameters

Use the unequal-rate map defined in [the Case 987 report](sinkhorn-unequal-rates.md#map-and-input-design). Here the matrix and target sums are

```text
K = [[2, 4], [3, 0], [0, 3]]
a = [6, 3, 3]
b = [5, 7]
column relaxation = 1.90
row relaxation = 2.020 or 2.019
```

With entrywise powers and divisions, the update is

```math
u_i^+=u_i^{1-\omega_x}\left(\frac{a_i}{(Kv)_i}\right)^{\omega_x},\qquad
v_j^+=v_j^{1-\omega_y}\left(\frac{b_j}{(K^{\mathsf T}u^+)_j}\right)^{\omega_y}.
```

The implementation uses the three anchored log ratios. Zero entries of the sparse kernel contribute zero to the sums, which remain positive for positive scaling vectors. This is fixed, unequal overrelaxation; it is not standard Sinkhorn or an adaptive scheme with a convergence safeguard.

## Numerical evidence

For each parameter pair, four starting states were tested in double and extended precision on Linux, with 20,000 warm-up updates and 1,000,000 measured updates per run. These are two precisions of the same implementation. The analytic tangent calculation checks the sum of the exponents against the exact per-step log absolute Jacobian determinant.

| Row rate | Approximate representative spectrum per update | Range of second exponent across runs | Mean lag-two phase-centroid separation across runs |
| --- | --- | --- | --- |
| 2.020 | (+0.0126, +0.0066, −0.0849) | 0.00637–0.00693 | 0.7864–0.7867 |
| 2.019 | (+0.0235, +0.0099, −0.1011) | 0.00982–0.01003 | 0.0012–0.0350 |

The 2.020 kernel reproduces the four-phase structure of the original positive Case 987. Rounding the original log kernel to one decimal instead produces the two-phase pattern at the original rate pair. Near the transition in the sparse kernel, the phase statistic depends on starting state and observation window, so the two tested endpoint rates should not be read as a critical threshold. The original, rounded and sparse portraits are compared in [a separate diagnostic figure](assets/sinkhorn-case987-phases.webp).

The useful next question is whether specific unstable periodic orbits mediate this change. An isolating or trapping construction and a prior-art review would be needed before making stronger claims about the invariant sets or priority.

## Reproduce the experiment

- [Build and run instructions](../research/sinkhorn-band-merging/README.md)
- [Sparse endpoint run log](../research/sinkhorn-band-merging/sparse-pair.txt)
- [Row-rate sweep](../research/sinkhorn-band-merging/sparse-rates.csv)
- [Original-to-rounded log-kernel sweep](../research/sinkhorn-band-merging/phase-transition.csv)

## Follow-up

[Short returns as a marker for phase slips](sinkhorn-phase-slip-marker.md) tests an intermediate rate and reports which changes a fixed geometric rule can and cannot predict.
