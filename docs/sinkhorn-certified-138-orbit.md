# A certified 138-step Sinkhorn orbit with a phase slip

At row relaxation 2.0195 and column relaxation 1.90, the [sparse integer example](sinkhorn-band-merging.md) has an orbit of **least period 138**. A computer-assisted proof encloses a point of the orbit, certifies its stability type, and checks the [fixed phase classifier and geometric short-return marker](sinkhorn-phase-slip-marker.md) on the exact orbit. This does not prove that the orbit causes band merging or even lies in an attracting set.

## Certifying the orbit

Use the log-ratio coordinates (x,z,y) and the matrix with rows (2,4), (3,0), (0,3), with its own marginals. Starting from the [previous numerical replay](sinkhorn-phase-slip-marker.md#two-short-numerical-replays-of-a-phase-slip), approximate Newton steps give a center p near (0.3552080601027857, 0.5364746906168289, −0.03841180420710848). The script prints the full rational center: these displayed coordinates alone do not specify the tiny certified box.

Let R = F¹³⁸ − I and take the cubic infinity-norm box X of radius 10⁻¹⁵⁵ about p. Compute a rational approximate inverse B of DR(p). Outward-rounded interval evaluation over X gives

```math
\|I-B DR(X)\|_\infty < 2\cdot 10^{-9},\qquad
\|B R(p)\|_\infty < 3\cdot 10^{-182}.
```

The first bound implies B is invertible: B DR at the center is invertible by the norm test. The two bounds together imply the map x ↦ x−B R(x) sends X strictly into itself and is a contraction. Its unique fixed point in X is therefore a zero of R. For each proper divisor 1, 2, 3, 6, 23, 46, 69, interval evaluation of Fᵈ(x)−x excludes zero. The least period is 138.

The return derivative has one real multiplier in [5.77×10⁻⁷, 5.79×10⁻⁷] and a complex conjugate pair with modulus in [13.14, 13.18]. The interval test uses opposite signs of the characteristic polynomial at the real bracket endpoints and negative discriminant of the remaining quadratic, using the exact determinant of F¹³⁸. Thus the orbit is a saddle, not an attracting cycle.

## What repeats

With index 0 at the certified point, the first confidently classified phase changes are at steps 12 and 15, one per parity. The fixed geometric marker fires at step 128 of the previous circuit, with lag-four distance about 0.04281508518. The earlier reversal is 22 steps later; the marker can be evaluated after its four-step look-ahead, leaving 18 steps of advance notice. The script certifies the labels and flag decisions over the orbit with interval bounds, not by classifying rounded displayed coordinates.

Because 138 is 2 mod 4, the residue-based label changes sign after every circuit; this alone does not demonstrate a mechanism. What is certified is the observed proximity in time of the two confident changes and the independent geometric flag at the stated lead. The [278-step example](step-closures.md#the-278-step-phase-slip) has a separate certificate at these same rates.

## Reproduce

Run `node research/sinkhorn-phase-slip-marker/certify-138.js` from the repository root. The [standalone script](../research/sinkhorn-phase-slip-marker/certify-138.js) uses only Node.js BigInt arithmetic for every acceptance test. It bounds exp and log by finite series plus rigorously bounded tails and rounds arithmetic outward onto a decimal grid. Newton refinement only proposes a center and preconditioner; the inclusion, period, spectrum and marker checks supply the proof. Displayed floating-point summaries are not used in acceptance.
