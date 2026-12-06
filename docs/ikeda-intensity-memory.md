# The Memory Scroll: three shapes in an Ikeda map with intensity memory

A one-state moving average of intensity turns the planar Ikeda map into a
three-dimensional system. A numerical search found three layered shapes,
shown here as point samples: the **Memory Scroll**, a loop and fan, and a
braided ring. The ring is particularly instructive: with the memory disabled,
the same field parameters converged to a fixed point in six tested runs;
with memory enabled, that fixed point is numerically unstable and the
sampled orbits form the ring.

![Memory Scroll: a big loop folds into several layered ribbons. At right, the same sample viewed from another angle.](assets/ikeda-memory-scroll.webp)

![The Memory Scroll, a loop and fan, and a braided ring at three parameter sets.](assets/ikeda-memory-triptych.webp)

Each shape uses 220,000 consecutive iterates from the origin after 20,000
warm-up steps. No curves connect the dots. Color is stored intensity. Each
view uses an orthographic projection and equal coordinate scale within that
panel; the panels are framed independently.

## The map

Let z = x + iy be the complex field and u its stored intensity. The drive is
normalized to 1. One round trip first updates the memory and then uses it
in the field rotation:

```math
u' = r u +(1-r)|z|^2,\qquad
z' = 1+bz\exp\!\left[i\left(\theta-\frac{c}{1+u'}\right)\right].
```

With r = 0, the field equation is the familiar planar Ikeda map. With
0 < r < 1, the phase responds to an exponentially weighted intensity
history. This is a simple mathematical modification, not a calibrated
device model. It differs from the lab's
[earlier detuning-memory experiment](../results/art_20261122/memory-transplant/README.md),
which adds a slow detuning to an instantaneous intensity-dependent phase.
Related optical and Ikeda feedback systems have substantial prior art;
the names here label these portraits, not claims of historical priority.
[Ikeda (1979)](https://doi.org/10.1016/0030-4018(79)90090-7) ·
[Ikeda and Matsumoto on time-delayed optical feedback](https://www.sciencedirect.com/science/article/pii/0167278987900583).

## Exact trapping and volume contraction

For 0 < b,r < 1, choose a radius R > 1/(1−b), a positive U > R², and
any 0 < a < 1. The solid cylinder |z| ≤ R, −a ≤ u ≤ U maps strictly into
its interior: |z′| ≤ 1+bR < R, while −ar ≤ u′ ≤ rU+(1−r)R².
In particular u′ > −1, so the step is smooth there. Iterating this trapping
region and intersecting its nested compact images gives a compact invariant
set attracting that region. This is not a proof that a portrait is the whole
set or that its visible ribbons are chaotic.

The two substeps are a memory shear with determinant r, followed by a
fixed-memory planar rotation and scaling of determinant b². Thus the
determinant of the complete Jacobian is exactly b²r, independently of state.

## Finite-time measurements

The coarse search drew 3,500 parameter sets with the supplied seeded script,
measuring a single tangent vector over 4,000 steps after 1,600 warm-up.
2,078 draws met the screen thresholds. Of these, 64 low-to-moderate-phase
candidates were inspected visually. The three chosen shapes each had
500,000-step full QR measurements from six starts in both binary64 and
extended-precision arithmetic.

| Portrait | b, r, θ, c | Leading rate over 12 runs | Second rate over 12 runs |
| --- | --- | ---: | ---: |
| Memory Scroll | 0.87, 0.45, 1.2, 16 | 0.45372 to 0.45690 | −0.64668 to −0.64340 |
| Loop and fan | 0.77, 0.67, 2.8, 27 | 0.44501 to 0.44908 | −0.53343 to −0.53047 |
| Braided ring | 0.96, 0.68, 2.7, 27 | 0.27792 to 0.28121 | −0.26958 to −0.26604 |

Each of four consecutive quarter-windows retained a positive leading rate
in every selected run. The maximum absolute error in the sum of rates
against log(b²r) was below 4×10⁻¹⁴. Eight single-parameter perturbations
of the Scroll also had positive leading rates in all tested runs
(100,000 measured steps each). These are finite samples, not a proof of
an open chaotic parameter window. Two visually promising discarded
candidates reached negative leading rates for some of the long-run starts.

## What changes when memory is switched on?

At a fixed point u = |z|², hence its equation is independent of r. At the
Braided ring parameters other than r, six no-memory runs end within
6×10⁻¹⁴ of one another after 20,000 iterations. The shared approximate fixed
point is (0.90481224, 3.08353008, 10.32684294). Its complex multipliers have
modulus approximately 0.9600 at r=0 and 1.2017 at r=0.68. The remaining
multiplier at r=0.68 is approximately 0.4340. The calculation uses the analytic
Jacobian evaluated at the numerical fixed point. Thus the memory switch
changes local stability without moving the equilibrium. These observations
do not classify the bifurcations between the two parameter values or exclude
other basins.

## Reproduce

From the repository root, enter [research/ikeda-memory](../research/ikeda-memory/):

```sh
node scan.js > screening-hits.json
c++ -std=c++17 -O3 -ffp-contract=off verify.cpp -o verify
./verify 0.87 0.45 1.2 16 500000
./verify 0.77 0.67 2.8 27 500000
./verify 0.96 0.68 2.7 27 500000
python control.py
python render.py --output figures
```

The Python scripts use NumPy, Matplotlib, and Pillow. The verifier reports
the mantissa width of each run, since extended precision varies by platform.
The [saved runs](../research/ikeda-memory/results/) retain exact starts in the
runner, precisions, exponents, ranges, and determinant checks. Floating-point
trajectories need not match point by point across software versions.
