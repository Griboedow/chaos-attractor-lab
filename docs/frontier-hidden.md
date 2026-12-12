# When one push tells you more than an infinite recording

[Shape lab](frontier.md) · [Field recovery and variable numbers of hidden states](frontier-observability.md) · [Earlier observations](frontier-priority.md) · [Run the checks](reproduction.md#verify-the-shape-lab)

A particle moves in three dimensions. Seven consecutive angle readings determine its position in a common model, yet leave **fourteen** physical states possible. Seven lie on one hyperbolic attractor, seven on another of different topology. The whole past and future cannot settle the choice. A single horizontal displacement can, even if its size and sign are unknown.

[Try the push](https://griboedow.github.io/research/chaos-attractor-lab/docs/frontier-kick.html#experiment) · [Choose a pulse budget](https://griboedow.github.io/research/chaos-attractor-lab/docs/frontier-pulses.html#experiment) · [Compare four cubic responses](https://griboedow.github.io/research/chaos-attractor-lab/docs/frontier-cubic.html#experiment)

## 1. What can one intervention reveal?

In a suitable placement, wait for a decreasing zero of the angle sensor. Translate the particle along the first coordinate and take seven more readings. The observed change in base coordinates gives the displacement. Two ratios then give the other coordinates of the original particle. A common horizontal position at one crossing can make even the first reading after the push identical for all fourteen states. The [inverse formula](frontier-kick.md) explains why the required precision increases as the push gets weaker.

The actuator matters. For a smooth field that advances the phase by a state-dependent amount, choose **any** positive integer as the minimum pulse count for almost-sure identification of the system, or make identification impossible. In the binary example with threshold $`k+1`$, every subset of $`k`$ answers in the decoding schedule looks like independent fair coins. The parity of all answers gives the system. The [lower bound](frontier-pulses.md) covers adaptive protocols with unlimited waiting.

## 2. How small can the link be?

The [four-component construction](frontier-four-links.md) has identical linking matrices and primitive complex lengths, yet the numbers of connected triple covers are 124 and 116. Filling the braid axis gives [infinitely many three-component pairs](frontier-few-links.md) covering knot complements. The latter result concerns open hyperbolic manifolds. The compact-attractor conclusion belongs to the construction before filling.

Three components are optimal through degree fifteen for inequivalent connected covers of a common manifold with torus ends and equal fixed-sheet counts for every loop. This method over such a manifold cannot produce two knot complements in any degree. For two components we also exclude every metabelian sheet group, in any degree. The general two-component question at higher degrees remains open. A degree-forty action passes the finite tests. Its realization would require linking number congruent to three modulo six.

With heights lifted from the base, the scalar scattering matrices agree up to a single orthogonal change of channels. Keep a specific cusp physically marked instead. If it covers the base cusp once, [one complex reflection coefficient](frontier-scattering.md) after a generic arbitrarily weak localized perturbation at a suitable frequency can identify the marked cover among candidates of a fixed degree. For the [earlier sixteen-component pair](frontier-scattering-forms.md), one-form scattering already separates the two without a perturbation. Of the 560 triples of cusps, 65 versus 62 have deficient rank at threshold.

## 3. How many different attractors can one sensor hide?

Choose a dimension strictly between two and three, a positive entropy and any finite number of systems. [One smooth autonomous field in ordinary space](frontier-thin.md) has at least that many pairwise nonhomeomorphic, mixing hyperbolic attractors of that Hausdorff and box dimension and entropy. One smooth scalar function gives the same complete histories and stationary law, even the same least periods with multiplicities and local return maps over each periodic signal. Five readings recover three independent local coordinates. The [geometric construction](frontier-thin-model.md) explains how the thin sets survive the changes to the ambient domains.

The [classification proof](frontier-finite.md) explains the limits. Fix a transitive locally maximal hyperbolic observed system without equilibria and the possible least periods over each of its periodic orbits. There are finitely many connected finite covers up to isomorphism over the observation. Exactly two in the seven-sheet example and exactly $`p`$ in the prime-field construction. Discarding the marked periods allows a countably infinite family sharing the scalar histories. There is no continuum of homeomorphism types even across all locally maximal nonsingular hyperbolic sets of smooth flows in three-space.

## 4. Can noise help?

Independent errors added to identical recordings leave their laws identical. Isotropic Brownian noise in the actual motion changes what an angular sensor measures. For $`H=X/r`$ with $`r^2=X^2+Y^2`$, its quadratic variation satisfies

```math
 \frac{d[H]_t}{dt}=\sigma^2\frac{1-H_t^2}{r_t^2}.
```

Fine samples thus give a radial measurement in noise units. In the [seven-sheet experiment](frontier-noise.md), the two record laws separate in total variation as noise and sampling mesh go to zero and duration grows, at arbitrary relative rates under the stated initial laws. There are also [conditions for identifying an entire drift](frontier-noise-rigidity.md) from an exact short-time probability law, up to specified similarities. When each moving point rotates strictly in the positive direction and the field has compact support, [exterior excursions identify the field](frontier-noise-loops.md) up to scale and a vertical isometry at every positive strength. One infinite record at fixed noise can still leave positive error.

## 5. How simple can the equations be?

In [two cubic vector fields](frontier-cubic.md), a threefold angular covering changes the topology. With $`w=x+iy`$, the projection $`w\mapsto w^3/|w|^2`$ triples the angle and preserves the scalar reading $`|w|^2`$. The annular attracting sets have first Betti numbers 2 and 4. A globally dissipative variant gives 1 and 3. In the annular case a timed push separates all four possibilities and isotropic noise separates the conditional means at order three in time.

Both whole attracting sets contain horseshoes and have positive entropy. They are **not transitive**. This construction establishes existence for ranges of parameters without certifying a numerical triple. Cubic degree is minimal for the specified constant angular velocity projection. The general quadratic problem and the transitive cubic version are unresolved here.

## Evidence and scope

The [nine programs](../research/frontier/check.py) in `--suite interventions` check the algebra, specific witnesses, finite actions and selected invariants. They do not machine-verify the analytic or topological proofs. The interactive examples evaluate response formulas.

Three relevant starting points are [Sontag on experiment counts](https://arxiv.org/abs/math/0111135), [Boyle and Schmieding on periodic data in finite extensions](https://arxiv.org/abs/1503.02050) and [Garoufalidis and Reid on one-cusped isospectral manifolds](https://arxiv.org/abs/1509.05309). An experiment on a parametrized equation, an intervention during a single trajectory and a test of a marked cusp have different information budgets. The individual papers specify the comparisons, hypotheses and further references. No claim of priority or independent peer review is intended.
