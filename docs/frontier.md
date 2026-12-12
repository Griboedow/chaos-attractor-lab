# Shapes that fool a measurement

One signal can hide a whole branching pattern. One rounded number can hide 158 different parameter windows. Explore each example, then follow its proof to see exactly what attracts.

**Can you reconstruct an entire field from one angle?** [Five questions about observability](frontier-observability.md) connect confinement, timing, topology, information and control. [Move one frame](https://griboedow.github.io/research/chaos-attractor-lab/docs/frontier-alias.html#experiment) and see two rotations separate.

**What changes if you can move the state?** [One horizontal push](https://griboedow.github.io/research/chaos-attractor-lab/docs/frontier-kick.html#experiment) can distinguish fourteen possibilities. With a different actuator even a year of perfect data between pulses can leave all answers open. The [five studies](frontier-hidden.md) connect interventions, physical noise, fractal dimension, three-component links and cubic flows.

**How much does one signal determine?** [Three results and their precedents](frontier-priority.md) connect [five-dimensional flows](frontier-five.md), [a position sensor](frontier-twelve.md) and [ordinary three-space](frontier-three.md). In the [seven-sheet experiment](https://griboedow.github.io/research/chaos-attractor-lab/docs/frontier-three.html#experiment), the same angle readings hide nonhomeomorphic hyperbolic attractors of any common Hausdorff dimension strictly between two and three.

**Can the reading and the exact period together identify a shape?** In [the joint loop experiment](https://griboedow.github.io/research/chaos-attractor-lab/docs/frontier-marked.html#experiment) every marked cycle agrees. Try adding a direction until the two counts separate. The [proof](frontier-marked.md) works for any threshold. The [covering degree formula](frontier-degrees.md) gives 64 for the first pair and 2^60 for the next. The [tracking theorem](frontier-tracking.md) explains how one bit stays hidden.

## What changes and what stays the same

| Experiment | Proven result | Object in the picture |
| --- | --- | --- |
| [Perforated shells](frontier-projection-shells.md) | Every genus from 0 to 53. One more handle removes exactly two fixed points. All 54 maps have entropy log 81. | A single periodic orbit visiting all 279,936 small triangles of an attracting surface. |
| [Linked flows](frontier-flow-knots.md) | Eight smooth systems with 20 coexisting chaotic attractors in total. At a fixed clock phase no sphere separates any pair belonging to the same system. | Three-dimensional return sections of eight-dimensional flows. |
| [Hyperchaotic cables](frontier-product-cables.md) | The same full dynamics, with any power of three components in a section. Two positive Lyapunov exponents. | A noninvariant cut through a connected attractor. |
| [Branching dendrites](frontier-combs.md) | A continuum of topologically different planar attractors with identical scalar observations forever, from every common start. | Finite samples of the invariant law. Zoom to the accumulating tip. |
| [Pinched Cantor tubes](frontier-volume.md) | Equal dimension, periodic data and physical exponents. One set has positive volume, all others have zero volume. | The whole set sampled by addresses in a three-dimensional chart. |
| [The apparent tunnel](frontier-rotor.md) | No loop on a finite-twist attractor winds around the axis. The limit is a solid torus. The scale of the missing winding is proportional to the reciprocal twist. | A numerical orbit, with separate uniform bounds on the full attractor. |
| [Basin switches](frontier-islands.md#one-rounding-cell-meets-two-basins) | Rounding a single initial coordinate moves a start from a fixed point to a 15-component set. | Distances to the fixed point, with rigorous error bounds for the first 550 updates. |
| [Loop reversals](frontier-holonomy.md) | Identical period counts, derivative spectra and Laplace spectra in all degrees. The two spaces have different topology. | Transport of six circle directions along any of eight base circuits. |
| [Integer maps](frontier-polynomial.md#small-integer-examples) | One degree-eight map has attracting sets with 1, 2, 3 and 4 components. A different integer reverses this order across the four centers. | Normalized returns at each center for 41 integer settings. |
| [One rounding interval](frontier-cascade.md) | 158 disjoint windows round to the same binary64 number. Each contains a different proved component count. | A magnified first-return diagram, with a bound over the entire box. |

For the loop example a single constant sensor record comes from **two fixed points in one space and one two-cycle in the other**. Matching the record to its period reveals the difference.

The [main page](../README.md) contains the static portraits, animations and equations. The [earlier atlas](atlas.md) covers a separate collection of 2,143 parameter sets. A count of components, a count of handles and a count of different dynamical systems answer different questions.

## How many pieces can one formula attract?

Try the single-twist map. It consists of a translation, a uniform contraction, a rotation depending on the third coordinate and a cyclic coordinate permutation.

```math
 F(x,y,z)=(rz,\mathrm{Re}\,W,\mathrm{Im}\,W),\qquad
 W=e^{i(a+Bz)}(1-r+rx+i r y).
```

- **Can two counts coexist?** [Any two positive integers](frontier-twins.md) are possible in a single map. Each local attractor has positive entropy. Generate rational parameters with `python research/frontier/twins.py 7 53`.
- **What if only the twist can change?** [Every count from 1 to 192](frontier-islands.md) occurs at a fixed contraction and phase. A separate grid of 67,108,864 settings produced 42 additional proved cases.
- **What lives between the basins?** In [the two-component example](frontier-product-pair.md) a full three-symbol shift lies on the boundary of the local basin. The global attracting set is connected.
- **Can every machine input miss a real difference?** [Every finite binary64 start](frontier-observations.md) can have exactly the same future and derivatives in two systems of different attracting volume.
- **How much precision matters?** Changing just the representation of 0.2 can move a start from a fixed point to a [15-component attracting set](frontier-islands.md#one-rounding-cell-meets-two-basins). Separately, [158 windows](frontier-cascade.md) coincide after rounding the parameter alone.

## Prescribing an entire list

For a fixed number of attracting sets the [planar polynomial family](frontier-polynomial.md) has only one adjustable parameter. At integer settings all coefficients are rational. One degree-ten example has **1, 2, 3, 7 and 23 components** in five different attracting sets. A different integer gives **3, 17, 42, 100 and 192** in the very same family. All have positive entropy. The [open parameter result in Lean](frontier-polynomial-lean.md) covers every finite list. Generate the second example with `python research/frontier/polynomial.py 3 17 42 100 192`.

## Earlier cases

[What finite precision can decide](closures.md#what-finite-precision-can-decide) collects the results for all 19 unresolved groups. In one torus example, moving the initial state by less than 2^−815 reaches either a singularity or a prescribed infinite sequence of returns.

Each link below distinguishes the stated attracting object from the finite orbit used to discover it. The [complete case register](attraction-audit.md#case-index) also records unresolved claims.

| Study | Result |
| --- | --- |
| [Folded sail and three-cycle](frontier-twist.md) | Nine of 32 original numerical classifications change under exact real iteration. All 32 destinations are proved. |
| [Three annular traps](frontier-product-rings.md) | Symbolic dynamics with two expanding directions now lie inside the respective attracting sets. |
| [Soft constellation](frontier-projection-return.md) | The 33 starts of Case 29 enter a two-component trapping region. The [entropy certificate](frontier-product-constellation.md) lies inside it. |
| [Scrolls and fans](frontier-projection-scroll.md) | The scrolls are connected. The two fans have exactly the even least periods from 8 onward. |
| [Singular boundaries](frontier-projection-starts.md) | At two other archived parameters even a binary128 input leaves singular and regular trajectories indistinguishable at time zero. A [delayed escape](frontier-projection-gate.md) rules out a regular global attractor for twelve maps. |
| [Reflected sphere maps](frontier-projection-spheres.md) | Separate attracting cycles and expanding or saddle subsystems, with explicit basin exclusions. |
| [Yogi](frontier-optimizer-peak.md) | A connected positive-volume attracting set captures the autonomous portrait. A [three-direction repeller](frontier-optimizer-crescent.md) lies inside. |
| [Sign Yogi](frontier-optimizer-switch.md) | A continuum of disjoint limit sets have positive entropy and lie outside every compact attracting basin. |
| [Adamax](frontier-optimizer-sheets.md) | Two-dimensional attracting sets and positive entropy. In Case 4099 all [32,768 initial states](frontier-optimizer-wing-basin.md) are assigned to three basins. The [crown](frontier-optimizer-crown.md) has [dimension above 1.0407](frontier-optimizer-dimension.md). |
| [Step-size controllers](frontier-steps-graphs.md) | The four adaptive controllers have symbolic subsystems excluded from every compact attracting basin. [Nearby initial proposals](frontier-steps-rounding.md) can enter those dynamics. |
| [Positive matrix scaling](frontier-steps-positive.md) | Transitive symbolic dynamics and rigorously enclosed finite-time expansion for the two archived starts. |
| [Sparse matrix scaling](frontier-steps-phase.md) | Connected symbolic itineraries account for changes of phase. Periodic counterexamples establish missed warnings. |
| [Scaling and precision](frontier-steps-cells.md) | All nine input cells admit different limit sets. An [escape theorem](frontier-steps-escape.md) locates a transition from linear to exponential growth. [Two saddle branches](frontier-steps-mirror.md) approach infinity from opposite sides. |
| [Knotted bands](frontier-flow-bands.md) | Each of two attracting bands contains periodic trajectories of infinitely many knot types. Two other systems have three and four linked attracting cycles. |
| [Four oscillators](frontier-flow-oscillators.md) | A smaller zero-volume attracting set captures both starts at their respective coefficients. The phase inequalities hold on the entire box. |
| [Seven cycles and a further attractor](frontier-flow-eight.md) | Eight distinct attracting sets at the coexistence parameter. The original portrait uses a different parameter. |
| [Optical clock](frontier-flow-clock.md) | A separate time parametrization supports a proved construction. The result is specific to the stated clock. |
| [Embedded solenoids](frontier-flow-framing.md) | A knot obstruction applies to 897 component records, including the six unresolved Fourier braids. Local attraction and extension to an ambient homeomorphism are separate issues. |

## How to verify

[Start with the three proof levels](reproduction.md). Analytic arguments treat all values in the ranges stated. Interval checks use exact input conventions, outward error bounds and strict inequalities. Lean checks the theorems named in the [dendrite](frontier-combs.md), [cable](frontier-product-cables.md) and [linked-flow](frontier-flow-knots.md) reports. [Cyclic return arguments](frontier-cyclic.md) and [input-grid coincidence](frontier-grid.md) have separate Lean theorems with their exact hypotheses listed. The renderer is independent of the mathematical conclusions.

The results apply to the specified models and hypotheses. An attracting set may include a smaller chaotic subsystem. That subsystem may fail to attract. A positive entropy bound alone cannot identify the limiting behavior of one particular trajectory.
