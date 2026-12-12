# Finite inputs and exact observations in Lean

[Volume construction](frontier-volume.md) · [Observation theorem](frontier-observations.md) · [Final Lean theorem](../research/frontier/formal/ObservationTube.lean) · [Checker](../research/frontier/formal/observation_check.py)

The theorem `Observation.Levels.all_starts` formalizes the choice of a **single scale and a single prefix threshold for all finite binary64 triples at once**. For every longer prefix, every family member agrees with the reference map at every time on these inputs. The conclusion covers the full state and the explicit formulas for the Jacobian entries.

The proof has two parts. The exact reset time of 537 updates is unconditional. The coincidence theorem takes finite-level agreement properties of the Cantor prefix functions as hypotheses. It uses no numerical orbit samples and does not enumerate the floating-point grid.

## The exact phase clock

A finite binary64 bit pattern consists of a sign, raw exponent $`e\in\{0,\ldots,2046\}`$ and trailing significand $`f\in\{0,\ldots,2^{52}-1\}`$. The signed integer significand $`m`$ has magnitude $`f`$ for exponent zero and $`2^{52}+f`$ otherwise. [ObservationCoincidence.lean](../research/frontier/formal/ObservationCoincidence.lean) decodes the real value as

```math
t=\frac{m\,2^{\max(e-1,0)}}{2^{1074}}.
```

Both signed zeros decode to zero. This includes every subnormal value. No NaN or infinity field is admitted. Every subsequent operation in the proof is over the real numbers.

For $`T(t)=\{4t\}`$, where braces denote fractional part, [ObservationGrid.lean](../research/frontier/formal/ObservationGrid.lean) proves

```math
T^j(\{t\})=\{4^j t\}.
```

Since $`4^{537}=2^{1074}`$, all the phases reach zero by time 537. The phase from $`2^{-1074}`$ equals $`1/4`$ after 536 updates. Zero is fixed, so this phase could not have reached it earlier. The bound is sharp.

## Hypotheses about the prefix functions

For each phase, coordinate and normalized input, a rule returns two real numbers. These represent the prefix function's value and derivative. The phase and coordinate choose which prefix to use. The hypotheses in `Observation.Levels` concern the [reference construction](frontier-volume.md#two-differentiable-prefix-maps) and the variants sharing its first $`n`$ levels.

| Hypothesis | Meaning in the construction |
|---|---|
| Continuous, strictly increasing reference values | Each reference prefix map is continuous and has positive derivative on the whole line. |
| Decreasing closed sets with intersection of empty interior | At level $`j`$ take the union of the remaining closed intervals. The reference limit can have positive length. |
| Agreement outside level $`j`$ for a common prefix of length $`j+1`$ | The exterior formulas and earlier gaps, including the derivative profiles and image gaps, already coincide. |
| Propagation of endpoints | Zero starts at a level-zero endpoint. Applying a reference prefix sends every level-$`j`$ endpoint to a level-$`j+1`$ endpoint. |
| Endpoint agreement through a common prefix | If $`j\lt n`$, the next endpoint and derivative record agree for every level-$`j`$ endpoint. |

Consequently a coordinate initially equal to zero needs only $`n\ge537`$ and works at every permitted scale. This is `Observation.Family.zero_start`.

## Selecting the scale

Set $`H(t)=\sin^2(\pi t)`$. Before a nonreset update the current normalized coordinate of the reference orbit is a finite composition of reference prefixes applied to $`w/(\lambda H(t))`$, where $`w`$ and $`t`$ are the initial coordinate and phase. [ObservationTrace.lean](../research/frontier/formal/ObservationTrace.lean) derives this identity from the real recurrence. For nonzero $`w`$ the dependence on $`\lambda\in(7/8,1)`$ is continuous and injective.

For any finite family of such functions and any nonempty open subinterval of allowed scales, [ObservationAvoid.lean](../research/frontier/formal/ObservationAvoid.lean) finds a dyadic scale in the subinterval at which **all** the images miss the closed reference limit. A continuous injection maps any nontrivial interval over an interval with interior. The closed limit has empty interior, so one can pass to a nonempty open subset avoiding it. Repeat for finitely many functions and choose a dyadic rational inside the remaining open set.

The finite index includes the start, the choice of either fiber coordinate and the time before reset. For the selected scale every tested nonzero coordinate eventually lies outside the decreasing level sets. Taking a common finite threshold and including the endpoint argument yields agreement of all records along the reference trajectories. Induction now forces equality of the actual trajectories.

## Which differential is compared?

For a nonreset update write $`t'=Tt`$, $`z=w/(\lambda H(t))`$ and let $`(v,d)=(\phi(z),\phi'(z))`$ be the recorded pair for that coordinate. The next fiber coordinate is $`\lambda H(t')v`$. Its row has two potentially nonzero entries, for the current phase and its own fiber coordinate.

```math
\left(
4\lambda H'(t')v-
\frac{H(t')\,d\,w H'(t)}{H(t)^2},
\quad
\frac{H(t')\,d}{H(t)}
\right).
```

The reset row is zero. The base derivative is always four in circle coordinates. [ObservationTube.lean](../research/frontier/formal/ObservationTube.lean) uses $`H'(t)=2\pi\sin(\pi t)\cos(\pi t)`$ in these expressions and proves equality of the entries at every visited point.

The formal conclusion concerns the displayed update and entry formulas. The construction of the prefix functions, proof that their records are their actual derivatives, differentiability of the map at the seams, and the volume comparison use the written arguments. The selected dyadic scale and threshold are existential. There is no bound here on the cost of obtaining them.

## Reproduction

Use Python 3.10 or later and the [pinned Lean 4.24.0 and Mathlib checkout](atlas-formal.md#reproduction). From the lab root run

```sh
(cd ../mathlib4 && lake exe cache get \
  Mathlib/Analysis/SpecificLimits/Basic.lean \
  Mathlib/Topology/MetricSpace/Basic.lean \
  Mathlib/Analysis/SpecialFunctions/Trigonometric/Basic.lean \
  Mathlib/Tactic/NormNum.lean Mathlib/Tactic/Linarith.lean \
  Mathlib/Tactic/Positivity.lean Mathlib/Tactic/FieldSimp.lean Mathlib/Tactic/Ring.lean)
python research/frontier/formal/observation_check.py ../mathlib4
```

The checker assembles the five local sources in dependency order, treats warnings as errors and checks 18 named axiom reports. Only `propext`, `Classical.choice` and `Quot.sound` are allowed.
