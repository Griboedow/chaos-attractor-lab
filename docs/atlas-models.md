# Machine-checked dynamics for the three atlas families

[Interactive choices](atlas.md) · [General theorem](atlas-formal.md) · [Lean models](../research/atlas/formal/Models.lean) · [Base dynamics](../research/atlas/formal/ModelDynamics.lean) · [Entropy and full theorem](../research/atlas/formal/ModelEntropy.lean) · [Run the verifier](#reproduction)

A proof for a class of maps only decides an example once its hypotheses hold for that **particular** update. Here Lean checks both steps for the [registered parameters](../records/atlas.json). The generated statements include the actual circle powers, torus profile or ordered list of grid digits. They require no hypothesis about an orbit obtained from numerical simulation.

## The claim checked for each map

Write $`x=(b,z)`$, with a compact base and a Euclidean or maximum-norm fiber. The update $`F`$ has first coordinate $`g(b)`$. Given the center $`C`$ and radius $`R`$ in the table, define

```math
N=\{(b,z):\|z-C(b)\|\le R\},\qquad
K=\bigcap_{n\ge0}F^n(N).
```

| Family | Base | Fiber | Center and radius |
| --- | --- | --- | --- |
| [Solenoids](atlas-solenoid.md) | Unit circle | Complex plane | Zero, 1 |
| [Rough tori](atlas-graph.md) | Two unit circles | Real line | Profile $`C`$, radius $`e+1/20`$ with $`e`$ in physical units |
| [Fractal sections](atlas-lace.md) | Closed unit interval | Three real coordinates with the max norm | Zero, 2 |

The final statement `Atlas.Result` in [ModelEntropy.lean](../research/atlas/formal/ModelEntropy.lean) includes the conclusions of `Atlas.Attracts` and `Atlas.Conclusion`. All results concern the **same** set $`K`$.

1. $`K`$ is nonempty and compact, lies in the interior of $`N`$, and satisfies $`F(K)=K`$. Every open neighborhood of $`K`$ contains all sufficiently late images of $`N`$.
2. Every starting point $`x=(b,z)`$, even outside the tube, has a partner $`y\in K`$ over the same base point. The same partner works at every time.
3. The dynamics on $`K`$ are topologically mixing. For any two nonempty relatively open sets, every sufficiently late iterate of the first meets the second.
4. Periodic points are dense in $`K`$. For every positive integer $`p`$, each fixed point of $`g^p`$ has exactly one lift fixed by $`F^p`$ in $`K`$. This quantifies over all periods.
5. For an injective base the projection of $`K`$ is a bijection. Lean proves the torus base bijective, so each torus fiber has exactly one point in $`K`$.
6. The topological entropy of the restriction to $`K`$ is strictly positive in Mathlib’s [cover definition](https://github.com/leanprover-community/mathlib4/blob/f897ebcf72cd16f89ab4577d0c826cd14afaafc7/Mathlib/Dynamics/TopologicalEntropy/CoverEntropy.lean).

In the product max metric the bound for item 2 is

```math
d(F^n x,F^n y)\le q^n(\|z-C(b)\|+R),\qquad 0\le q<1.
```

The bound tends to zero uniformly whenever the initial distance from the center is bounded. For the solenoid this stronger statement uses the displayed affine formula extended to the full complex fiber.

## How the formulas enter the proof

**Solenoids.** A unit complex number represents an angle. The base is $`x\mapsto x^d`$. Real and imaginary parts implement cosine and sine, and integer powers implement positive and negative frequencies without a branch cut. The radial factor is the square root of the cube of the positive weight. Lean bounds it by the certified rational radius, bounds the offset by the sum of its amplitudes, and proves strict trapping. This step only needs contraction and the wall margin. Separation matters for the geometric conclusions in the family paper.

**Tori.** The base is $`(x,y)\mapsto(y,y^t/x)`$. Its inverse is $`(x,y)\mapsto(x^t/y,x)`$. Lean uses the full trigonometric center and its shifted value in the update. The forcing term has modulus at most $`e(1-q)`$. The excess radius $`1/20`$ therefore gives a positive margin $`(1-q)/20`$.

**Tent maps.** The lap index is the integer part of $`kt`$, capped at $`k-1`$. The phase formulas agree on the closed lap overlaps. At an interior join the height vanishes, so even different neighboring digits give the same translation. The proof checks continuity of the fourth power of the height ratio, including its endpoint extensions. On a lap write $`s=kt-i`$. The identity

```math
k\big(kt(1-t)-s(1-s)\big)
=i(1-s)^2+(k-i-1)s^2+i(k-i-1)
```

gives the contraction bound on **every** lap at once. The endpoint value of the fourth power is $`k`$. The theorem `Atlas.Lace.ratio_eq` recovers the original ratio away from the endpoints. Digit bounds control the translation and complete the strict trapping proof. All of these statements concern the full four-dimensional update.

## Why the bases mix

For the circle and the interval, each point in an interval parametrizing the base belongs to an inverse branch of contraction at most one half. At depth $`n`$, a branch through that point has diameter at most $`2^{-n}`$. Eventually its entire image sits over the prescribed open set. Its forward image covers the whole base. The interval fixed point argument applied to the inverse branch supplies a periodic point there as well. This works even when the parametrization identifies two endpoints.

For the torus, Lean proves mixing by a geometric argument independent of the measure-theoretic proof in the paper. Choose $`L>1`$ with $`L(t-L)=1`$. If $`nL`$ were an integer for some positive integer $`n`$, then $`n(t-L)`$ would be a smaller positive integer whose product with $`L`$ is also an integer. Descent proves irrationality.

The line of slope $`L`$ winds densely on the torus by [irrational rotation](https://github.com/leanprover-community/mathlib4/blob/f897ebcf72cd16f89ab4577d0c826cd14afaafc7/Mathlib/Topology/Instances/AddCircle/DenseSubgroup.lean). From any point some displacement along this line reaches the target open set. Compactness gives a finite list of displacements sufficient for every starting point. After $`n`$ steps each such displacement comes from a displacement smaller by the factor $`L^{-n}`$. All the corresponding initial points therefore fit inside any prescribed open neighborhood for every sufficiently large $`n`$. Periodic points are dense by a separate argument using finite invariant rational grids and injectivity.

The [lifting argument](atlas-formal.md#how-fast-and-which-dynamics) transfers these base statements to $`K`$.

## Why entropy is positive

The proof exhibits at least $`2^n`$ distinguishable orbit segments of length $`mn`$ for a fixed positive integer $`m`$, at one fixed resolution independent of $`n`$. Mathlib’s [net characterization](https://github.com/leanprover-community/mathlib4/blob/f897ebcf72cd16f89ab4577d0c826cd14afaafc7/Mathlib/Dynamics/TopologicalEntropy/NetEntropy.lean) compares their exponential growth to cover entropy.

For the interval and circle take two distinct centers a distance $`4\varepsilon`$ apart. Choose $`m`$ so that both open balls of radius $`\varepsilon`$ cover the entire base after $`m`$ iterates. Pulling back from the last letter to the first realizes any binary word by successive visits to these balls at times $`0,m,2m,\ldots`$. Different words are separated at their first mismatch.

For the torus the proof uses the expanding line directly with $`m=1`$. Take the $`2^n`$ parameters $`j/2^{n+1}`$ for $`0\le j\lt 2^n`$. Any positive parameter gap starts below one half and reaches at least one half after $`n`$ multiplications by $`L\ge 2`$. Immediately before first reaching that threshold, the gap lies in $`[1/(2L),1/2]`$. These displacements have a strictly positive minimum chord length on the first circle.

Finally the full invariant set projects onto the base. This projection is uniformly continuous and intertwines the updates. Mathlib’s [factor inequality](https://github.com/leanprover-community/mathlib4/blob/f897ebcf72cd16f89ab4577d0c826cd14afaafc7/Mathlib/Dynamics/TopologicalEntropy/Semiconj.lean) transfers the positive lower bound to the attractor itself.

## Scope

The formal statements refer to the displayed maps in model coordinates, with exact real arithmetic. Matching the registry to those formulas is inspectable in [models.py](../research/atlas/formal/models.py). The finite search, field interpretation, projections, sampling and floating point renderer remain outside the kernel. The geometric descriptions of the invariant sets, exact entropy and dimension formulas, homology calculations, and statements about typical orbits still use the written proofs. Topological mixing alone would not prove those results.

## Reproduction

Use Python 3.10 or later, Git, Lean 4.24.0 and the [pinned Mathlib checkout](atlas-formal.md#reproduction) outside this repository. Fetch the additional compiled dependencies and run the concrete checker from the lab root.

```sh
(cd ../mathlib4 && lake exe cache get Mathlib/Analysis/SpecificLimits/Basic.lean Mathlib/Topology/MetricSpace/Basic.lean Mathlib/Tactic/NormNum.lean Mathlib/Analysis/SpecialFunctions/Complex/Circle.lean Mathlib/Topology/Instances/AddCircle/DenseSubgroup.lean Mathlib/Tactic/Positivity.lean Mathlib/Tactic/FieldSimp.lean Mathlib/Tactic/Linarith.lean Mathlib/Tactic/Ring.lean Mathlib/Dynamics/TopologicalEntropy/NetEntropy.lean Mathlib/Dynamics/TopologicalEntropy/Semiconj.lean)
python research/atlas/formal/models.py ../mathlib4
python research/atlas/formal/models.py ../mathlib4 --all --batch-size 200
```

The first Python command checks the 72 selected examples. The second includes all 2,143 distinct settings. Use a smaller positive batch size to reduce memory consumption. The script compiles the four local Lean modules in a clean temporary directory, treats warnings as errors, and generates one arithmetic theorem and one dynamics theorem per case. Each batch builds a single list referencing every named dynamics proof. Its axiom report audits the combined dependencies, avoiding a separate traversal of the library for each example. Only `propext`, `Classical.choice` and `Quot.sound` are permitted.

Use `--emit ../Applications.lean` to retain the generated statements after a successful run. Search for `AttractionCases.solenoid_01`, `AttractionCases.graph_01` or `AttractionCases.lace_01`. The output imports `ModelEntropy` and is a companion to the four source modules.

Run `python research/atlas/formal/models_test.py` for [independent parameter checks](../research/atlas/formal/models_test.py) on all 2,143 generated statements. This reads the ordered digits and integer fields back from the Lean formulas and compares them with the raw tables. It also simulates failed batches and forbidden axioms. The tests use only Python.
