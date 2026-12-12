# A machine-checked test for attraction and mixing

[Atlas](atlas.md) · [Lean proof](../research/atlas/formal/Attraction.lean) · [Run the check](#reproduction) · [Inputs](../records/atlas.json)

A finite plot cannot distinguish a long transient from a true attracting set. For the [three families](atlas.md), the decisive estimate compares two points **over the same base point**. Their trajectories remain in matching fibers forever. Even when the base stretches nearby points apart, the two matched states approach each other.

The [concrete Lean development](atlas-models.md) applies these results to the actual updates in all 2,143 parameter sets. It proves compact attraction, mixing, dense periodic points, uniqueness of periodic lifts and positive topological entropy. The links below explain the common proof and the independent arithmetic checks. Exact entropy values, geometric distinctions, dimension formulas and the fidelity of a particular rendering need separate arguments.

## Which set attracts?

Suppose $`N`$ is a nonempty compact block in a Hausdorff space, $`F`$ is continuous on $`N`$, and $`F(N)`$ lies in its interior. Define

```math
K=\bigcap_{n\ge 0} F^n(N).
```

In the `Chaos.Trap` namespace, `attractor` proves that $`K`$ is nonempty, compact, inside the interior of $`N`$, and satisfies $`F(K)=K`$. For every open neighborhood of $`K`$, all initial states in $`N`$ enter and remain there after one common finite time. The theorem `maximal` proves that every subset $`S`$ of $`N`$ with $`S\subseteq F(S)`$ lies in $`K`$.

The reverse inclusion $`K\subseteq F(K)`$ requires care for a many-to-one map. A given point of $`K`$ has a predecessor in each finite stage. Intersect the nested compact sets of **all** these predecessors to find one in $`K`$. Picking an arbitrary predecessor at each depth would leave a consistency gap.

## How fast, and which dynamics?

Take a metric state space and a continuous projection $`\pi`$ from $`N`$ onto a Hausdorff base. Assume that $`\pi F=g\pi`$ there and $`g`$ is onto. Let $`D`$ bound the diameter of every fiber. Suppose $`0\le q<1`$ and

```math
\pi x=\pi y \quad\Longrightarrow\quad d(Fx,Fy)\le q\,d(x,y)
\qquad(x,y\in N).
```

The following results are in `Chaos.Skew`.

| Lean theorem | Conclusion |
| --- | --- |
| `exponential` | Every $`x\in N`$ admits a partner $`y\in K`$ with $`\pi y=\pi x`$ and $`d(F^n x,F^n y)\le Dq^n`$ simultaneously for all $`n`$. The partner need not be unique. |
| `decay` | The bound tends to zero. |
| `periodic_lift` | Every fixed point of $`g^p`$, $`p>0`$, has exactly one lift in $`K`$ fixed by $`F^p`$. |
| `dense_periodic` | Dense periodic points of $`g`$ imply dense periodic points in $`K`$. |
| `mixing` | Topological mixing of $`g`$ implies topological mixing on all of $`K`$. |
| `recurrent_visits` | If the projected orbit visits every nonempty open set arbitrarily late, the original orbit does the same for every open set meeting $`K`$. |
| `graph` | For injective $`g`$, projection restricts to a bijection from $`K`$ to the base. |

The key step for mixing is `launch`. For an open target meeting $`K`$, go backwards inside $`K`$ until a whole fiber maps inside the target by contraction. Compactness makes the same statement true on an open neighborhood in the base. This reduces visits between two targets to visits between open sets of the base, with two fixed time shifts. No branch separation is needed.

## How the hypotheses are met

Use the product max metric in the model coordinates. In each row, $`D`$ bounds full fiber diameter before iteration. The [verifier](../research/atlas/formal/verify.py) writes a Lean theorem for every case ID using its exact integers and fractions. The theorem proves the indicated arithmetic premises, independently of any floating point trajectory.

| Family and analytic argument | Block and projection | Per-case arithmetic checked in Lean |
| --- | --- | --- |
| [Solenoids](atlas-solenoid.md) | Closed unit disks over the circle, $`D=2`$. Project to the angle. | Degree, exponent, bias, winding coprimality, positive contraction bound $`q=\rho<1`$, radius test, wall and separation margins. |
| [Rough tori](atlas-graph.md) | $`\lvert z-C(x)\rvert\le e+1/20`$ over the two-torus, $`D=2e+1/10`$. Project to the two angles. | Trace, profile constraints, $`q=r`$, wall, ripple, and strict roughness inequality $`tr-r^2-1>0`$. |
| [Tent maps](atlas-lace.md) | $`\lVert Y\rVert_\infty\le2`$ over the unit interval, $`D=4`$. Project to $`t`$. | Mesh, digit count $`k`$, all digit bounds, $`k<(mq)^4`$, $`q<1`$, and $`2q+(m-1)/m<2`$. |

In the last row $`q`$ denotes the rational upper bound in the registry. The fiber multiplier is bounded by $`k^{1/4}/m`$ and the translation by $`(m-1)/m`$ in the max norm. This explains the two strict tests and provides a direct trapping block. The displayed section alone has no such claim of invariance.

## Reproduction

For the full proof including the trigonometric and piecewise maps, use the [model checker](atlas-models.md#reproduction). The commands here run the smaller abstract and arithmetic layer.

Use Python 3.10 or later, Git, and Lean 4.24.0 with Lake. Prepare [Mathlib at the checked revision](https://github.com/leanprover-community/mathlib4/tree/f897ebcf72cd16f89ab4577d0c826cd14afaafc7) outside the research checkout. From the lab root run

```sh
git clone --branch v4.24.0 --depth 1 https://github.com/leanprover-community/mathlib4.git ../mathlib4
(cd ../mathlib4 && lake exe cache get Mathlib/Analysis/SpecificLimits/Basic.lean Mathlib/Topology/MetricSpace/Basic.lean Mathlib/Tactic/NormNum.lean)
python research/atlas/formal/verify.py ../mathlib4 --emit ../Atlas.lean
```

With a prepared checkout, only the last command is needed. The optional `--emit` retains the exact generated source. Inspect any individual theorem, for example `Cases.solenoid_01`, then rerun the kernel check with

```sh
(cd ../mathlib4 && lake env lean -DwarningAsError=true ../Atlas.lean)
```

For all 384 solenoid designs, 192 graph designs and 1,567 distinct tent maps, run

```sh
python research/atlas/formal/verify.py ../mathlib4 --all
```

This decodes every [trial table](../records/atlas-trials), uses the same three predicates as for the named examples, and checks family counts and unique case IDs. Run [the independent search replay](../research/atlas/check.py) to check that the tables are exactly the deduplicated output of the search.

### Lower memory use

To limit peak memory, split the same proof into sequential Lean processes. For example, the following command checks up to 128 cases at a time.

```sh
python research/atlas/formal/verify.py ../mathlib4 --all --batch-size 128
```

The batch size must be a positive integer. Omit `--all` to check only the 72 selected cases. Without `--batch-size`, one process checks the entire selection. Smaller batches repeat more work because each process checks the same nine general results. Every case is checked exactly once across all batches. After all checks pass, `--emit` writes the declarations together in one file with one copy of the general proof.

The verifier checks the Mathlib revision and requires exactly one axiom report per theorem in each process. The only permitted dependencies are `propext`, `Classical.choice` and `Quot.sound`. A failed process or a missing, repeated or unexpected result prevents the final success report.

Run `python research/atlas/formal/test_verify.py` for [lightweight tests](../research/atlas/formal/test_verify.py) of the partition, coverage and rejection checks. These tests simulate Lean output and require only Python.
