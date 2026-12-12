# An exact number of interventions, or no finite number

[Results](frontier-hidden.md) · [One horizontal push](frontier-kick.md) · [Sheet actions](frontier-five.md) · [Exact verifier](../research/frontier/pulses.py)

Suppose an observer knows the scalar record, can wait as long as desired and may apply calibrated pulses at times chosen from all previous observations. Can the true system still remain hidden until the last pulse?

**Every positive integer is possible.** Even on one pair of systems the answer depends on the allowed physical intervention. Here pulses are short advances along a smooth prescribed control field. Their only observable effect on our examples is a small change of position along the orbit, measured with the same sensor. They are distinct from [literal horizontal translations](frontier-kick.md). The pulse law is fixed and smooth on the ambient space for all the systems together.

## Exact statements

Take a prime $`p`$ and an integer $`k\ge2`$. Use the $`p`$ nonhomeomorphic [attracting domains in three-space](frontier-many.md) or the [thin version](frontier-thin.md) with the same sheet actions. The finite argument also works on the [geodesic examples](frontier-five.md) when $`p`$ is large enough. A passive delay record recovers the base state but leaves a whole fiber possible. The laws here have the uniform conditional distribution on that fiber.

One can choose a control field with the following properties.

1. With **at most $`k`$ pulses**, every deterministic adaptive protocol gives exactly the same sets of possible transcripts and the same probability laws in every type, conditional on any starting base state with a uniform sheet. This includes complete intermediate passive records and unlimited waiting. Independent measurable randomization does not help.
2. With **$`k+1`$ pulses** one can identify the type with certainty from any base state whose regular lift has dense forward tails. This has probability one. Each pulse needs only $`p`$ alternatives in its response, just **one bit** when $`p=2`$. All amplitudes can be arbitrarily small. The schedule can even be planned without adapting to the responses.
3. For the same systems there are alternative fields for which one pulse suffices, two are necessary and sufficient, or **no number of pulses** identifies the type. The last field can reveal genuine information about hidden states within each type. It still leaves the types indistinguishable.

The exact finite thresholds refer to identifying the type, with almost-sure success for an ergodic full-support law, or on all histories with dense regular lifts. A specified exceptional periodic orbit need not enter a given control region. All probabilities in the lower bounds are exact. A transcript comprises records, timings, requested amplitudes and responses.

## Permutations and colors

Use the [finite group calculation](frontier-five.md#step-1-a-finite-experiment-over-a-prime-field). In a regular frame write a label as $`(C,u)`$, with $`C`$ upper triangular of size $`k`$ over $`\mathbb F_p`$, $`\mathrm{tr}(C)=t`$, and $`u\in\mathbb F_p^k`$. The hidden type is $`t`$. A change to a local frame acts through some $`g=(v,w,B)`$ by

```math
  (C,u)\longmapsto(C+B,\ u+w-(C+B)v),\qquad \mathrm{tr}(B)=0 .
```

Read all vector operations in this formula in the finite field. Put $`k+1`$ small, pairwise separated control regions on the base in evenly covered flow boxes. Each meets the observed attractor and has a chosen local frame. Inside region $`i`$ the actuator uses the color $`u_i`$ for $`1\le i\le k`$. Inside region zero it uses $`\sum_i u_i`$. Colors always refer to the current **local** label.

### Making a pulse

Let $`X`$ be the original flow generator. In a slightly smaller part of each box choose a smooth nonnegative bump $`\beta`$ with a nonempty plateau of value one meeting the attractor in its relative interior. On a sheet of color $`c`$ put

```math
  Y=(1+\bar c)\,(\beta\circ\pi)\,X ,
```

where $`\bar c`$ is the representative from zero through $`p-1`$ and $`\pi`$ is the covering projection. Set $`Y=0`$ off the boxes. The vanishing near the edges makes this smooth. For domains use smooth extensions on the collar. For the thin models use covering charts on trapping neighborhoods. Extend by cutoffs and sum over disjoint embedded systems. This gives one ambient control field.

A pulse of requested size $`a`$ applies the time-$`a`$ map of $`Y`$, with ordinary observation between pulses. In the support of a bump the point stays on the same local orbit segment and in the same sheet during a pulse. A stationary point of $`Y`$ cannot be crossed in finite control time by uniqueness. Thus a single pulse, even observed throughout, reports at most the one local color given the base state. On an inner plateau a sufficiently small positive $`a`$ advances the orbit by exactly $`(1+\bar c)a`$. These small advances are distinguishable in a flow box. A passive delay vector before and after the pulse suffices to read the color. This also implements a brief smooth control in a separate control interval by integrating a smooth time profile of total amplitude $`a`$ against $`Y`$.

## Why adaptive tests fail through pulse k

For the lower bound refine each transcript to include the true projected path and local color for every pulse in the nonzero bump region, even if the amplitude is zero or the actual observation window too short to recover it. The original observation follows by forgetting information.

Fix a starting base state and choose a regular lift. A possible transcript specifies a path of the base including the effects of earlier pulses. Lift this path from the chosen regular frame. At its $`j`$th informative pulse the change to the chosen local frame is $`(v_j,w_j,B_j)`$. Thus the local vector entering the color is

```math
 U_j=u+w_j-(C+B_j)v_j .
```

With at most $`k`$ such vectors the differences $`v_j-v_1`$ span a proper space. Take a nonzero row $`\lambda`$ killing those differences, with first nonzero coordinate $`i`$. To change the type from $`t`$ to $`t'`$ use

```math
 L=(t'-t)e_i\lambda/\lambda_i,\qquad
 (C,u)\longmapsto(C+L,\ u+Lv_1).
```

It preserves every $`U_j`$ because $`L(v_1-v_j)=0`$. It changes the trace correctly and preserves triangularity. If there are no informative pulses choose any bijection. The equality of the local vectors proves by induction that the new state yields exactly the specified transcript, since the base trajectory and the next prescribed action then agree. For that transcript the change is a bijection, with its inverse obtained by reversing the trace difference. Hence every transcript has the same number of realizations across types. The choice of bijection can depend on the transcript. A single global matching is unnecessary for this probability calculation. Conditioning on a random seed proves the claim for randomized protocols too.

## A schedule that recovers the trace

Follow the known regular lift in the model. At region zero choose a visit with the identity frame. At the $`i`$th region choose a visit with frame $`(e_i,0,0)`$. These are visits to prescribed relatively open subsets of the regular cover, so dense forward tails guarantee them in that order. The regular frame is a computational reference, chosen freely over the known base state. No access to the true sheet is required. Leave enough time between visits for the sample windows.

Plan all visits first on the unpulsed path in the **interiors** of the plateaus. There are finitely many visits. For sufficiently small amplitudes the accumulated time advance is small enough that every possible experiment stays in the same local frames and plateaus at those times. This follows either from continuity at zero or from the cumulative bound $`p\sum_j|a_j|`$. Thus the times can be fixed in advance once the base trajectory is known.

The decoded field elements are

```math
 c_0=\sum_i u_i,\qquad c_i=u_i-C_{ii},\qquad
 \boxed{t=c_0-\sum_{i=1}^{k}c_i}.
```

Here the color is the measured advance divided by the requested amplitude, minus one. For a fixed trace the ordered list of field elements is uniform on the affine hyperplane specified by the boxed equation. Indeed the vector $`u`$ is uniform, and the diagonal is uniform of that trace. Every sublist of $`k`$ responses has the uniform law on all $`p^k`$ lists. The preceding argument also covered every other adaptive choice of times and regions.

## One, two and infinitely many

Keep the same passive models. Choose a different field by the same bump construction.

- **One.** Use the color $`t`$ itself in a region. A visit to its plateau reads the type. Passive observations alone agree. This case deliberately encodes the type in the actuator.
- **Two.** In two separate regions use $`u_1`$ and $`u_1+t`$. Each by itself is uniform for a uniform sheet in every local frame. Two visits with identity frames give the trace by subtraction. This works for arbitrarily small amplitudes with the same planning argument.
- **Indefinitely hidden.** In one region read $`u_k`$ only. The pair $`(C_{kk},u_k)`$ has the same uniform distribution in every type since another diagonal entry can absorb the trace. Its transformation is
  $`(d,z)\mapsto(d+B_{kk},z+w_k-(d+B_{kk})v_k)`$,
  independent of all remaining entries. Match these two coordinates once. This fixed match in the starting frame respects all future colors in every frame under every adaptive continuation. The two visits with frames $`1`$ and $`(e_k,0,0)`$ can determine both coordinates. Thus an active experiment recovers two field elements beyond the passive state, yet its complete input-output behavior leaves every type possible. The equality holds for all finite tests and for infinite sequences with no accumulation of control times. The same factor argument applies to bounded time-varying inputs multiplying this field.

In the last example the single actuator is restricted. Arbitrary unrelated vector fields on the different domains would allow one to encode their identity directly.

## A general decision rule for this experiment

For any finite family of colored boxes of the above kind, attach to each starting label $`a`$ its finite list of colors $`(c_i(ga))_{i,g}`$, running over the boxes and the entire finite transport group. Two identical lists remain indistinguishable under all protocols because each step consults just one entry in the appropriate frame. On a dense regular history one can request every entry in a finite planned sequence. Thus equality of sets of lists is necessary and sufficient for equality of possible complete transcripts on such a history. Equality with multiplicities for equal sheet counts is necessary and sufficient for equality of the laws with uniform sheets. This is a finite decision rule even when the allowed waiting times are continuous.

The construction uses the elementary fact that the sum of hidden shares can be fixed while every proper sublist is uniform. Related ideas are classical in [secret sharing](https://doi.org/10.1145/359168.359176). Here the lower bound is over **all** transports, including choices made in response to earlier outputs. For general identification with designed experiments see [Sontag](https://arxiv.org/abs/math/0111135). The [checker](../research/frontier/pulses.py) independently evaluates the schedule and trace-changing bijections on small fields. The geometric realization and arbitrary protocol bound are proved above.
