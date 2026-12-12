# Excluded Cantor sets inside single Runge–Kutta rounding cells

[Controller equations](step-closures.md#the-trial-and-its-error) · [Symbolic sets](frontier-steps-graphs.md) · [RK23 starts](../results/rk23-controller/oscillator/render/analysis.json) · [RK45 starts](../results/rk45-controller/oscillator/render/analysis.json) · [Verifier](../research/frontier/steps_rounding.py)

## Result

**No compact deterministic neighborhood attractor has a basin covering even one of the four full starting cells.** A cell consists of real triples $`(q,p,\log h)`$ that round componentwise to the archived binary64 starting triple. The result holds separately in each case for the two safety conventions below.

Keep the first two coordinates at their exact archived values. Write $`h_*=\exp(\ell_*)`$ for the proposal obtained from the stored log proposal $`\ell_*`$ in real arithmetic. There is a Cantor set of proposals $`h`$ within $`2^{-120}`$ of $`h_*`$ that cannot be in the basin of **any** such attractor. The table gives stronger bounds where available. A signed entry $`+D`$ means $`2^{-D-1}\lt h-h_*\lt2^{-D}`$. An entry $`-D`$ gives the same bounds on $`h_*-h`$.

| Controller | Case | Binary64 safety | Decimal safety | Hausdorff dimension of the excluded slice exceeds |
| --- | --- | ---: | ---: | ---: |
| RK23 | Case 381 | +167 | +250 | 0.0485 |
| RK23 | Case 883 | +280 | +346 | 0.0549 |
| RK45 | Case 335 | +120 | −154 | 0.0598 |
| RK45 | Case 448 | −124 | +123 | 0.0406 |

Each slice realizes **every future loop sequence** of the corresponding [certified graph](frontier-steps-graphs.md#entropy-and-least-periods) after a finite prefix. In particular that single cell contains starts whose limit set is any one of the graph's periodic orbits and starts whose limit set is the entire graph image. Allowing the two oscillator coordinates to vary gives excluded subsets of the three-dimensional cells with Hausdorff dimension exceeding two plus the last column.

These statements concern the autonomous **real** recurrence. The binary64 safety convention lifts the two factors 0.9 and 0.2 from binary64 to exact rationals. The decimal convention takes them as $`9/10`$ and $`1/5`$. Both use the archived dyadic oscillator parameters and the exact Runge–Kutta coefficients. No arithmetic rounding is applied between updates. The result bounds any possible basin around the exact archived start. It does not decide the limit set of that one point or exclude attraction for the closed relation allowing both switch decisions.

## Definition and exclusion mechanism

Let $`F`$ be the accepted-step map in the domain $`(q,p)\ne(0,0)`$, $`h>0`$, with strict acceptance at error below one. Here a compact deterministic neighborhood attractor $`C`$ satisfies $`F(C)=C`$ and attracts uniformly from a neighborhood. Its basin consists of points with $`\mathrm{dist}(F^n(x),C)\to0`$.

The [switch argument](frontier-steps-graphs.md#why-an-attractor-cannot-contain-these-sets) proves that no such $`C`$ can intersect the graph image $`\Lambda`$. The decisive step is an acceptance-side limit point with no deterministic predecessor in the compact core. Its backward histories accumulate on the graph's base orbit. We use that exclusion without assuming that any particular archived trajectory lies in $`\Lambda`$.

We construct real starts whose orbits approach $`\Lambda`$ and have nonempty limit sets there. Compactness would force any attracting $`C`$ to intersect $`\Lambda`$. Thus none of these starts belongs to such a basin.

## Reaching all graph futures

Use the [verified graph templates and endpoint frame](frontier-steps-graphs.md#an-orbit-for-every-walk), with $`S`$ the first two rows and $`U`$ the last row. The [new verifier](../research/frontier/steps_rounding.py) reruns the graph proof before fitting the initial path. There is one finite prefix, a finite sequence of base circuits and then an arbitrary infinite sequence of graph loops.

### Prefix construction

The numerical search began with a close passage of an approximate archive trajectory to a template. Take $`i`$ forward centers beginning at the archived state, then append the indicated source template starting at position $`j`$, followed by $`r`$ copies of the base circuit. Include the last endpoint. Source zero is the base circuit. Other sources count the nonbase paths in the corresponding graph record from one. The splice index $`j`$ starts at zero in the stored path before adding extra circuits.

| Case | Safety | $`i`$ | Source | $`j`$ | $`r`$ | Prefix updates | $`k`$ |
| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Case 381 | Binary64 | 1,518 | 8 | 90 | 14 | 1,919 | 121 |
| Case 381 | Decimal | 1,727 | 5 | 76 | 14 | 2,055 | 199 |
| Case 883 | Binary64 | 878 | 0 | 0 | 10 | 1,109 | 240 |
| Case 883 | Decimal | 1,118 | 0 | 14 | 10 | 1,335 | 295 |
| Case 335 | Binary64 | 6,787 | 0 | 0 | 28 | 8,933 | 78 |
| Case 335 | Decimal | 8,812 | 0 | 67 | 28 | 10,891 | 96 |
| Case 448 | Binary64 | 1,344 | 0 | 31 | 20 | 2,006 | 78 |
| Case 448 | Decimal | 1,329 | 0 | 3 | 20 | 2,019 | 78 |

Finite corrections give dyadic centers $`p_t`$ for $`0\le t\le n`$ where $`n`$ is the prefix length. At the left endpoint prescribe $`S_0(q,p,h)=(q,p)`$. At the right endpoint use the same $`U`$ as the graph. The later tests recheck the full prefix. The search trajectory and approximate closeness at the splice are not assumptions.

### Scaled prefix equations

Use local weights, interior residual weight and radii

```math
w_t=2^{\max(0,\lfloor(i-t)k/i\rfloor)},\qquad
W=2^{15},\qquad \epsilon=2^{-72},\qquad R=2^{-46}.
```

Work in coordinates $`v_t=w_t(x_t-p_t)`$ about the centers. The initial weights can be large while $`w_n=1`$. In these coordinates the step derivative becomes $`(w_{t+1}/w_t)DF(x_t)`$. Apply the [same comparison inverse](frontier-steps-graphs.md#a-finite-inverse-for-each-loop) to these rescaled derivatives with initial projection $`S_0`$ and terminal projection $`U`$. The first residual is the error in the two prescribed coordinates multiplied by $`w_0`$. Interior residuals are $`w_{t+1}(x_{t+1}-F(x_t))`$ and receive the additional weight $`W`$. The terminal residual matches $`U`$ to the start of the first base circuit. The following base circuit reads $`S`$ at the prefix endpoint.

Let $`Q`$ be the closed square in the two prescribed coordinates centered at the archived pair with max-norm radius $`2^{-k-76}`$. The tests prove the following bounds simultaneously for all of $`Q`$.

- Every weighted prefix residual at the centers, including both projections at the first join, is below $`\epsilon/8`$ in absolute value.
- For each time $`t`$ let $`b_t`$ bound the max norm response in $`v_t`$ to any comparison input of weighted norm at most one. The verifier obtains $`\epsilon b_t\lt R`$ throughout.
- On the entire tubes $`\|x_t-p_t\|_\infty\le R/w_t`$ all decisions are strict and the [interior derivative error](frontier-steps-graphs.md#nonlinear-estimates) is below $`1/8`$. The transfer from this prefix to the first base circuit is below $`1/5`$.

In particular the real initial proposal is within $`\epsilon b_0/w_0`$ of the last coordinate of $`p_0`$. The verifier compares that entire interval with $`h_*`$ and checks both signed bounds from the first table.

### Matching the scales

Write $`2^{-e}`$ for the residual radius of the original graph, with $`e=34,41,47,58`$ in table order by case. Between the prefix and any chosen graph future insert base circuits with successive residual radii

```math
2^{-72},\ 2^{-71},\ \ldots,\ 2^{-e}.
```

All these circuits use exactly the original graph base centers, interior weight and comparison inverse. Their residuals at the centers are below $`2^{-72}/8`$, checked afresh. Consecutive base centers join exactly. The last inserted circuit has the graph's standard residual radius. Thus all joins from then onward use the existing graph bounds.

Normalize each block's residual norm by its own radius and take the supremum. The ratio of neighboring radii is at most two in either direction. The comparison inverse maps the unit ball into the tested tubes. In the correction map the interior rows have derivative error below $`1/8`$. The join rows have exact own-block derivatives before subtraction from identity, so only the neighboring terms remain, bounded by $`2/5`$. These are different rows in a supremum norm. The overall contraction factor is at most $`2/5`$. The normalized initial residual is below $`1/2`$ by the new prefix tests and original graph estimates. The unit ball maps inside itself.

The fixed point is an orbit with exactly the two prescribed initial coordinates. Each finite correction at time zero depends continuously on those coordinates and on only finitely many future loops. Uniform convergence gives a continuous map from $`Q`$ times the space of one-sided loop sequences to real starting states.

### Reading the future and the limit set

The graph's distinguished positions identify each nonbase loop. Two different futures first disagree at a common return time. At least one of the two next loops has a distinguished position. If the starting states coincided, determinism would force that same position in the other future at the same time. Its offset identifies the beginning and hence the loop, a contradiction. Thus the continuous map is injective and is a homeomorphism onto its compact image. In each fixed-coordinate slice the image is a Cantor set.

Extend a chosen future by any past in the graph and take its bi-infinite coded orbit. The constructed orbit converges to this reference orbit with the appropriate time shift. Indeed, start the correction iterations for both systems at zero. At a block more than $`m`$ loops into the common future, the first $`m`$ iterations agree because each iteration reads at most one neighboring block on each side. Their remaining errors tend uniformly to zero as $`m\to\infty`$. This proves convergence and equality of limit sets. A repeated primitive word therefore gives precisely its periodic orbit as limit set. A future containing every finite word infinitely often gives the whole graph image.

The verifier checks that both proposals exceed one. Hence $`|\log h-\log h_*|\le|h-h_*|`$. Every stored coordinate has absolute value above $`1/64`$, so the distance to the nearest binary64 rounding boundary is at least $`2^{-60}`$. All changes in all three stored coordinates are strictly smaller than this distance.

## A dimension bound inside one cell

Measure distances at graph returns in the norm $`\|T v\|_\infty`$ for the stacked frame $`T=(S^\top,U^\top)^\top`$. For each graph loop $`a`$ of length $`n_a`$ the verifier encloses

```math
L_a\ \ge\ \max\left(2,
\left\|T J_{n_a-1}\cdots J_0 T^{-1}\right\|_\infty\right),
```

where each $`J_i`$ can be any matrix from the derivative interval on the corresponding graph box. Products use a balanced multiplication order to reduce interval overestimation. For two orbits sharing a loop, their difference at each step obeys a linear recurrence with the derivative averaged on the segment between their states. Each box is convex, so the estimate applies to those matrices. The fixed prefix and inserted base circuits likewise give some finite common Lipschitz bound $`H`$ from initial coordinates to the first free return.

The sets of possible return states for different next loops are compact and disjoint. For compactness one can take all forward graph-tube trajectories beginning at a return. A diagonal subsequence retains the successive symbols and all states in their closed boxes. Every branch is continuous there. Disjointness follows from the distinguished positions. Thus different next loops require return states separated by some $`\delta>0`$.

For the table value $`s`$ the verifier checks $`\sum_a L_a^{-s}>1`$ by strict interval comparison. By continuity there is a $`d>s`$ with equality at $`d`$. Choose the future loops independently with probabilities $`L_a^{-d}`$. For a finite common word $`u`$ put $`L(u)=\prod_{a\in u} L_a`$, with multiplicity. Two initial states that first disagree after $`u`$ must be at distance at least $`\delta/(H L(u))`$.

Fix a small ball of radius $`r`$ meeting the constructed set. For one member of the ball take the shortest prefix $`u`$ with $`L(u)\ge\delta/(2Hr)`$. Every other member in the ball must share it, by the separation estimate for shorter prefixes. The probability of this cylinder is $`L(u)^{-d}\le (2Hr/\delta)^d`$. Consequently each slice has Hausdorff dimension at least $`d`$, by summing these mass bounds over any covering. Giving $`Q`$ its normalized area measure independently adds a factor bounded by a constant times $`r^2`$, because the initial oscillator coordinates are prescribed exactly. This proves an ambient lower bound of $`2+d`$. Replacing $`h`$ by $`\log h`$ is bi-Lipschitz on the compact proposal intervals.

## Reproduction

From the repository root with Python 3.12 and python-flint 0.9.0 run

```sh
python research/frontier/steps_rounding.py
```

Select one case and safety convention with `--case 381 --safety binary64` or analogous arguments. The script reuses the [graph records](frontier-steps-graphs.md#the-graph-and-the-dynamics) and reconstructs the prefixes without stored trajectory arrays. It runs the graph and switch checks as part of the proof.
