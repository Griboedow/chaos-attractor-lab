# Why a perfect matching of trajectories cannot be measured

[The two attractors](frontier-marked.md) · [Experiment](https://griboedow.github.io/research/chaos-attractor-lab/docs/frontier-marked.html#experiment) · [Finite checks](../research/frontier/marked.py)

Fix any pair in the [marked construction](frontier-marked.md), with threshold $`k\ge2`$. At each time the two states give the same reading. Consider any **stationary** joint law of their trajectories with normalized volume on the first attractor. Even knowing the exact first state, every measurable predictor of the second state succeeds with probability **at most one half**. This bound is attained. If one uses only the reading and the second marginal is volume, the probability is just $`1/D`$, where $`D`$ is the covering degree.

A second question concerns algorithms allowed to make occasional errors in following the dynamics. For a rule using a uniform grid at resolution proportional to $`3^{-N}`$ upstairs, the optimal one-step inconsistency has order $`1/N`$. Arbitrarily small positive error and zero error give different answers.

## All stationary couplings over the readings

Write $`X`$ for the rectangular torus, $`M_0=X/H_0`$, and $`M_1=(X\times\Omega_1)/G`$. A pair with the same reading has the form

```math
 \big(H_0 q,[q,a]\big),\quad q\in X,\quad a\in\Omega_1.
```

Two representations differ by the diagonal action of $`H_0`$. One update sends $`(q,a)`$ to $`(dq,a)`$. Lift any stationary law by choosing uniformly among the $`|H_0|`$ representatives of each pair. The lift is invariant because the update commutes with the free action and takes each such finite fiber bijectively to the next. Its torus marginal is Haar volume, by the assumed first marginal and uniform lifting.

Multiplication by $`d`$ is ergodic for Haar volume. For example, the Fourier coefficients of an invariant square integrable function agree along each sequence of nonzero frequencies $`m,dm,d^2m,\ldots`$, so they vanish by square summability. Conditioning the lifted law on each positive-mass label gives invariant measures whose convex combination is Haar volume. Each must equal Haar volume by ergodicity. Equivalently, almost every point for each conditional measure is Haar-typical since the conditional measures are absolutely continuous and time averages of a countable dense family of continuous functions determine the law.

Thus **every** stationary law here is a product upstairs of Haar volume and an $`H_0`$-invariant probability on $`\Omega_1`$. Conversely every such product descends to one. Each second marginal is normalized volume, since any fixed label projects Haar volume onto that marginal. This also proves uniformity over the $`D`$ labels when conditioning just on the reading.

The orbit of $`(C,u)\in\Omega_1`$ under $`H_0`$ consists of $`(C,u+Cv)`$. Its size is $`2^{\mathrm{rank}(C)}`$. Trace one forces at least two elements, with equality for $`C=e_ke_k^\top`$. In any measurable frame over the first state the conditional probabilities are constant on these orbits, proving the bound. Taking the uniform measure on one two-element orbit and picking one of the two states in a measurable frame attains it. Such a frame exists by taking the lexicographically least point in a finite fiber in half-open torus coordinates. The minimum conditional Shannon entropy of the second state given the first at the same time is exactly one bit.

**Even access to the entire first trajectory does not improve the bound.** Take a two-sided stationary version. For a finite block of the first trajectory beginning at time $`-m`$ and containing time zero, conditioning on that block is conditioning on its initial state, since the future is deterministic. The second state at time zero is obtained by a bijection from its possible labels at time $`-m`$. Every conditional label probability therefore remains at most one half. Use a measurable frame at zero and pass to the increasing union of blocks by martingale convergence, one label at a time. Given the first trajectory, the entire second trajectory is determined by this one label since transport is invertible along the observed path. The ambiguity concerns the entire trajectory and contributes zero entropy per unit time.

In particular no measurable map over the readings can commute almost everywhere with the dynamics. Its graph with the volume law would give success one. The [orbit graph bijection](frontier-marked.md#every-orbit-with-its-own-record) is necessarily nonmeasurable. No conclusion about measurable isomorphisms **without** the observation constraint is needed.

## How often must a finite rule break?

Take $`d=3`$, normalize each torus coordinate to period one, and partition each into $`2\cdot3^N`$ equal half-open intervals. A predictor assigns a state over the same reading to each first state. In the frame of the true point $`q`$ upstairs it amounts to a label function $`a:X\to\Omega_1`$ with $`a(hq)=ha(q)`$ for $`h\in H_0`$. A level-$`N`$ rule makes this label constant on each product cell. This is a constraint on the discrete choice of sheet. The reading itself is available exactly. Set

```math
 \delta(a)=\Pr\{a(3q)\ne a(q)\}
```

for uniform $`q`$. This is precisely the probability that predicting and then updating disagrees with updating and then predicting.

**Lower bound.** The law of $`a(q)`$ is $`H_0`$-invariant by symmetry of Haar volume, so each atom has mass at most $`1/2`$. Choose an integer $`c`$ with $`3^c\ge8n`$, where $`n=\dim X`$. Conditional on a cell, each coordinate of $`3^{N+c}q`$ comes from a uniform interval of length $`3^c/2`$ modulo one. Its law differs from uniform in total variation by at most $`2/3^c`$, by discarding a last partial turn. The product differs by at most $`2n/3^c\le1/4`$. Thus after $`N+c`$ steps the chance of agreement with the initial constant label is at most $`3/4`$. A union bound and invariance give

```math
 \delta(a)\ \ge\ \frac{1}{4(N+c)}.
```

**Upper bound with a bijection on each fiber.** Use the last two $`y`$ coordinates with row labels $`0,e_k^\top`$ in the original period-two convention. Let $`b(q)`$ be the sum of their integer parts modulo two. The last row of $`B`$ can only exchange them and the translations add $`v_k`$ to their parity. Thus $`b(gq)=b(q)+v_k`$. The two bijections

```math
 P_b(C,u)=(C+e_ke_k^\top,u+b e_k)
```

satisfy $`gP_b=P_{b+v_k}g`$. The rule $`P_{b(q)}`$ is consequently independent of the chosen frame as a map between the two whole fibers. The same holds for $`P_{b(3^j q)}`$ if the choice of $`j`$ is $`G`$-invariant. At a first state represented by $`q`$ the corresponding predicted label is obtained by applying that bijection to $`(0,0)`$.

Use the fractional part of the first period-two $`z`$ coordinate. It is $`G`$-invariant and uniform, with independent uniform ternary digits, shifted by one place per update. Fix a window length $`r\ge1`$ and $`L=\lceil 3\log_3(r+1)\rceil`$. Rank all length-$`L`$ words in some fixed order. At positions $`j=0,\ldots,r-1`$ inspect the words beginning there. Use the lowest-ranked word, breaking ties by the earliest position, and use $`b(3^jq)`$ at its position. This rule fits level $`N=r+L`$ using half-open expansions.

The two successive windows together see $`r+1`$ words. Any two coincide with probability $`3^{-L}`$ even with overlap. At lag $`l<L`$ exactly $`3^l`$ of the $`3^{L+l}`$ strings are periodic with that lag. With no collisions a uniformly random ranking puts the minimum at either endpoint with probability $`2/(r+1)`$. Otherwise the same absolute position wins both windows and the predictions commute. Averaging over rankings gives a **fixed** order with

```math
 \delta(a)\le \frac{2}{r+1}+\binom{r+1}{2}3^{-L}
 < \frac{5}{2(r+1)}.
```

The same bound applies to the probability of failing on even one sheet of a fiber, since the two bijections commute along the edge whenever the winner persists. For all sufficiently large $`N`$ one may take $`r=\lfloor N/2\rfloor`$, using only a coarser nested grid. The lower bound applies even to a single predicted label. Thus the optimal order is $`1/N`$ for both versions, with the dimension fixed. The estimate is for this explicit information model. It does not impose a universal bit cost on arbitrary encodings.

## Independent copies

Taking $`b`$ independent copies gives minimum stationary conditional entropy $`b`$ bits and maximum success $`2^{-b}`$. Indeed the same argument applies to the product torus and the product action, where every label orbit has at least $`2^b`$ elements and a smallest orbit attains the bound. The loop threshold remains $`k`$ by applying each relabeling coordinatewise and testing a basis in the first factor. The products still have different fundamental groups. In the norm calculation the holonomy order is now $`2^{kb}`$, and the difference in singleton counts is $`b2^k`$.
