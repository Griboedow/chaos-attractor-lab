# What can one angle tell us about a three-dimensional world?

[Shape lab](frontier.md) · [Earlier hidden shapes](frontier-hidden.md) · [Reproduce the checks](reproduction.md#verify-the-shape-lab)

A camera reports one number. Two different shapes can give it exactly the same noiseless picture forever, even when almost every recording has a unique starting point on each shape. Can random motion, a change of clock or a small push reveal the difference?

[Move one frame](https://griboedow.github.io/research/chaos-attractor-lab/docs/frontier-alias.html#experiment) · [Price a recording](https://griboedow.github.io/research/chaos-attractor-lab/docs/frontier-information.html#experiment) · [Read two coordinates](https://griboedow.github.io/research/chaos-attractor-lab/docs/frontier-actuator.html#experiment)

## Choose the data first

An **exact law** gives the joint probabilities of readings at all permitted lists of times. A **single path** supplies only one realization. In a trap, repeated visits let one path reveal stationary probabilities. In free space the particle can escape and never return.

In the diffusion experiments the reading is the cosine of azimuth. The instrument is exact. Noise moves the particle itself. In the first two questions the model is

```math
 dX_t=(-\kappa X_t+b(X_t))\,dt+\sigma\,dW_t,\qquad
 H_t=\frac{x_t}{\sqrt{x_t^2+y_t^2}},
 \qquad X_t=(x_t,y_t,z_t).
```

Here $`b`$ is smooth with compact support, the isotropic noise has strength $`\sigma>0`$, and the trap is either present ($`\kappa>0`$) or absent ($`\kappa=0`$). The clock is known. Each proof specifies the allowed initial states. The topological constructions below use a broader class of sensors.

| Data | Result | Essential limit |
| --- | --- | --- |
| [One trajectory in a trap](frontier-one-path.md) | Identifies the trap strength and the field up to scale and two reflections when horizontal curl is nonzero somewhere. | Infinite time. A counterexample at zero curl gives even the same horizontal process law. |
| [Regular camera in free space](frontier-grid-law.md) | Every positive spacing gives the continuous observation law. [Nonzero curl](frontier-grid-curl.md) then identifies the field up to similarities. | Exact distributions of samples at arbitrary grid positions. |
| [A sparse change of clock](frontier-grid-trap.md) | A single trapped path can suffice with a vanishing fraction of known, vanishing timing changes. | Infinitely many measurements. [Two incommensurable delays](frontier-sampling.md) also suffice in both models at the level of laws. |
| [Hidden topology](frontier-normalization.md) | Local injectivity makes the classification finite with marked orders. Without it infinitely many topologies can agree. | Even a two-state bound per record allows the counterexample. |
| [Description length](frontier-information.md) | Entropy, dimension and the number of hidden lifts have separate costs. | Offline encoding of a known orbit. Estimating one from noisy data is a separate problem. |
| [Weak random motion](frontier-symmetry.md) | Distinct topologies separate on the hyperbolic sets under the local rank hypotheses. | Small noise, small time steps and long duration, with no relative rate. |
| [A calibrated displacement](frontier-actuator.md) | A single reversible actuator identifies a compact drift with horizontal motion, the noise strength and the starting law up to vertical translation. | At most six readings per run in continuous time, all finite pulse schedules, exact laws. |

## 1. Can one particle reveal the field?

Horizontal curl measures circulation around small horizontal loops. It need only be nonzero in one place. In a [harmonic trap](frontier-one-path.md) fast excursions measure circulation as a function of the unseen height. Repeated visits outside the compact perturbation let us compare these functions. The result determines the full vertical velocity too. Absolute length remains unknown because scaling the particle's position, drift and noise together preserves every angle.

The [unconfined case](frontier-grid-curl.md) has an extra freedom to translate height. There an infinite path can still leave uncertainty, as shown by the [escape argument](frontier-noise.md). The limit of weak confinement is singular. The one-path proof includes a necessary growth rate for the duration in a specified testing problem.

## 2. How fast must a camera be?

In free space the [regular clock theorem](frontier-grid-law.md) requires no upper bound on the time step. To compare all joint laws at $`n`$ times, compare all lists of at most $`2n+1`$ grid positions. They may be arbitrarily far apart.

One [pair of rotating fields](frontier-alias.md) shows why this need not help in practice. At every tick one particle has completed one extra turn per interval. Until a rare excursion the two full state sequences can be coupled to coincide. Even exponentially many readings in the inverse noise variance can leave the error near one half. Move just one reading halfway between ticks and the error can tend to zero.

In a trap, [two delays](frontier-sampling.md) work by a uniqueness theorem for analytic functions. [Sparse changes](frontier-grid-trap.md) work by learning time derivatives. For a fixed pair every sufficiently small constant gap works too. A [sufficient bound in terms of line integrals](frontier-grid-trap.md#an-explicit-spacing-bound-from-line-integrals) can be checked without finding any eigenvalues. Every positive spacing works if the full curl of each perturbation is odd about the trap center. The trapped result for **all** constant gaps and arbitrary compact perturbations is unresolved.

## 3. How many different attractors can explain exactly the same noiseless signals?

For a transitive locally maximal hyperbolic flow without equilibria, suppose the recording distinguishes sufficiently close states. [A common intermediate flow](frontier-normalization.md) then turns even variable numbers of realizations of one signal into an ordinary finite covering problem. A finite permutation group classifies the possibilities once the marked orders are fixed. It suffices to specify them for periodic recordings visiting just one open patch.

Allow arbitrarily close states to give exactly the same record and this conclusion can fail. The [counterexample](frontier-normalization.md) has countably many mixing attractors in three-space with different first Čech cohomology ranks. Every recording has at most two realizations on each, almost surely only one. They share entropy, Hausdorff dimension, stationary record law and sets of least periods over each periodic signal. Counting multiplicities would expose the construction.

## 4. How many bits does a history cost?

For [smooth suspensions over mixing hyperbolic surface sets](frontier-information.md), the worst-case cost of specifying an orbit to uniform spatial accuracy $`\epsilon`$ for time $`T`$ is

```math
 \frac{h_{\rm top}T}{\log 2}
 +d\log_2(1/\epsilon)+\log_2(pD)+O(1)
```

bits in the fixed construction with $`p`$ possible types and $`D`$ lifts of each base state per type. The first term buys time, the second ($`d`$ is Hausdorff dimension) buys spatial precision and the third chooses the physical lift. The error stays bounded as both demands increase. Typical trajectories have their own entropy and dimension coefficients.

The same article bounds the chance of success with adaptive noisy measurements. In one binary protocol with a threshold of $`k+1`$ queries, even with feedback the next query cannot improve the chance of a correct answer. The one after that can.

## 5. Can two shapes survive every noisy test?

[Weak noise alone](frontier-symmetry.md) rules this out for the indicated nonperiodic hyperbolic sets in three-space. Both full recordings must be locally injective. Just one of the proposed models needs three noiseless readings with independent gradients at one point. Start with an ergodic full-support invariant law on each set. In the joint limit indicated above a single trace then separates different homeomorphism types with error tending to zero. The same article gives a finite pulse bound without the gradient hypothesis.

With compact support and global motion in free space the [actuator theorem](frontier-actuator.md) works even without hyperbolicity or curl. Use repeated copies of one known displacement $`(0,a,c)`$ and its negative, with $`ac\ne0`$. Six scalar readings per run suffice to characterize the entire drift from the family of controlled laws when it has any horizontal component. Nothing bounds the number of pulses or repetitions. There is also a version with at most one action per clock tick and no six-reading bound. Purely vertical motion can remain hidden forever.

## How to check these claims

The linked articles contain mathematical arguments, counterexamples, references and scope restrictions. They are research manuscripts. The [seven programs](../research/frontier/check.py) in `--suite observability` check finite identities, permutations, constructed examples and symbolic calculations. These are partial checks. They do not formally verify the proofs or establish publication priority. The interactive examples evaluate elementary special cases.
