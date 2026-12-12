# What the archived starting points actually reach

[Search the case register](https://griboedow.github.io/research/chaos-attractor-lab/docs/attraction-audit.html#case-index) · [Read all verdicts](attraction-audit.md#case-index) · [Replay](#reproduction) · [The 2,143 constructed maps in Lean](atlas-models.md)

Consider one fixed Gaussian FastICA input. Of 64 starting directions, **10** enter a trap with positive entropy, **17** converge to fixed points, and **37** converge to a two-cycle. The distinction between a map, an invariant set and one orbit changes the answer to the question “is this an attractor?”

## Which questions changed?

The [earlier register](https://github.com/Griboedow/chaos-attractor-lab/blob/f58442d88a4f01e10bbc09196d9e36be844394cc/docs/attraction-audit.md#case-index) contains 88 groups, sometimes pairing two experiments. Of 31 groups that lacked an attraction result, **twelve now have a proved attracting set whose basin includes the archived start**. Eleven of the twelve have positive entropy on that set. One group can contain more than one shape. In the following table the rates are strict lower bounds in nats per update unless stated otherwise.

| Earlier experiment | New conclusion | What the proof uses |
| --- | --- | --- |
| [RAAR between circles, Case 1483](projection-closures.md) | A regular trap, entropy above 0.0158 and every least period from 816 | [Two loops of lengths 5 and 163](product-closures.md#circle-pair) in second-circle coordinates |
| [Tetrahedral sphere, Case 163](projection-closures.md) | Every least period and entropy at least the logarithm of the golden ratio. No dense orbit in the full trap. | Reflecting symmetry, crossings in an invariant plane and off-plane saddles |
| [Product alphabet, Case 489](product-closures.md#the-arches) | Entropy above 0.0603. Thirteen starts enter that trap and twenty reach a separate sink trap. | A regular box and two return paths |
| [Smooth Yogi, Case 2850](optimizer-closures.md#the-folded-ribbons) | Entropy above 0.38, two alternating components. The same cold starts [converge to a fixed point with bias correction](optimizer-closures.md#switching-the-bias-correction). | A robust parameter box, coverings and a convergent tail estimate |
| [Four synchronematic particles](flow-closures.md#four-synchronematic-oscillators) | A proper connected attracting set with a basin of full volume | A repelling region and an estimate of volume in reverse time |
| [Elastomer slider](flow-closures.md#elastomer-slider) | A regular attracting set of positive entropy away from the singular switch | A barrier and five return boxes |
| [Gaussian FastICA, Cases 204 and 351](return-blocks.md) | Entropy above 0.025 and 0.0263 respectively. All [128 additional starts](return-blocks.md#outcomes-of-the-other-starts) classified. | Two chart grids, antipodal lifts and contraction on sequences |
| [Domed veil, Case 516308](product-closures.md#domed-veil) | Entropy above 0.0274 and a fixed sink inside the [same trap](projection-closures.md) | A saddle with two return loops and a separate sink |
| [Posterior circle, Case 29](frontier-projection-return.md) | All 33 starts approach a two-component set with shortest period 50 and entropy above 0.0058188 | A rotating frame and [seven loops](frontier-product-constellation.md) |
| [Smooth Yogi, Case 39](frontier-optimizer-peak.md) | The autonomous portrait starts in the interior of a connected attracting set with entropy above 0.077 | A peak section and [an expanding Cantor set](frontier-optimizer-crescent.md) |
| [Nested scrolls, Case 301027](frontier-projection-scroll.md) | Connected trap, entropy above 0.01767, every least period from 1,031 | An angular return and two paths |
| [Ribbed fans, Case 370279](frontier-projection-scroll.md) | Exactly two components, entropy above 0.0410215 and exactly the even least periods from 8 | A strict separating plane and [eleven loops](frontier-product-constellation.md) |

### When attraction was already known

* [Four twist maps](return-blocks.md) retain their exact counts of four, five, fourteen and twelve components. Each now has infinitely many periodic points per component and a positive entropy bound.
* In [Case 653](projection-closures.md) the folded cubic trap contains every least period from 5083. Its entropy exceeds 0.00261.
* [All three-, four- and five-ring components](annular-interiors.md) contain open disks. A periodic source and a saddle can even have the same least period and the same winding displacement.
* The three [multiring interiors](frontier-product-rings.md) contain expanding sets. Each attracting set has positive entropy independently of the dynamics between the rings.
* The [Adamax crown](frontier-optimizer-crown.md) and [wing basin](frontier-optimizer-wing-basin.md) results classify all 32,768 starts for each model, including the four previously undecided outliers.
* [Smooth knotted cycles and bands](frontier-flow-bands.md) give three further identifications with the pictured motions. A separate [coexistence parameter](frontier-flow-eight.md) gives eight attractors at once.
* [Four additional twists](frontier-twist.md) have positive entropy. A regular three-cycle coexists with the folded sail.

### What finite precision can decide

The 19 groups below are indexed by the **exact** archived starting point. For many of them even a whole binary128 rounding cell is too coarse to assign a unique fate. Distances below refer to real initial states. Each report specifies the norm and the exact binary inputs.

| Initial condition | What can happen in the same cell |
| --- | --- |
| [Six finite-site RAAR maps](frontier-sites.md) | Within 2^−256 of each start, an exceptional set of dimension above two approaches a hyperbolic saddle outside all regular attracting basins. For the center, one derivative grows by more than 2^300 over a certified finite interval. |
| [Two spheres and three torus maps](frontier-torus-starts.md) | In Case 1291273, even a ball of radius 2^−815 contains permanently regular orbits realizing arbitrary itineraries and a set of dimension at least two reaching a singularity. |
| [Four further tori](frontier-residual-tori.md) | Singular arcs and complete families of regular orbits outside every regular attracting basin occur together. All three finite-time singular values are large at two exact starts. |
| [Three product maps](frontier-residual-products.md) | Change just one coordinate by less than 2^−631 in Case 7. The resulting orbits can realize any infinite sequence of two returns. |
| [Five sign-Yogi maps](frontier-discrete-yogi.md) | Every cell contains a Cantor family outside every compact attracting basin. Two of the five saddle sets have two unstable directions. |
| [Four adaptive controllers and two positive Sinkhorn maps](frontier-discrete-yogi.md#growth-and-convergence-in-other-starting-cells) | On certified families of nearby starts, every sufficiently long window has exactly one or two expanding directions respectively. |

The two [optical relays in physical time](frontier-relay.md) give a different obstruction. The positive-F starts converging to the singular switch have Hausdorff dimension exactly four in a space of dimension six. This excludes global attraction by a compact invariant set under the binary rule. It leaves local basins possible.

### Negative and conditional results

The remaining **19 groups** have an open local attraction question. Several admit definitive results about a different, precisely specified object.

| Question | Answer |
| --- | --- |
| Does uniform expansion of a subsystem certify an attractor? | [Twelve expanding subsystems](product-closures.md#expanding-returns) cannot attract. In [all twelve](frontier-projection-gate.md), arbitrarily close singular escapes also exclude membership in **any** regular attracting set. |
| Can the whole pictured sheet be connected and regular? | For [six finite-site maps](projection-closures.md#finite-site-obstructions) there is no nonempty connected compact invariant set in the regular domain. Every archived start avoids ties and exact returns forever. |
| Is the exact step controller attracted to an invariant compact core? | [RK23 and RK45](step-closures.md#why-deterministic-equality-fails) have a strict absorbing block. Allowing both threshold decisions gives an invariant core. Under the deterministic rule **no** compact set invariant with equality attracts all compact subsets of the punctured domain. Local attraction is a different question. |
| Can both positive Sinkhorn matrices sustain two expanding directions? | [Both](step-closures.md#binary-shifts-in-both-positive-matrices) contain hyperbolic binary shifts with a two-dimensional unstable bundle. These subsystems do not attract. In the separate sparse matrix the [278-step phase slip](step-closures.md#the-278-step-phase-slip) has a certified least period. |
| Does boundedness settle the switching problems? | [Sign Yogi](optimizer-closures.md#switching-obstruction) excludes connected attractors at four settings. All five starts avoid ties and repetitions. In the [optical relays](flow-closures.md#coupled-optical-relays) both recorded histories avoid the singular point forever. An attracting six-switch cycle is certified separately. |
| Do two positive growth rates settle hyperchaos? | [Interval bounds](optimizer-closures.md#finite-expansion-after-warmup) certify the signs over 4,096 steps after 10,000 warm-up steps. This leaves the infinite-time rates open. |

## Reproduction

The commands here replay the first set of proofs. For the later results, also run the [eight shape lab suites](reproduction.md#verify-the-shape-lab).

Use Python 3.12 and a C++20 compiler supporting IEEE binary64 with gradual underflow and round-to-nearest. The two grid programs are compiled automatically in temporary directories. Do not enable fast math. The following versions reproduce the interval and sample checks.

```sh
python -m pip install python-flint==0.9.0 mpmath==1.3.0 sympy==1.14.0 numpy==2.3.5 scipy==1.17.0
python tools/attraction_audit.py
python research/closures/check.py
```

The [runner](../research/closures/check.py) runs each verifier in a fresh process, stops at the first failure and keeps the large grids out of the repository. To inspect just the eight annular orbit certificates and the optimizer proofs, run

```sh
python research/closures/check.py --suite rings --suite optimizer
```

Other suites are `returns`, `projection`, `product`, `controllers`, `sinkhorn` and `flows`. Use both `product` and `projection` for the combined claims in Cases 1483 and 516308. The linked reports state earlier trapping proofs used as inputs. The scripts check explicit inequalities and data. Their mathematical consequences use the arguments in each report. The [Lean development](atlas-models.md) concerns the three separately constructed families.
