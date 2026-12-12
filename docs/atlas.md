# Which shapes really attract?

[Turn the models in 3D](https://griboedow.github.io/research/chaos-attractor-lab/#explore) · [Earlier portraits](attraction-audit.md) · [Lean proof](atlas-formal.md) · [Reproduce the search](#reproduction)

A single cube can change the topology of a chaotic attractor while preserving its entropy, its Hausdorff dimension and every periodic point count. In the [one-cube construction](atlas-lace.md#one-cube-is-enough), even trajectories from the same start can stay as close as desired for **all** time. The pairs below let you examine the two possibilities.

This study starts with a class of maps whose geometry can be proved, then searches those maps for unusual shapes. The screens produced **2,143 distinct parameter tuples** after exact deduplication. The first 72 entries in the viewer were selected for contrast. Equal parameters were removed. Different parameters can still give equivalent shapes.

| Family | Trials | Distinct tuples | Selected | What the image shows |
| --- | ---: | ---: | ---: | --- |
| [Solenoids](#solenoids) | 384 | 384 | 24 | An orbit in the full embedded state |
| [Rough tori](#rough-tori) | 192 | 192 | 24 | An orbit on approach to an invariant graph |
| [Fractal sections](#fractal-sections) | 3,000 | 1,567 | 24 | Address samples of one central section of a four-dimensional system |

## How many shapes are different?

All **72 selected maps** are pairwise nonconjugate on their attractors. Even as unlabelled metric spaces, no two of the 72 attractors admit a bi-Lipschitz bijection. Such a bijection could change distances by any bounded factor in either direction. Rigid rotations and rescaling qualify. A projection onto a screen need not.

For all 2,143 parameter tuples, the following are **lower bounds**. Each column counts classes distinguished by the indicated invariants. Equality of those invariants need not imply equivalence.

| Family | Topological conjugacy classes | Bi-Lipschitz classes of the sets |
| --- | ---: | ---: |
| Solenoids | 24 | 24 |
| Rough tori | 24 | 134 |
| Tent maps | 153 | 313 |
| **Total** | **201** | **471** |

**Dynamics.** Conjugacy preserves the number of fixed points of every iterate. The three sequences are respectively $`d^n-1`$, $`L^n+L^{-n}-2`$ and $`k^n`$. Taking nth roots recovers the growth factors. The torus eigenvalue $`L`$ is irrational because $`t^2-4`$ lies strictly between consecutive squares for integer $`t\ge 3`$. If $`d=k`$, the two integer-growth sequences still differ by one. For each tent branch count, separate the contractible sets from the ones with infinite-rank second homology. These tests give the first column.

**Geometry.** Solenoids have Hausdorff dimension 5/3 and their squarefree degrees are topologically distinct by the [circle-map argument](atlas-solenoid.md#why-the-spaces-differ). Tori have Hausdorff dimension at least two by projection, and a rank-one second homology group. The suspensions have Hausdorff dimension greater than two since the connected digit graphs joining six terminals have more than $`m`$ vertices. Their second homology is zero or of infinite rank. Thus the families are disjoint up to bi-Lipschitz equivalence. Within the tori use box dimension. Within either homology class of suspensions use Hausdorff dimension. Both dimensions are bi-Lipschitz invariants. For the suspensions, 951 digit lists have tree contacts and 616 have cycles.

The [separation check](../research/atlas/distinctions.py) uses rational intervals. Reduce the argument of each logarithm to [1,2] by dividing by powers of two. For $`y=(x-1)/(x+1)`$, the first twelve terms of twice the inverse hyperbolic tangent series underestimate $`\log x`$ by at most $`2y^{25}/(25(1-y^2))`$. Bound the square roots by integer squaring. Within each group the resulting intervals for distinct retained signatures are disjoint. The [471 representatives](../records/atlas-geometries.json) are the first tuples for each signature, starting with the 72 named examples.

## What is proved for each case?

In all three families the displayed parameters define a **nonempty compact invariant set** that attracts a neighborhood uniformly. On that set the map is **topologically mixing**, periodic points are dense and entropy is positive. Almost every start in the specified basin has the whole set as its limit set. These are assertions about the limiting mathematical object. Each finite portrait has its own sampling rule.

1. Project to an expanding circle, a hyperbolic torus or a full tent map. Prove that the image of a compact block lies in its interior.
2. Keep the base trajectory fixed. Distances within a fiber are multiplied by at most the contraction bound at each step. Intersect all forward images to obtain the attracting set.
3. Prove that the base dynamics pass to the entire set. A point on a periodic base orbit has a unique periodic lift of the same least period.
4. Identify the geometry separately. The three proofs use inverse limits, Fourier coefficients and digit contacts, respectively.

For every one of the 2,143 parameter sets, [Lean checks the specific map](atlas-models.md) from its exact coefficients through the [common attraction argument](atlas-formal.md), mixing, dense periodic points and strictly positive topological entropy. Exact entropy values, dimension and topology use the separate family proofs. The renderer is tested independently.

## Solenoids

[Proof and 24 certificates](atlas-solenoid.md#selected-cases) · [Coverage of the plotted orbit](atlas-solenoid.md#how-much-of-the-attractor-the-sample-covers)

All have exact Hausdorff dimension 5/3. The prime factors of the winding degree distinguish the **24 selected spaces up to homeomorphism**. Almost every orbit accumulates on the entire attractor, yet its limiting measure gives full mass to a set of zero 5/3-dimensional Hausdorff measure.

[Needle and eye](https://griboedow.github.io/research/chaos-attractor-lab/?case=solenoid-01#explore) · [Woven petals](https://griboedow.github.io/research/chaos-attractor-lab/?case=solenoid-02#explore) · [Split chalice](https://griboedow.github.io/research/chaos-attractor-lab/?case=solenoid-03#explore) · [Rippled saddle](https://griboedow.github.io/research/chaos-attractor-lab/?case=solenoid-04#explore) ·
[Tidal ring](https://griboedow.github.io/research/chaos-attractor-lab/?case=solenoid-05#explore) · [Descending curl](https://griboedow.github.io/research/chaos-attractor-lab/?case=solenoid-06#explore) · [Toothed crown](https://griboedow.github.io/research/chaos-attractor-lab/?case=solenoid-07#explore) · [Double bell](https://griboedow.github.io/research/chaos-attractor-lab/?case=solenoid-08#explore) ·
[Woven loop](https://griboedow.github.io/research/chaos-attractor-lab/?case=solenoid-09#explore) · [Open spiral](https://griboedow.github.io/research/chaos-attractor-lab/?case=solenoid-10#explore) · [Squared vortex](https://griboedow.github.io/research/chaos-attractor-lab/?case=solenoid-11#explore) · [Pleated collar](https://griboedow.github.io/research/chaos-attractor-lab/?case=solenoid-12#explore) ·
[Breaking wave](https://griboedow.github.io/research/chaos-attractor-lab/?case=solenoid-13#explore) · [Crooked horn](https://griboedow.github.io/research/chaos-attractor-lab/?case=solenoid-14#explore) · [Finned wheel](https://griboedow.github.io/research/chaos-attractor-lab/?case=solenoid-15#explore) · [Treble clef](https://griboedow.github.io/research/chaos-attractor-lab/?case=solenoid-16#explore) ·
[Crossed wings](https://griboedow.github.io/research/chaos-attractor-lab/?case=solenoid-17#explore) · [Fluted mask](https://griboedow.github.io/research/chaos-attractor-lab/?case=solenoid-18#explore) · [Folded heart](https://griboedow.github.io/research/chaos-attractor-lab/?case=solenoid-19#explore) · [Fan shell](https://griboedow.github.io/research/chaos-attractor-lab/?case=solenoid-20#explore) ·
[Wave bridge](https://griboedow.github.io/research/chaos-attractor-lab/?case=solenoid-21#explore) · [Twin trumpets](https://griboedow.github.io/research/chaos-attractor-lab/?case=solenoid-22#explore) · [Spiked wreath](https://griboedow.github.io/research/chaos-attractor-lab/?case=solenoid-23#explore) · [Beaded garland](https://griboedow.github.io/research/chaos-attractor-lab/?case=solenoid-24#explore)

## Rough tori

[Map and proof](atlas-graph.md) · [Two maps indistinguishable on any chosen rational grid](atlas-graph.md#the-invisible-ripple)

Each attractor is a topological torus. Its box dimension is strictly between 2 and 3. The trace determines the number of fixed points and the entropy. The table gives exact contraction rates and box dimensions rounded to three decimals for orientation. The proof gives the exact expression.

| Case | Rotate | Trial | Trace | Fixed points | Contraction | Box dimension |
| ---: | --- | ---: | ---: | ---: | ---: | ---: |
| 1 | [Pearl cascade](https://griboedow.github.io/research/chaos-attractor-lab/?case=graph-01#explore) | 7 | 3 | 1 | 13/25 | 2.321 |
| 2 | [Soft keel](https://griboedow.github.io/research/chaos-attractor-lab/?case=graph-02#explore) | 4 | 4 | 2 | 8/25 | 2.135 |
| 3 | [Conch](https://griboedow.github.io/research/chaos-attractor-lab/?case=graph-03#explore) | 6 | 5 | 3 | 39/100 | 2.399 |
| 4 | [Clover valve](https://griboedow.github.io/research/chaos-attractor-lab/?case=graph-04#explore) | 0 | 6 | 4 | 9/25 | 2.420 |
| 5 | [Split gear](https://griboedow.github.io/research/chaos-attractor-lab/?case=graph-05#explore) | 7 | 7 | 5 | 8/25 | 2.408 |
| 6 | [Lone turret](https://griboedow.github.io/research/chaos-attractor-lab/?case=graph-06#explore) | 5 | 8 | 6 | 27/50 | 2.701 |
| 7 | [Scallop](https://griboedow.github.io/research/chaos-attractor-lab/?case=graph-07#explore) | 3 | 9 | 7 | 9/20 | 2.634 |
| 8 | [Sling](https://griboedow.github.io/research/chaos-attractor-lab/?case=graph-08#explore) | 2 | 10 | 8 | 23/50 | 2.661 |
| 9 | [Broken arch](https://griboedow.github.io/research/chaos-attractor-lab/?case=graph-09#explore) | 5 | 11 | 9 | 8/25 | 2.523 |
| 10 | [Three chambers](https://griboedow.github.io/research/chaos-attractor-lab/?case=graph-10#explore) | 3 | 12 | 10 | 37/100 | 2.599 |
| 11 | [Corner fins](https://griboedow.github.io/research/chaos-attractor-lab/?case=graph-11#explore) | 1 | 13 | 11 | 47/100 | 2.705 |
| 12 | [Coiled ram](https://griboedow.github.io/research/chaos-attractor-lab/?case=graph-12#explore) | 2 | 14 | 12 | 8/25 | 2.567 |
| 13 | [Ruffle](https://griboedow.github.io/research/chaos-attractor-lab/?case=graph-13#explore) | 2 | 15 | 13 | 51/100 | 2.751 |
| 14 | [Twisted blossom](https://griboedow.github.io/research/chaos-attractor-lab/?case=graph-14#explore) | 1 | 16 | 14 | 8/25 | 2.588 |
| 15 | [Saddle teeth](https://griboedow.github.io/research/chaos-attractor-lab/?case=graph-15#explore) | 5 | 17 | 15 | 8/25 | 2.597 |
| 16 | [Radial comb](https://griboedow.github.io/research/chaos-attractor-lab/?case=graph-16#explore) | 4 | 18 | 16 | 8/25 | 2.605 |
| 17 | [Thorn bow](https://griboedow.github.io/research/chaos-attractor-lab/?case=graph-17#explore) | 5 | 19 | 17 | 8/25 | 2.613 |
| 18 | [Double cuff](https://griboedow.github.io/research/chaos-attractor-lab/?case=graph-18#explore) | 1 | 20 | 18 | 7/20 | 2.649 |
| 19 | [Square window](https://griboedow.github.io/research/chaos-attractor-lab/?case=graph-19#explore) | 1 | 21 | 19 | 8/25 | 2.625 |
| 20 | [Bell skirt](https://griboedow.github.io/research/chaos-attractor-lab/?case=graph-20#explore) | 4 | 22 | 20 | 29/50 | 2.824 |
| 21 | [Spool](https://griboedow.github.io/research/chaos-attractor-lab/?case=graph-21#explore) | 3 | 23 | 21 | 11/25 | 2.738 |
| 22 | [Rolled lip](https://griboedow.github.io/research/chaos-attractor-lab/?case=graph-22#explore) | 1 | 24 | 22 | 11/20 | 2.812 |
| 23 | [Spurred crescent](https://griboedow.github.io/research/chaos-attractor-lab/?case=graph-23#explore) | 0 | 25 | 23 | 11/20 | 2.814 |
| 24 | [Swallowtail](https://griboedow.github.io/research/chaos-attractor-lab/?case=graph-24#explore) | 6 | 26 | 24 | 51/100 | 2.793 |

## Fractal sections

[Proof and paired cases](atlas-lace.md#selected-cases) · [A family of arbitrarily close pairs](atlas-lace.md#one-cube-is-enough)

Every odd-numbered selection has a contractible attractor. Its even-numbered partner has infinitely many independent two-dimensional homology classes. The displayed three-dimensional section alone has no claim of attraction under the four-dimensional update. The two partners have the same number of branches and the same mesh.

[Split frame](https://griboedow.github.io/research/chaos-attractor-lab/?case=lace-01#explore) · [Box kite](https://griboedow.github.io/research/chaos-attractor-lab/?case=lace-02#explore) · [Broken crown](https://griboedow.github.io/research/chaos-attractor-lab/?case=lace-03#explore) · [Ice crystal](https://griboedow.github.io/research/chaos-attractor-lab/?case=lace-04#explore) ·
[Hinged window](https://griboedow.github.io/research/chaos-attractor-lab/?case=lace-05#explore) · [Rising steps](https://griboedow.github.io/research/chaos-attractor-lab/?case=lace-06#explore) · [Coral shelf](https://griboedow.github.io/research/chaos-attractor-lab/?case=lace-07#explore) · [Embroidered ring](https://griboedow.github.io/research/chaos-attractor-lab/?case=lace-08#explore) ·
[Forked lightning](https://griboedow.github.io/research/chaos-attractor-lab/?case=lace-09#explore) · [Trident](https://griboedow.github.io/research/chaos-attractor-lab/?case=lace-10#explore) · [Six hooks](https://griboedow.github.io/research/chaos-attractor-lab/?case=lace-11#explore) · [Crossed pennants](https://griboedow.github.io/research/chaos-attractor-lab/?case=lace-12#explore) ·
[Tuning forks](https://griboedow.github.io/research/chaos-attractor-lab/?case=lace-13#explore) · [Stacked bows](https://griboedow.github.io/research/chaos-attractor-lab/?case=lace-14#explore) · [Double gate](https://griboedow.github.io/research/chaos-attractor-lab/?case=lace-15#explore) · [Staircase](https://griboedow.github.io/research/chaos-attractor-lab/?case=lace-16#explore) ·
[Open lantern](https://griboedow.github.io/research/chaos-attractor-lab/?case=lace-17#explore) · [Bat wings](https://griboedow.github.io/research/chaos-attractor-lab/?case=lace-18#explore) · [Side door](https://griboedow.github.io/research/chaos-attractor-lab/?case=lace-19#explore) · [Double triangle](https://griboedow.github.io/research/chaos-attractor-lab/?case=lace-20#explore) ·
[Three vanes](https://griboedow.github.io/research/chaos-attractor-lab/?case=lace-21#explore) · [Six elbows](https://griboedow.github.io/research/chaos-attractor-lab/?case=lace-22#explore) · [Torn envelope](https://griboedow.github.io/research/chaos-attractor-lab/?case=lace-23#explore) · [Braided trident](https://griboedow.github.io/research/chaos-attractor-lab/?case=lace-24#explore)

## Reproduction

Run from the root of a fresh checkout with Python 3.12. The first command rebuilds the exact parameters in memory, checks the registry byte for byte and verifies each case. The other commands check finite sample coverage. All use the standard library.

```sh
python research/atlas/check.py
python research/atlas/solenoid.py --nets
python research/atlas/graph.py --nets
python research/atlas/lace.py --search
```

[Selected parameters](../records/atlas.json) · [Remaining parameters](../records/atlas-trials) · [Search and validation](../research/atlas/check.py) · [Formal reproduction](atlas-formal.md#reproduction)

For each selected case the identifier ends with the number in its family. An additional trial uses the family, degree / trace / mesh, and zero-based trial number. Each triple of hexadecimal digits in a compressed mesh record gives the three subcube indices in order. All arithmetic tests use the exact coefficients before plotting. The code rejects missing trials, duplicates in the published IDs and altered bounds. To regenerate the registries deliberately use `check.py --write`.

The [reference states](../records/atlas-reference.json) are a small independent check on the browser implementation. To reproduce them, run `python research/atlas/check.py --samples` with NumPy. The site compares coordinates at retained indices 0, 1, 100 and 4095 for all 72 selections to within 10⁻¹⁰. This checks implementation agreement, independently of the exact mathematical certificates.

The [portrait input script](../research/atlas/figures.py) requires the [rendering environment](../requirements-render.txt). In a disposable checkout, run `python research/atlas/figures.py solenoid graph lace`. The three static comparisons use 400,000 samples per panel with equal spatial units. The slow rotation uses its own 5,000-state runs. The viewer draws 120,000 iterates per solenoid and torus, or 190,000 address samples per section. The lower-resolution preview buttons are for navigation. Only the main views have the cited sampling guarantees.

## Earlier examples

The [earlier studies](closures.md) now include proofs at the original empirical FastICA data and in the four multicomponent twist maps. The [FastICA proof](atlas-fastica.md) uses three branches of an invariant circle to obtain an entropy bound even where the earlier tube fails. The [case audit](attraction-audit.md) separates proofs about the pictured objects from trapping results for larger sets and from numerical evidence. For example, [delayed recruitment](attraction-extensions.md#recruitment) has a rigorous entropy bound at one of the original parameter sets. Identifying the statistical support of a particular orbit is a further question.
