# Knotting can first appear at the third return

[Lab](../README.md) · [The six Fourier cases](#the-six-fourier-cases) · [Other packets](#other-packets) · [Arithmetic verifier](../research/frontier/flow_framing.py) · [Eight-dimensional realization](frontier-flow-knots.md)

**All 219 Fourier-braid solenoids are excluded as attractors of global homeomorphisms of three-space in their given embeddings.** The [first-core test](../research/shape_search_20261121/braids/README.md#an-ambient-obstruction-for-213-examples) had settled 213. The six remaining first cores really are unknots. The twists of their disk frames force a nontrivial knot one level later.

The same test applies to the atlas and to two archived constructions with three linked components. One atlas trial passes through two unknots before reaching the torus knot $`T(2,9)`$, up to reflection.

| Packet | First knot at level 1 | Level 2 | Level 3 | Component records |
|---|---:|---:|---:|---:|
| [Fourier braids](../results/shape_search_20261121/braids/certificates.json) | 213 | 6 | 0 | 219 |
| [Atlas](../records/atlas.json) and [alternatives](../records/atlas-trials/solenoid.json) | 367 | 16 | 1 | 384 |
| [Brunnian triples](../results/shape_search_20261121/extension/brunnian/README.md) | 0 | 240 | 0 | 240 |
| [Cubic expanding returns](../results/shape_search_20261121/frontiers/cubic/README.md#chaotic-return-on-the-same-emergent-sheets) | 0 | 54 | 0 | 54 |
| **Total** | **580** | **316** | **1** | **897** |

The count is by component record. No claim of 897 distinct knot types, embeddings or intrinsic dynamical systems follows. Each compact solenoid remains an attractor for its specified local map. The obstruction concerns the **same embedded compact set** even if one is free to change the dynamics on it. It permits global noninvertible maps, different embeddings, auxiliary coordinates and sections of higher-dimensional flows.

## Why one knotted stage suffices

Let $`T`$ be a solid torus, $`F:T\to\mathrm{int}\,T`$ a smooth embedding of longitudinal degree $`d\ge2`$, and $`T_n=F^n(T)`$. The index of the first image is one. The argument also applies to the twice continuously differentiable tubes of the Brunnian packet. The nested tori give a neighborhood basis of $`K=\bigcap_n T_n`$. Nonzero winding makes this a nontrivial toroidal set. In particular its first integral Čech cohomology is the direct limit of copies of $`\mathbb Z`$ under multiplication by $`d`$, hence $`\mathbb Z[1/d]`$.

Use [Barge and Sánchez-Gabites, Lemma 14 and Theorems 13 and 23](https://arxiv.org/pdf/1806.11151). The genus of a solid torus is that of its core knot. The satellite inequality gives

```math
g(T_{n+1})\ge d\,g(T_n).
```

A positive genus anywhere therefore forces infinite genus of the limiting toroidal set, whereas a global homeomorphism attractor must have finite genus. In applying the neighborhood-basis theorem the smooth tori admit arbitrarily close polyhedral replacements by small isotopies in disjoint boundary collars. This preserves knot genus and nesting. Only the first knotted stage is needed.

For a finite disjoint union of such components the same obstruction applies. If a global homeomorphism attracted a neighborhood of the union, an iterate would preserve each connected component separately. The iterate would attract a neighborhood of each component as well. Indeed compact neighborhood attraction implies stability by uniform attraction for late times and continuity for the finitely many early times. Choose disjoint small neighborhoods of the components so that a point in one cannot jump to any of the others in one step by continuity. Points sufficiently close to the union remain in these neighborhoods, hence stay near their own component and are attracted to it.

## Local winding and framing

Use tube coordinates $`(\theta,z)`$, $`|z|\le1`$, on an unknotted outer torus. Choose the ambient orientation convention in which a positive turn of the complex meridian links the positively oriented core by $`+1`$. Use a zero-linking longitude. Reversing the orientation convention changes signs of linking numbers together and has no effect on knot detection.

The needed model, up to isotopy through tube embeddings, is

```math
(\theta,z)\longmapsto
\left(d\theta,\ b e^{\mathrm i m\theta}+
 r e^{\mathrm i j\theta} z\right),
\quad b,r>0,\quad\gcd(m,d)=1 .
```

Here $`r`$ may first be shrunk to any sufficiently small positive radius. This never introduces a collision, since it shrinks each image disk about its own center. The integer $`m`$ controls the first core, and $`j`$ controls the rotation of the image of a fixed transverse disk vector. In this model the first core is the torus knot of slope $`(d,m)`$. When $`|m|>1`$ this is nontrivial. For instance its [complement group](frontier-flow-knots.md#the-link-survives-the-infinite-intersection) has a nonabelian quotient. When $`|m|=1`$ it is an unknot, by exchanging the two solid tori in the standard genus-one splitting of the three-sphere and moving a degree-one graph to the core.

Let $`\ell`$ be the linking number of the first core with its image push-off obtained by keeping $`z`$ a fixed small positive constant in the source. It is

```math
\ell=dm+(j-m)=(d-1)m+j.
```

To see the sign, first push along the **radial** vector $`e^{\mathrm i m\theta}`$ in the target meridian disk. The two parallel curves have linking number $`dm`$. Push one onto a slightly smaller concentric torus. Within it the curve is homologous to $`d`$ times the central circle, and the other curve links that central circle $`m`$ times. The actual push-off rotates $`j-m`$ extra turns relative to this radial vector. Each turn adds one in the chosen convention. The increasing longitudinal coordinate ensures that the meridian disk has the same local orientation along the whole braid.

There is also a direct count. Follow the $`d`$ strands of the core and the $`d`$ strands of the push-off at equal longitude. The winding of the product of their pairwise complex differences equals the linking number. Indeed a generic transverse projection counts one signed exchange whenever a difference crosses the imaginary axis. Its two rays together count twice the winding, as in the signed crossing formula for linking. The product closes after each longitude revolution even if individual strand labels permute. Over $`d`$ revolutions each of the $`d`$ diagonal differences winds $`j`$ times. Each of the $`d(d-1)`$ other differences winds $`m`$ times because a sufficiently small push-off can be discarded for that pair. Division by $`d`$ gives the same formula.

## What the next core sees

Let $`L_n`$ be the linking of the core of $`T_n`$ with its longitude given by the $`F^n`$ tube coordinates. We start with $`L_0=0`$. Then

```math
L_{n+1}=d^2 L_n+\ell,\qquad
q_{n+1}=m+d L_n .
```

As long as the level-$`n`$ companion is unknotted, the next core is the ordinary torus knot $`T(d,q_{n+1})`$. Indeed the transported longitude is a zero-linking longitude plus $`L_n`$ meridians. The new core follows that longitude $`d`$ times and makes $`m`$ additional meridian turns. Equivalently straighten the companion tube by an ambient homeomorphism in the three-sphere. The embedded slope on its concentric subtorus has exactly the displayed coordinates.

For the first recurrence, an orientation-preserving tube embedding with longitude linking $`L_n`$ changes the linking of two internal curves of windings $`u,v`$ by $`uvL_n`$. The difference between the new and old linking numbers depends only on the two classes in first homology. When one curve is replaced by a homologous curve in the tube, a bounding two-chain for their difference has the same intersection number with the other curve before and after embedding. Thus the linking change is bilinear, and evaluating on a pair of initially parallel longitudes gives $`L_n`$. Apply this to the two curves of winding $`d`$ defining $`\ell`$.

For $`|m|=1`$ and $`\ell\ne0`$, the second core is nontrivial except when $`d=2,\ \ell=-m`$. In that case $`q_2=-m`$ is still unknotted. Now $`L_2=-5m`$ and $`q_3=-9m`$, which suffices. This exceptional branch is present in the archive.

For contrast within this family, $`|m|=1,\ \ell=0`$ allows an ambient homeomorphism realizing the very same local embedding. Both outer and image tori are unknotted, and the boundary identification respects their zero-linking longitudes. These are precisely the meridians of the complementary solid tori in the three-sphere. The boundary homeomorphism therefore extends across the complement. One may cut along corresponding meridian disks, extending across the disks and then across the resulting balls by coning. An adjustment supported inside the complement makes the extension fix infinity. This gives a homeomorphism of three-space with the same trapping dynamics.

## The six Fourier cases

The [archived core polynomials](../results/shape_search_20261121/braids/core-knots.json) are nonconstant for 213 cases. The other six have a dominant harmonic of frequency $`m=\pm1`$. For these write the numerator of the complex center as $`(a+\mathrm i b)e^{\mathrm i m\theta}+E(\theta)`$. If $`D`$ is the sum of absolute real and imaginary coefficients of the remaining terms, the [verifier](../research/frontier/flow_framing.py) checks

```math
D < \frac{2\max(|a|,|b|)}{d}
\le |a+\mathrm i b|\,\sin(\pi/d).
```

At equal output angle any two input angles differ by a nonzero multiple of $`2\pi/d`$. The inequality gives a uniform positive separation of centers throughout linear deletion of $`E`$. First shrink the image disks enough to use this margin. Since both endpoint center curves lie in the open unit disk, the whole linear interpolation does as well. The single harmonic amplitude is below one after division by the recorded scale. Constant phase offsets can be removed continuously. The angular ripple is an increasing degree-one reparametrization after multiplication by $`d`$ and can be straightened without changing which angles have equal images. The remaining disk frame winds exactly the recorded number $`j`$ of times. Thus the same framed calculation applies.

| Case | $`d`$ | $`m`$ | $`j`$ | $`\ell`$ | $`q_2`$ |
|---:|---:|---:|---:|---:|---:|
| 91381 | 2 | 1 | 0 | 1 | 3 |
| 85198 | 3 | −1 | 1 | −1 | −4 |
| 85944 | 4 | 1 | 0 | 3 | 13 |
| 24823 | 5 | 1 | −2 | 2 | 11 |
| 135884 | 6 | −1 | 0 | −5 | −31 |
| 19922 | 7 | −1 | −1 | −7 | −50 |

These signed slopes refer to the displayed model-coordinate convention. Every second core in the table has positive genus regardless of reflection.

## Other packets

### Atlas solenoids

In the [atlas formula](atlas-solenoid.md#map-and-coordinates) the angle-dependent translation of the polygon is common to all branches. Its removal preserves separation and the wall bound. The common rotation term periodic in the output angle also has zero winding and can be reduced to zero. The radial profile has a positive lower bound and can be decreased to its minimum. Shrink the positive disk radii first if needed. The previously certified wall and gap inequalities make the homotopies through embeddings possible. The resulting $`d,m,j`$ are precisely the stored degree, first-center frequency and fiber twist.

Among all 384 parameter records, only `solenoid-2-14` has $`(d,m,j)=(2,1,-2)`$. This gives $`\ell=-1`$, $`q_2=-1`$, $`q_3=-9`$. The first two unknots would not have detected the obstruction. The 24 selected atlas solenoids all have $`m>1`$.

### Three-component packets

Each individual tube of the [80 braid triples](../results/shape_search_20261121/extension/brunnian/designs.json) is a graph over the original longitude with an untranslated disk frame relative to the meridian axes. Shrinking its transverse center function to zero while considering that component alone preserves the graph and its zero framing. The return has $`m=1,\ j=0`$, with $`d=2,3,5`$. Its three second cores have slopes $`(2,3),(3,7),(5,21)`$.

For the [18 cubic maps](../results/shape_search_20261121/frontiers/cubic/certificates.json) the natural tube coordinate is a **polynomial residual**. Let $`z_i(\theta)`$ be one of the three separately closing root graphs. The derivative of the inverse residual coordinate at the core is multiplication by

```math
\frac{1}{p_\theta'(z_i)}=
\prod_{j\ne i}\frac{1}{z_i-z_j}.
```

Each difference on the right has winding zero because the pairwise linking numbers of the root graphs vanish. The verifier recounts the signed pair crossings from the certified slit sequence. Thus an infinitesimal residual push-off has zero framing. The same holds for finite nonzero constant residuals inside the tube by continuously shrinking them toward zero. The local rule is again $`m=1,\ j=0`$ with $`d=2`$. Every second core is a trefoil up to reflection. This concerns the discrete expanding update on cubic sheets. It does not apply to the separately proved periodic attractors of the driven gradient equation.

## Reproduction

Run from the repository root with Python 3.12. This additional check uses only the standard library.

```sh
python research/frontier/flow_framing.py
```

The program reads the saved coefficients, exact knot data, trapping bounds and slit decisions. It checks the integer framing recurrences, the six harmonic dominance margins, the pairwise cubic crossings, all component counts and two zero-framing controls. The original polynomial and interval certificates remain inputs. See the [Fourier](../research/shape_search_20261121/braids/README.md#scope-and-reproduction), [atlas](atlas-solenoid.md#reproduction), [Brunnian](../results/shape_search_20261121/extension/brunnian/README.md#reproduction) and [cubic](../results/shape_search_20261121/frontiers/cubic/README.md#reproduction) protocols for rebuilding those inputs.
