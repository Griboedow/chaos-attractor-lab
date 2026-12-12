# Twenty-four solenoids of dimension 5/3

[Lab](../README.md) · [Selected cases](#selected-cases) · [Exact verifier and sampler](../research/atlas/solenoid.py) · [Reproduction](#reproduction)

A disk across the tube meets the attractor in a Cantor set. Each turn replaces the disk by a rotating polygon of smaller disks. Their radii vary along the tube. Raise each radius to the power 2/3 and add the results. Keeping **that sum equal to one** fixes the Hausdorff dimension even as the number of disks changes.

**Result.** Each selected map has a connected, topologically mixing attractor with dense periodic points. The 24 attractors are pairwise non-homeomorphic. All have Hausdorff dimension exactly 5/3 and positive finite Hausdorff measure in that dimension. For almost every point of the tube, its orbit accumulates on the entire attractor. Yet the limiting visit frequencies concentrate on a set of zero 5/3-dimensional measure.

These are explicit constructions on a solid torus in three-space. The proof concerns the full limiting set. It makes no claim about extension to an ambient diffeomorphism of three-space.

## Map and coordinates

Use $`T=(\mathbb R/2\pi\mathbb Z)\times\{z\in\mathbb C:|z|\le 1\}`$. The phase $`x`$ is in radians. All parameters are integers, with scale factors as displayed. The exponent $`p/q`$ is always $`3/2`$.

```math
\begin{aligned}
y &= dx \pmod{2\pi}, \\
g(x)&=\frac{1+(b/100)\cos x}{d}, \quad
r(x)=g(x)^{3/2},\\
A(y)&=\frac{a+u((1+\cos(hy))/2)^\ell}{100}, \\
B(x)&=mx+\frac{v\sin(hy)+f}{10}.
\end{aligned}
```

```math
F(x,z)=\left(y,\ A(y)e^{iB(x)}+\frac{c}{100}e^{iky}+r(x)e^{ijx}z\right).
```

The displayed point at a state $`(x,z)`$ has cylindrical coordinates $`(1.05+\mathrm{Re}\,z,x,\mathrm{Im}\,z)`$. This embedding preserves the full state. The cylindrical radius is at least 0.05, so the embedding and its inverse are Lipschitz with the circular distance in phase.

## Trapping and separation

Require $`d\ge 2`$, $`\gcd(m,d)=1`$, $`0\lt b\lt 100`$, $`a,u,c\ge 0`$ and $`\ell\ge 1`$. For a rational $`\rho\gt 0`$ define

```math
\begin{aligned}
s_d &= 3/d-(3/d)^3/6,\\
W &= 1-(a+u+c)/100-\rho,\\
G &= 2\left(a s_d/100-\rho\right).
\end{aligned}
```

**Certificate.** Check $`\rho^2\gt ((100+b)/(100d))^3`$, $`W\gt 0`$ and $`G\gt 0`$. These rational inequalities suffice for every conclusion below.

Indeed $`0\lt r(x)\lt\rho\lt 1`$. Every image disk clears the unit circle by at least $`W`$. For fixed $`y`$, the $`d`$ preimages of the angle have centers on the same regular polygon of radius $`A(y)`$. Coprimality makes the vertices distinct. Since $`3/d\lt\pi/d\le\pi/2`$ and $`\sin t\ge t-t^3/6`$ on this interval, adjacent centers are at least $`2a s_d/100`$ apart. Thus $`G`$ bounds the distance between any two sibling disks from below. Each disk map is injective, so $`F`$ embeds $`T`$ into its interior.

The nested connected compact tori $`T_n=F^n(T)`$ have nonempty connected intersection $`K`$. Injectivity gives $`F(K)=K`$ by taking the unique predecessor in every $`T_n`$. Each angle occurs in $`K`$ by compactness, since it occurs in every $`T_n`$. Starting anywhere in the tube, compare with a point of $`K`$ at the same angle. The distance at step $`n`$ is at most $`2\rho^n`$, also in the displayed Euclidean coordinates. This proves uniform attraction from a neighborhood of $`K`$.

## Dynamics on the whole attractor

A point of $`K`$ determines its unique past angles $`(x_0,x_{-1},\ldots)`$ with $`d x_{-j-1}=x_{-j}`$ modulo $`2\pi`$. Conversely, any such history specifies nested disks of diameters at most $`2\rho^n`$. They determine exactly one point. Reading finite pasts is continuous because each $`F^n`$ is a compact embedding. This identifies $`K`$ homeomorphically with the inverse limit of multiplication by $`d`$ on the circle. Forward iteration prepends $`dx_0`$.

A two-sided sequence of digits from $`0,\ldots,d-1`$ gives angle $`x_j/(2\pi)`$ by reading its digits from index $`j`$ onwards as a base-$`d`$ fraction, modulo one. This defines a continuous surjection from the full shift. To see surjectivity, choose the forward digits of $`x_0`$ and prepend the branches specified by the history, using representatives in $`[0,1)`$. Ambiguous expansions cause no problem for a factor map.

Any two finite digit patterns can be placed at every sufficiently large separation, and periodic words realize every finite pattern. Applying the factor map proves mixing and density of periodic points. The full shift has entropy $`\log d`$ by counting words, giving an upper bound. Projection onto the current angle gives the matching lower bound. Indeed the $`d^n`$ equally spaced angles at multiples of $`2\pi/d^n`$ are separated by at least $`2\pi/d`$ at some iterate before $`n`$ for each pair, by cancelling powers of $`d`$ in their difference. Every angle fixed by the $`n`$th base iterate has a unique repeating history of period dividing $`n`$. Hence

```math
h_{\mathrm{top}}(F|_K)=\log d,\qquad
\#\mathrm{Fix}(F^n|_K)=d^n-1.
```

## Why the spaces differ

One can distinguish the compact sets without referring to their dynamics. The group of homotopy classes of continuous circle-valued maps on $`K`$, under pointwise multiplication, is

```math
[K,S^1]\ \cong\ \mathbb Z[1/d]=\{m/d^n:m\in\mathbb Z,\ n\ge 0\}.
```

Here is a direct argument. A map on $`K`$ extends to a neighborhood by extending its two real components by the Tietze extension theorem and normalizing where the resulting vector is nonzero. Some $`T_n`$ lies in that neighborhood by nested compactness. A homotopy likewise extends to some $`T_N\times[0,1]`$. If the endpoint maps are already defined on $`T_n`$, prescribe them on $`T_n\times\{0,1\}`$ before extending, to preserve both endpoints.

Each $`T_n`$ retracts onto its core by its parameterization $`F^n`$. Classes there are integers by circle degree. Restriction to $`T_{n+1}`$ multiplies the degree by $`d`$, exactly the angular winding of $`F`$. Thus a class of degree $`m`$ at stage $`n`$ represents $`m/d^n`$. The extension argument gives all classes and identifies two precisely when their degrees agree at a later stage.

Multiplication by a prime is surjective in this group precisely when the prime divides $`d`$. The 24 selected degrees are distinct and squarefree, so no two groups are isomorphic. No two of these attractors are homeomorphic.

**An infinite continuation.** Take any prime $`d\ge 5`$, $`b=20`$, $`a=50`$, $`m=h=\ell=1`$, all other shape coefficients zero, and $`\rho=1/d`$. The radius test reduces to $`(6/5)^3\lt d`$. Also $`d s_d=3-9/(2d^2)\gt 2`$ and $`W=1/2-1/d\gt 0`$. This gives infinitely many homeomorphism types with the same dimension.

## Why the dimension stays fixed

Write $`s=2/3`$. At each present angle the possible previous angles satisfy

```math
\sum_{dx=y}r(x)^s=\sum_{dx=y}g(x)=1,
```

since the $`d`$th roots of a unit complex number sum to zero. Starting at a fixed present angle, choose predecessors successively with these probabilities. The disk of a word of $`n`$ previous choices has radius $`R_n=\prod_{j=1}^n r(x_{-j})`$ and conditional mass $`R_n^s`$. Let $`\nu`$ be this measure averaged over uniform present angle.

**A transverse ball.** For $`0\lt t\lt 1`$, stop each history at the first disk of radius at most $`t`$. Its radius exceeds $`r_{\min}t`$, where $`r_{\min}=((100-b)/(100d))^{3/2}\gt 0`$. Distinct stopped disks separate by at least $`Gt`$ because their last common ancestor has radius greater than $`t`$. Only a bounded number meet any ball of radius $`t`$, by planar packing. Their individual masses are at most $`t^s`$. At a point of the fiber, the disk stopped at $`t/2`$ containing it lies inside the ball and has mass at least $`(r_{\min}t/2)^s`$. These estimates are uniform in the angle.

**Passing to three dimensions.** For nearby present angles a distance $`\delta`$ apart, match histories by moving the $`j`$th past angle by the signed displacement divided by $`d^j`$. The fiber update on the unit disk has a uniform Lipschitz constant $`L`$ in its input phase, by smoothness and compactness. Matched limit coordinates differ by at most

```math
L\delta\sum_{j=1}^{\infty}\rho^{j-1}d^{-j}
=\frac{L\delta}{d-\rho}.
```

In the product max metric, a radius-$`t`$ ball thus has mass at most a constant times $`t^{1+s}`$ by integrating over an angular interval of length $`2t`$. For the reverse bound use a sufficiently small fixed multiple of this angular interval. The matched points then lie within fiber distance $`t/2`$ of the center, leaving room for transverse balls of radius $`t/2`$. Thus $`\nu`$ is Ahlfors regular of dimension $`1+s`$ in either metric. The upper mass bound gives a positive lower bound for Hausdorff measure by summing over any cover. The lower mass bound gives finiteness by packing disjoint small balls and covering with their doubles. The same covering argument inside open sets, followed by outer regularity, gives $`\mathcal H^{5/3}|_K\ll\nu`$. Hence

```math
\dim_{\mathrm H}K=\frac53,\qquad
0\lt \mathcal H^{5/3}(K)\lt\infty.
```

## What a typical orbit sees

Give all digits in the two-sided shift independent uniform probabilities. The image measure $`\mu`$ has full support and uniform present angle. Conditional on it, each word of $`n`$ past digits has probability $`d^{-n}`$. By ergodicity of the Bernoulli shift and the pointwise ergodic theorem, almost every history has empirical measure converging to $`\mu`$ (apply the theorem to a countable dense set of continuous test functions). For almost every present angle there is such a history. Every point in its disk has the same limit by fiber contraction. This proves physicality for volume in the tube and, by full support and attraction, shows that almost every orbit has omega-limit set $`K`$.

Using the backward shift and strict Jensen inequality for the nonconstant positive function $`g`$ gives, for $`\mu`$-almost every history,

```math
\lim_{n\to\infty}\frac{\log R_n^s}{n}
=\frac{1}{2\pi}\int_0^{2\pi}\log g(x)\,dx
\lt -\log d.
```

Choose $`\epsilon\gt 0`$ smaller than this strict gap. Eventually these histories satisfy $`R_n^s\le d^{-n} e^{-n\epsilon}`$. For $`\nu`$ the probability of this inequality is at most $`e^{-n\epsilon}`$, by summing over at most $`d^n`$ words at each present angle. The series converges. Thus the histories satisfying the inequality eventually have zero $`\nu`$-measure and zero $`\mathcal H^{5/3}`$-measure, but full $`\mu`$-measure. This proves the claimed singularity.

## Selected cases

A trial is the zero-based design index passed to `candidate(d, trial)`. Each row gives the rational upper bound on the fiber contraction, lower bound on wall clearance and lower bound on sibling separation. The proof applies to each row independently. For instance, Treble clef retains a positive separation even where its projected strands seem to merge.

| ID | Name | Degree | Trial | Radius bound | Wall | Gap |
| --- | --- | ---: | ---: | ---: | ---: | ---: |
| solenoid-01 | Needle and eye | 2 | 10 | 3/8 | 1/200 | 3/40 |
| solenoid-02 | Woven petals | 3 | 8 | 1281/5000 | 19/5000 | 1657/7500 |
| solenoid-03 | Split chalice | 5 | 11 | 43/400 | 1/400 | 14929/25000 |
| solenoid-04 | Rippled saddle | 6 | 14 | 807/10000 | 93/10000 | 797/20000 |
| solenoid-05 | Tidal ring | 7 | 13 | 857/10000 | 43/10000 | 119299/1715000 |
| solenoid-06 | Descending curl | 10 | 10 | 127/2000 | 13/2000 | 83/4000 |
| solenoid-07 | Toothed crown | 11 | 3 | 181/2500 | 19/2500 | 103607/831875 |
| solenoid-08 | Double bell | 13 | 11 | 369/10000 | 31/10000 | 747057/10985000 |
| solenoid-09 | Woven loop | 14 | 6 | 261/10000 | 39/10000 | 79533/6860000 |
| solenoid-10 | Open spiral | 15 | 2 | 61/2500 | 7/1250 | 362/9375 |
| solenoid-11 | Squared vortex | 17 | 9 | 1/40 | 1/200 | 5413/24565 |
| solenoid-12 | Pleated collar | 19 | 11 | 33/2500 | 17/2500 | 453039/4286875 |
| solenoid-13 | Breaking wave | 21 | 14 | 189/10000 | 11/10000 | 8423/1715000 |
| solenoid-14 | Crooked horn | 22 | 5 | 9/500 | 1/500 | 121293/2662000 |
| solenoid-15 | Finned wheel | 23 | 2 | 101/10000 | 99/10000 | 2569133/60835000 |
| solenoid-16 | Treble clef | 26 | 11 | 69/5000 | 31/5000 | 339/10985000 |
| solenoid-17 | Crossed wings | 29 | 6 | 119/10000 | 81/10000 | 119909/121945000 |
| solenoid-18 | Fluted mask | 30 | 7 | 149/10000 | 51/10000 | 9307/150000 |
| solenoid-19 | Folded heart | 31 | 2 | 17/2000 | 3/2000 | 472243/29791000 |
| solenoid-20 | Fan shell | 33 | 12 | 23/2000 | 17/2000 | 596911/3993000 |
| solenoid-21 | Wave bridge | 34 | 15 | 89/10000 | 11/10000 | 155897/98260000 |
| solenoid-22 | Twin trumpets | 35 | 0 | 11/1250 | 3/2500 | 1951/306250 |
| solenoid-23 | Spiked wreath | 37 | 6 | 29/5000 | 21/5000 | 709672/31658125 |
| solenoid-24 | Beaded garland | 38 | 4 | 77/10000 | 23/10000 | 25589/68590000 |

## How much of the attractor the sample covers

The sampler's rational angle is periodic. A separate finite calculation bounds how well its first $`N`$ retained states approximate the **entire** attractor. The table gives upper bounds on the Hausdorff distance in the displayed three-dimensional coordinates for the exact mathematical iterates. These bounds precede floating-point evaluation, projection, density binning and any browser subsampling. Visit frequencies require a separate argument.

| ID | 120,000 states | 400,000 states |
| --- | ---: | ---: |
| solenoid-01 | 0.047 | 0.027 |
| solenoid-02 | 0.075 | 0.048 |
| solenoid-03 | 0.065 | 0.033 |
| solenoid-04 | 0.125 | 0.057 |
| solenoid-05 | 0.093 | 0.039 |
| solenoid-06 | 0.104 | 0.042 |
| solenoid-07 | 0.152 | 0.052 |
| solenoid-08 | 0.127 | 0.092 |
| solenoid-09 | 0.072 | 0.059 |
| solenoid-10 | 0.067 | 0.055 |
| solenoid-11 | 0.057 | 0.053 |
| solenoid-12 | 0.142 | 0.058 |
| solenoid-13 | 0.073 | 0.047 |
| solenoid-14 | 0.053 | 0.041 |
| solenoid-15 | 0.075 | 0.032 |
| solenoid-16 | 0.073 | 0.043 |
| solenoid-17 | 0.094 | 0.051 |
| solenoid-18 | 0.126 | 0.069 |
| solenoid-19 | 0.074 | 0.037 |
| solenoid-20 | 0.047 | 0.030 |
| solenoid-21 | 0.113 | 0.052 |
| solenoid-22 | 0.095 | 0.048 |
| solenoid-23 | 0.066 | 0.033 |
| solenoid-24 | 0.171 | 0.065 |

**Proof.** Write $`P=1000000007`$. The retained block runs from step 65 through step $`N+64`$. Sort the integer phase numerators at steps 64 through $`N`$ and include the circular gap back to the first. If the largest gap is $`J`$, every angle is within $`\pi J/P\lt\delta=22J/(7P)`$ of a sampled angle in this index range.

Choose any point of $`K`$ and consider its predecessor $`w`$ steps back, for $`1\le w\le64`$. Match that past angle to one of the sorted angles. Its corresponding state lies in the unit disk, so the initial fiber error is at most 2. After $`w`$ steps the comparison state belongs to the retained block. The following recurrence bounds the phase and fiber errors through these steps.

```math
D_0=\delta,\quad E_0=2,\qquad
D_{i+1}=dD_i,\quad E_{i+1}=\rho E_i+LD_i.
```

Here $`L`$ bounds the phase derivative of the fiber update at fixed $`z`$ in the unit disk. With $`H=d|h|`$, use

```math
\begin{aligned}
M^2 &\ge \frac{\ell}{2}
\left(\frac{2\ell-1}{2\ell}\right)^{2\ell-1},\qquad M\gt 0,\\
L &= \frac{uHM}{100}+\frac{a+u}{100}
\left(|m|+\frac{|v|H}{10}\right)\\
&\quad+\frac{c|k|d}{100}+|j|\rho+\frac{3b}{200d}.
\end{aligned}
```

Indeed, for $`s=(1+\cos t)/2`$, the squared derivative of $`s^\ell`$ is $`\ell^2 s^{2\ell-1}(1-s)`$, maximized at $`s=(2\ell-1)/(2\ell)`$. The remaining terms follow by the product rule, the triangle inequality and $`\sqrt{g}\le1`$.

The squared Euclidean distance equals the squared fiber distance plus $`2R_1R_2(1-\cos\Delta x)`$ for cylindrical radii $`R_i\le 41/20`$. Thus $`E_w^2+(41D_w/20)^2`$ bounds the squared error from any attractor point to the retained block. In the reverse direction, all retained points lie within $`2\rho^{65}`$ of the attractor by uniform attraction. The verifier tries successive shifts up to 64, stopping once $`D_w\gt1`$. It uses the best tested bound and rounds up to the next thousandth by integer squaring.

For instance, Toothed crown with 400,000 states has $`J=31695`$. Taking $`w=2`$ gives an error below 0.052. For Folded heart, $`J=34028`$ and $`w=1`$ give an error below 0.037.

## Reproduction

```bash
python research/atlas/solenoid.py
python research/atlas/solenoid.py --nets
```

The [verifier](../research/atlas/solenoid.py) uses standard-library integer and rational arithmetic. The second command also reports the circular gap, shift and distance bound in thousandths at both sample sizes. The verifier checks all 16 designs at each squarefree degree from 2 through 38 and prints the 24 selected certificates. A SHA-256 digest of `polygon/{degree}/{trial}` supplies the deterministic design bytes. The screen allocates the available radius among polygon size, radial modulation and displacement. All 384 parameter tuples were distinct and passed. Selection of one example per degree was visual. Topological distinction is proved between different squarefree degrees only.

For plotting, `points(row, n)` requires NumPy. It starts at $`z=0`$ and phase $`2\pi\cdot161803399/1000000007`$, discards 64 updates, then returns consecutive post-update states. Phase numerators advance by exact modular multiplication. Trial division verifies primality of both 1,000,000,007 and 500,000,003. The multiplier's square differs from one modulo the modulus. Its order therefore exceeds 500 million by Lagrange's theorem. This avoids numerical collapse of the expanding phase. The chosen rational angle is periodic, so the almost-everywhere assertion does **not** certify it as a generic orbit. Finite floating-point samples illustrate geometry.

For prior work see [Bothe on solenoid dimensions](https://doi.org/10.1017/S0143385700008476) and [Clark, Hurder and Lukina on the classification of Vietoris solenoids](https://arxiv.org/pdf/1311.0226#page=12). The calculation here uses separated similarities and an exact probability identity. It makes no priority claim.
