# How many bits does a chaotic history cost?

[Observability](frontier-observability.md) · [Thin attractors](frontier-thin.md) · [Pulse protocol](frontier-pulses.md) · [Finite checks](../research/frontier/information.py)

Two different expenses appear when describing an orbit. Making the time window longer costs entropy. Resolving the same window more finely costs dimension. In the [three-dimensional family](frontier-thin.md), a third expense comes from deciding which physical lift of a recorded motion one has seen. A fixed sensor can fail to supply those last bits regardless of the quality of the data link.

For these flows the optimal worst-case **description length** of a whole trajectory segment, in bits, is

```math
 \boxed{\quad \frac{hT}{\log 2}
 +d\log_2(1/\epsilon)+\log_2(pD)+O(1).\quad}
```

Here $`h`$ is the topological entropy per unit time in nats, $`d`$ is Hausdorff dimension, $`T`$ is duration and $`\epsilon`$ is the allowed uniform spatial error in fixed units. There are $`p`$ types and $`D`$ lifts per type. The remainder is bounded **jointly** as duration grows and resolution improves. Constants and the range of small errors can depend on the fixed construction. We prove a covering comparison giving the factor $`pD`$ separately. It is an exact count of alternatives over each base state.

- **Worst case.** The formula describes a code with access to the true initial state and known equations. The decoder may wait until the entire message arrives. It need not predict in real time.
- **Typical case.** For a Gibbs probability, including the physical probability of the thin examples, the leading coefficients become metric entropy and dimension of the measure.
- **Noisy observations.** We bound the success probability of every adaptive experiment with bounded readings, including protocols designed to estimate an unperturbed orbit by acting on the system.
- **Hidden topology.** In a noisy version of the pulse experiment, the type first becomes detectable at query $`k+1`$. In the binary case query $`k+2`$ cannot help even with feedback, while query $`k+3`$ helps strictly for nondegenerate noise. At fixed positive noise and fixed alphabet, reliable identification with error $`\delta\le 1/4`$ takes order $`k\log(k/\delta)`$ queries. We also give the dependence on noise strength and separate this cost from identifying the entire lift.

## 1. Two scales in one covering problem

Let $`f`$ be a $`C^2`$ surface diffeomorphism and $`\Lambda`$ a compact topologically mixing locally maximal hyperbolic set with positive entropy and one stable and one unstable direction. Use a strictly positive smooth roof $`R`$ on a neighborhood of the set. Write $`X`$ for the suspension of $`\Lambda`$, $`\phi`$ for its flow and $`d_0`$ for a smooth ambient Riemannian distance. All comparisons below survive changes to bi-Lipschitz equivalent distances on this compact set.

Write $`N(T,\epsilon)`$ for the minimum number of radius-$`\epsilon`$ balls covering $`X`$ with centers in $`X`$ for the metric

```math
 d_T(x,y)=\max_{0\le t\le T}d_0(\phi_t x,\phi_t y).
```

**Covering theorem.** With $`d=\dim_H X`$ and $`h=h_{\rm top}(\phi_1)`$, there are constants $`c,C,\epsilon_0>0`$ independent of both variables such that

```math
 c\,e^{hT}\epsilon^{-d}\le N(T,\epsilon)\le C\,e^{hT}\epsilon^{-d}
 \qquad (T\ge0,\ 0\lt \epsilon\lt \epsilon_0).
```

The same estimates hold for the maximum size of a set separated by more than $`\epsilon`$. In particular an exponentially improving tolerance $`\epsilon=e^{-aT}`$ for $`a>0`$ costs $`h+ad`$ nats per time unit in the limit. The error criterion uses that final tolerance on the **whole** window.

### Geometry on the section

Use short local stable and unstable curves, called plaques, intersected with $`\Lambda`$. Around a point $`x`$ of the section write

```math
 y=[s,u]=W^u_{\rm loc}(s)\cap W^s_{\rm loc}(u),
 \qquad s\in W^s_{\rm loc}(x),\quad u\in W^u_{\rm loc}(x).
```

We use the local product theorem and the following two facts.

**Product charts are uniformly bi-Lipschitz.** See the discussion of surface holonomies in [Díaz, Gelfert, Gröger and Jäger, Remark 1.2](https://users.fmi.uni-jena.de/~tjaeger/preprints/HyperbolicGraphs.pdf#page=3). Here is an argument for the uniformity used below. To compare two short unstable arcs joined at corresponding endpoints by stable plaques, follow their forward images until the longer arc first reaches a fixed small length. Such an iterate exists by uniform expansion, using intrinsic lengths. At exit both lengths are bounded above by a fixed small chart size, allowing for one step of overshoot. They are also bounded below since corresponding endpoints stay within a small fraction of the exit length if the original stable slides were short enough. Short plaques have bounded length-to-chord ratios. The two unstable derivative products at corresponding endpoints are comparable because the log derivative is Hölder and the stable distances decay exponentially. On each arc the derivative product is comparable to the endpoint product by bounded distortion. Indeed at each previous step the arc lengths decay geometrically back from the final size, and the log derivatives along local unstable curves have uniformly bounded Hölder constants. Thus the original lengths are comparable. Apply the same proof to $`f^{-1}`$ for stable arcs. These two sliding estimates and the uniform transverse angle give the stated chart bounds, by connecting any two nearby points through their bracket.

**The two plaque dimensions control counts at all small radii.** Put $`J^u(x)=\|Df|_{E^u(x)}\|`$, $`J^s(x)=\|Df|_{E^s(x)}\|`$. Let $`d_u,d_s`$ be the pressure roots

```math
 P_f(-d_u\log J^u)=P_f(d_s\log J^s)=0 .
```

The roots exist and are unique by the variational principle and uniform hyperbolicity. One can equivalently use $`f^{-1}`$ on the stable plaques. The potential then uses its expanding derivative, since composition with $`f^{-1}`$ preserves integrals of invariant measures.

On a fixed sufficiently short unstable plaque the maximal count of points separated at scale $`r`$ is comparable to $`r^{-d_u}`$, uniformly over its center. The same holds for any other fixed small plaque radius with changed constants, and with $`d_s`$ on the stable side. For the proof use [Climenhaga, Pesin and Zelerowicz, Theorem 4.7 and Corollary 4.9](https://arxiv.org/pdf/1803.10374#page=24). Their reference measures have uniformly bounded mass on local plaques, agree on overlaps and give an unstable Bowen ball of length $`j`$ at fixed small radius mass comparable to

```math
 \left(\prod_{i=0}^{j-1}J^u(f^i y)\right)^{-d_u}
```

for the first potential. The Bowen ball tests closeness on the plaque for the first $`j`$ iterates. Including one more iterate changes these estimates by bounded factors. By the same exit and distortion estimates, it contains and is contained in ordinary plaque balls of radius comparable to the inverse derivative product. More explicitly, pulling a sufficiently short final arc back $`j`$ times keeps all images within the test radius by backward contraction. Conversely an arc joining the center to a tested point cannot reach the small exit length during the test, by the chord bound at first exit. Its final length is bounded by a constant times the test radius.

Inverse products tend uniformly to zero with ratios bounded above and away from zero. Using first crossings of constant multiples of $`r`$ on either side therefore bounds ordinary plaque ball masses above and below by constants times $`r^{d_u}`$. At centers near the edges use a larger surrounding plaque. Packing disjoint smaller balls and covering by a maximal separated set give the counts, and reverse time gives the stable counts. Products of these measures in the charts, with Lebesgue measure in flow time, also show $`d=1+d_s+d_u`$ by the small-ball dimension bounds.

### A whole orbit tube has just two transverse ends

Write a suspension point as $`\phi_b x`$ with $`x`$ on the section and $`0\le b\lt R(x)`$. Take $`n`$ such that

```math
 S_nR(x)\le b+T\lt S_{n+1}R(x),\qquad S_jR(x)=\sum_{i=0}^{j-1}R(f^i x).
```

A fixed sufficiently small $`d_T`$-ball about this point has coordinates

```math
 \phi_{b+\theta}[s,u]\ \longleftrightarrow\ (s,\ f^n u,\ \theta).
```

It lies inside a product of fixed small plaques at $`x,f^nx`$ and a short time interval, and contains such a product of smaller fixed radii. These coordinates are bi-Lipschitz for $`d_T`$ versus the maximum of the two intrinsic distances and absolute time difference, with constants **independent of $`T`$**.

Here are the details. For the section metric testing times $`0,\ldots,n`$, assume first that both endpoints in the product lie in small plaques. Pull $`f^n u`$ back on the unstable curve of $`f^n x`$ to obtain $`u`$. Stable contraction and backward unstable contraction ensure that all iterates of the bracket are the corresponding local brackets. For two such points $`y,y'`$ the product chart bounds give, with $`0\lt \xi\lt 1`$,

```math
 d_0(f^j y,f^j y')\le C_0\left(
 \xi^j \mathrm{dist}_s(s,s')+\xi^{n-j}\mathrm{dist}_u(f^nu,f^n u')\right).
```

The two distances on the right are arc distances. The reverse bound for each endpoint coordinate follows by projection at step zero or $`n`$. Conversely any sufficiently close section orbit segment lies in this chart. Its initial unstable projection tracks the segment by stable contraction. That projection cannot leave the local unstable arc of the reference orbit before step $`n`$, by the same first-exit chord argument.

For the suspension, summing the displayed geometric bound controls **every** accumulated roof discrepancy by a fixed multiple of the endpoint errors. Flowing for bounded times between section hits then gives the upper estimate, including the initial phase difference. This estimate uses ordinary, synchronized physical time.

Conversely, extend the compared time windows on both sides by a fixed amount greater than twice the maximum roof. This increases the maximum distance by at most a fixed factor by bounded-time smooth dependence. A close orbit has a unique section crossing near each reference crossing by the uniform transverse flow box. Both position and crossing time errors are bounded by a constant times the extended maximum distance. These hits are consecutive. Otherwise an intervening hit would itself be near a reference hit by the reverse comparison, violating the positive minimum return time. The extension covers both end hits even if the original interval contains none. Lifting the phase locally through a seam is allowed. This argument places all sufficiently close trajectories in the section chart and, applied to any two of them with the same hit indexing, gives the reverse Lipschitz bound.

### Counting the coarse tubes

At any sufficiently small **fixed** radius $`\rho`$, each duration-$`T`$ tube has mass comparable to $`e^{-hT}`$ for the suspension of the section equilibrium probability of $`-hR`$. Indeed $`P_f(-hR)=0`$ by the variational principle and [Abramov's formula](https://arxiv.org/pdf/1209.6542#page=11). Use [the Gibbs bound for Hölder potentials, Theorem 4.11](https://arxiv.org/pdf/1803.10374#page=24). A section ball testing iterates zero to $`n`$ at fixed small radius has mass comparable to $`e^{-h S_nR(x)}`$, and $`|S_n R(x)-T|`$ is bounded. The tube comparison places the suspension ball between products of such section balls and phase intervals of fixed positive lengths. Suspension mass in these local charts is the section mass times interval length divided by mean roof, also across the seam by invariance.

A maximal set separated by more than $`\rho`$ thus has cardinality comparable to $`e^{hT}`$, by covering and disjoint half-balls. Within each radius-$`\rho`$ tube the fine packing and covering counts are comparable to $`\epsilon^{-d}`$ by the product coordinates and plaque counts. For a lower bound take the finer packings in tubes of radius $`\rho/4`$ around the separated centers, leaving a gap between tubes. For the upper bound cover each full tube. Changing the fine scale by a fixed factor interchanges the needed covering and packing bounds. This proves the covering theorem.

### Putting the physical sheets back

The [thin examples](frontier-thin-model.md) have exactly this suspension description with a time change. Let $`M=pD`$, with $`D=p^{k(k+3)/2-1}`$. Over every base state there are $`M`$ physical states in the disjoint union. Write $`N_{\rm phys}`$ for the covering number of their unforced trajectories in the ambient distance. For a fixed $`L\ge1`$ and all sufficiently small $`\epsilon`$,

```math
 M\,N(T,2L\epsilon)\le N_{\rm phys}(T,\epsilon)
 \le M\,N(T,\epsilon/L).
```

Indeed the local smooth covering charts and their inverses have uniform Lipschitz bounds on the compact sets. Lift a base net to all its sheets. Two sufficiently close base paths have a canonical matching of nearby lifts at each time, using the local sections. This matching varies continuously by uniform separation of distinct lifts and agrees with flow transport. This gives the upper bound. For the lower bound choose a maximal base packing at distance greater than $`2L\epsilon`$ and lift every point on every sheet. Distinct base histories separate by the projection estimate, and different lifts of the same initial state are already separated at time zero. No radius-$`\epsilon`$ ball can contain two of these states. Taking binary logarithms proves the opening claim. Allowing reconstruction by arbitrary curves affects only a constant factor in the radius since two histories approximated by the same curve are within twice the tolerance.

## 2. How much does a typical history cost?

Fix a Hölder potential $`V`$ on the section with equilibrium probability $`\nu`$. Let $`\mu`$ be its suspension probability. Set

```math
 H=h_\nu(f),\quad \bar R=\int R\,d\nu,\quad
 a_u=\int\log J^u\,d\nu,\quad a_s=-\int\log J^s\,d\nu,
 \qquad h_\mu=H/\bar R,\qquad
 d_\mu=1+H/a_u+H/a_s .
```

The exponents $`a_s,a_u`$ are positive. For $`\mu`$-almost every $`z`$, uniformly in the sense of a joint limit as $`T+\ell\to\infty`$, where $`\ell=\log(1/\epsilon)`$ and $`0\lt \epsilon\lt \epsilon_0\lt 1`$,

```math
 -\log \mu(B_T(z,\epsilon))
   = h_\mu T+d_\mu\ell + o(T+\ell).
```

In particular $`d_\mu`$ is the almost-sure pointwise dimension by taking $`T=0`$. This includes the physical law in the attracting case with $`V=-\log J^u`$, by the [SRB theorem for hyperbolic attractors](https://arxiv.org/pdf/1803.10374#page=2) and passage to the suspension by integrating test functions over each roof interval.

**Proof.** In the preceding chart, a small ball tests the stable radius $`O(\epsilon)`$ at $`x`$, the unstable radius $`O(\epsilon)`$ at $`f^n x`$ and an interval of phases of length comparable to $`\epsilon`$, with inclusions in both directions for suitable constants. Replace the first two radius tests by extra pieces of orbit of fixed spatial tolerance. For the past choose $`m`$ at the first crossing of a constant multiple of $`\epsilon`$ by

```math
 A_m=\prod_{j=-m}^{-1}J^s(f^j x).
```

For the future choose $`l`$ at the first such crossing by $`U_l=\prod_{j=n}^{n+l-1}J^u(f^j x)^{-1}`$. Empty products are one. The plaque distortion argument gives past and future test radii comparable to $`A_m,U_l`$. Specifically, to test $`-m,\ldots,n+l`$ at fixed small tolerance, the stable projection must shadow through time $`-m`$ and the unstable projection through $`n+l`$, by contraction of the complementary direction. Conversely these two tests at a sufficiently smaller tolerance imply the whole segment test by the bracket estimates. Hence the section part is sandwiched between two fixed-radius dynamical balls with those extended index ranges, choosing different constant multiples for the two inclusions. Uniform upper and lower bounds on the single-step factors prevent uncontrolled overshoot at first crossing.

The indices satisfy $`m,l=O(1+\ell)`$. By the two-sided ergodic theorem at this one section point,

```math
 n=T/\bar R+o(T+\ell),\qquad
 m=\ell/a_s+o(T+\ell),\qquad
 l=\ell/a_u+o(T+\ell).
```

For the last equality subtract forward sums at $`n+l`$ and $`n`$, both evaluated from $`x`$. This avoids any assumption of uniform convergence at the moving endpoint. Bounded prefix lengths contribute bounded errors. The same argument for $`V`$ and the section Gibbs property give minus log mass $`(m+n+l)(P_f(V)-\int V\,d\nu)+o(T+\ell)`$ on both sides. The expression in parentheses is $`H`$, and the phase interval adds $`\ell+O(1)`$. This proves the formula for arbitrary relative rates.

For any fixed allowed failure probability strictly between zero and one, the minimum log number of messages now equals $`h_\mu T+d_\mu\ell+o(T+\ell)`$. For clarity, write $`S=h_\mu T+d_\mu\ell`$. With probability tending to one the masses at radii $`2\epsilon`$ and $`\epsilon/2`$ lie between $`\exp(-S\pm\eta(T+\ell))`$ for any fixed $`\eta>0`$, shrinking $`\epsilon_0`$ if necessary. A ball hitting this good set covers at most its doubled-radius upper mass around a good point. A maximal separated set of good points has disjoint half-radius balls with the lower mass bound. These facts give both code bounds on letting $`\eta`$ decrease. For the uniform lift law a further factor $`1/M`$ enters the ball probabilities up to the same constant changes of radius by the covering charts. The physical laws of the thin examples have uniform conditional sheets by projection from the invariant regular-cover probability.

There is a useful distinction here. In this suspension setting the exponential covering rate at tolerance $`e^{-aT}`$ need not be the rate of **any** typical Gibbs history. For example, take a mixing affine two-strip horseshoe with branch widths $`1/3,1/3`$ and stable contraction ratios $`1/5,1/4`$, and unit roof. The two strips can be taken in the interior in the expanding coordinate and their images in disjoint horizontal bands in the contracting coordinate, as in the two-branch horseshoe. The invariant set is the product of the two separated Cantor sets. The affine rules on the disjoint rectangles can be extended to a smooth surface diffeomorphism by shrinking them, moving the small rectangles on disjoint-in-time paths and expanding to their target rectangles, using local isotopies with cutoffs. The maximal set remaining in the rectangles is locally maximal since it misses their boundaries.

A measure attaining $`h+ad`$ with $`a>0`$ must maximize entropy and have dimension $`d`$, since both quantities are separately bounded above. For Gibbs measures the dimension bound also follows from the two pressure inequalities. The unique entropy maximizer on the full two-shift is the fair Bernoulli measure, by the conditional entropy bound and its equality case. It fails the dimension test. Its stable dimension is $`2\log 2/\log 20`$, strictly below the positive root $`s`$ of $`5^{-s}+4^{-s}=1`$ by strict arithmetic-geometric mean inequality. The unstable dimension agrees with the full unstable dimension. There is even a strict gap to the supremum of the Gibbs rates. The expression $`H+a(1+H/a_u+H/a_s)`$ on invariant section probabilities is upper semicontinuous. Indeed on a finite shift entropy is the infimum of normalized block entropies, and the two exponents are continuous and bounded away from zero. It thus attains its maximum, which by the same two pressure bounds and entropy obstruction is strictly below $`h+ad`$.

## 3. From sensor precision to probability of success

The target throughout is a trajectory of the original deterministic equations. Interventions are allowed during data collection. Their effects, any measurement times, the choice of sensor and any noise in the readings may depend on the protocol and its past data. An observer must include **all** information channels in the accounting. For example, waiting for a signal-dependent stopping time may itself provide information. A protocol-chosen time computed from previous measurements is free.

Consider $`n`$ scalar observations with independent Gaussian measurement errors of standard deviation $`\sigma>0`$. For every history the noiseless next reading lies in a known interval of length at most $`2A`$. We also allow up to $`q`$ extra observations with at most $`L`$ outcomes each, for example coded intervention responses. Arbitrary adaptive choices and independent random seeds are allowed. The number of interventions alone does not bound the information if they have unlimited readout. A fixed sequence of slots suffices, with padding or adaptive ordering within the budgets.

**Finite success bound.** For the $`M`$-lift example let $`P_*`$ be the infimum over physical initial states of the probability of reconstruction within $`\epsilon`$ throughout duration $`T`$. Then, with the same small-error restriction and a constant $`C_1`$ depending only on the construction,

```math
 \boxed{P_*\le
  \min\left\{1,\ \frac{C_1}{M} e^{-hT}\epsilon^d
  \left(1+\frac{2A}{\sqrt{2\pi}\sigma}\right)^n L^q\right\}.}
```

An ordinary reading rounded to one of $`B`$ levels may replace its displayed factor by $`B`$, taking the better bound when Gaussian noise precedes rounding. If interventions merely change the next scalar sample, charge just that sample. Put $`L=1`$ for no additional readout. For base tracking use $`M=1`$. For type plus base, without a requirement to choose the sheet, use $`M=p`$ by taking a single representative per type at each packing point. For **type alone** there is no entropy or resolution term in this argument.

**Proof.** Give the initial state the uniform prior on a packing separated by more than $`2\epsilon`$, of size at least $`M e^{hT}\epsilon^{-d}/C_1`$. For any transcript at most one packing point can succeed. Condition on the random seed. At each step majorize the conditional output density for every input by its pointwise envelope. The integral of the envelope of equal-variance Gaussian densities with means in $`[-A,A]`$ is the displayed factor. It is constant at peak height on the interval and has two half-Gaussian tails. The envelope of a finite letter costs at most its alphabet size. Integrating the product of envelopes from the final step backwards bounds the integral by the product of costs even under adaptation. Divide by the packing size and average the seed. The infimum is bounded by the prior average. This reasoning also applies directly to any prior under which every possible reconstruction covers probability at most $`b`$, replacing inverse packing size by $`b`$.

### A second bound that has the correct low-signal order

For $`\alpha>1`$ one may replace the second entry in the minimum by

```math
 \left(\frac{C_1}{M} e^{-hT}\epsilon^d
 \exp\left(n R_\alpha+q\log L\right)\right)^{1-1/\alpha},
```

where, writing $`s=\sigma^2,\ v=s+A^2,\ w=\alpha v-(\alpha-1)s`$,

```math
 R_\alpha=\frac{\alpha\log v-(\alpha-1)\log s-\log w}{2(\alpha-1)}
              +\frac{\alpha A^2}{2w}.
```

Use as reference output law, independent of the true state given the observed history, a Gaussian of variance $`v`$ at the interval midpoint, or a uniform letter on the finite alphabet. Completing the square gives

```math
 \int p_m^\alpha q_0^{1-\alpha}
  =\frac{v^{\alpha/2}s^{-(\alpha-1)/2}}{\sqrt w}
       \exp\left(\frac{\alpha(\alpha-1)m^2}{2w}\right)
  \le e^{(\alpha-1)R_\alpha}
```

for a Gaussian $`p_m`$ with variance $`s`$ and centered mean $`|m|\le A`$, relative to that reference density $`q_0`$. Mixtures satisfy the same bound by convexity. A finite letter has moment at most $`L^{\alpha-1}`$. Iterated conditioning bounds the $`\alpha`$-moment of the whole likelihood ratio by the product. If step types are chosen adaptively, divide each conditional factor by its own upper bound before iterating, then use the pathwise total budget. The reference probability of success is at most inverse packing size, since that transcript is independent of the state. Hölder's inequality on the success event gives the result.

As $`\alpha\downarrow1`$, $`R_\alpha\to\frac12\log(1+A^2/\sigma^2)`$. Thus if the noise and signal scales are fixed and

```math
 \tfrac n2\log(1+A^2/\sigma^2)+q\log L
 \le hT+d\ell+\log M-\delta(T+\ell)
```

for some $`\delta>0`$, worst-case success goes to **zero exponentially**. Choose a fixed $`\alpha`$ sufficiently close to one, since $`n=O(T+\ell)`$ when $`A>0`$ and otherwise $`R_\alpha=0`$. For a Gibbs prior, replacing the coefficients by $`h_\mu,d_\mu`$ implies **average** success goes to zero. Apply the same inequality to the event of success inside the high-probability good set of Section 2, using its upper ball bound. Add the probability of the complement, which need not have an exponential rate in this argument.

These bounds give necessary information. They imply no achievability statement for any given physical sensor. The next example shows why.

## 4. Paying for the type and paying for every sheet

Over a **known initial base state** suppose the label is uniformly distributed in all $`pD=p^b`$ possibilities,

```math
 b=k(k+3)/2,\qquad Z=(C,u)\in
 \{\text{upper triangular }k\times k\text{ matrices}\}\times\mathbb F_p^k,
 \qquad t=\mathrm{tr}(C).
```

Here $`k\ge2`$, $`p`$ is prime, $`t`$ identifies the topological type and $`Z`$ the physical state. A [color pulse](frontier-pulses.md) reads one coordinate or the sum of coordinates of

```math
 u+w-(C+B)v
```

in a known frame $`(v,w,B)`$ with $`\mathrm{tr}(B)=0`$. All requests are affine forms in $`Z`$. On a dense forward regular lift any finite list of prescribed frames and regions can be visited in order with unlimited waiting.

We separate the **readout model** from the motion. An ideal experiment returns the color. In the noisy version, independently on each request, with probability $`\rho`$ the true color is returned, and otherwise a uniform field element is returned, without a flag. This is a channel on the decoded response. It can be modeled by applying a short pulse, internally decoding its color, undoing the pulse by its inverse and reporting only the noisy letter. The unperturbed base trajectory then supplies no additional labels. Continuously observing the true phase shift would bypass this noise model. Gaussian errors on the original sensor are covered by Section 3 instead.

### Optimal success for the whole label

Set $`\beta=\rho+(1-\rho)/p`$. Among **all** strategies using $`q\le b`$ queries, including adaptive ones, the best average success for exact $`Z`$ is

```math
 P_{\rm label}(q)=p^{-b}(p\beta)^q .
```

The formula follows from the envelope proof above, since a noisy color has envelope mass $`p\beta`$. For equality take a prefix of this schedule of $`b`$ independent forms. First read all $`u_i`$ in the identity frame. For every $`1\le i\le j\le k`$ use region $`i`$ in frame $`(e_j,0,0)`$ to read $`u_i-C_{ij}`$. The whole list is a linear bijection. Take each received value as the true one and guess the remaining list uniformly, attaining the bound even conditionally on any true label. With perfect responses the minimum for certainty is therefore $`b`$.

### Optimal success for just the type

For $`q\le k`$ the best success is exactly $`1/p`$, at every noise level. At the first informative budget,

```math
 \boxed{\quad P_{\rm type}(k+1)=\frac{1}{p}+
       \left(1-\frac{1}{p}\right)\rho^{k+1}.\quad}
```

To prove an upper bound even beyond that budget, allow the observer to know which responses survived the channel. The number of surviving requests after padding is binomial. Conditional on the survival flags and all replacement values, a protocol with at most $`k`$ surviving responses is just a protocol with at most $`k`$ genuine queries and some known constants. By the [trace-changing bijection](frontier-pulses.md#why-adaptive-tests-fail-through-pulse-k) its transcript law is independent of $`t`$. Thus

```math
 P_{\rm type}(q)\le
 \frac1p+\left(1-\frac1p\right)
 \Pr\{\mathrm{Bin}(q,\rho)\ge k+1\}.
```

For equality at $`k+1`$ use the standard trace schedule. Read $`\sum_i u_i`$ and all $`u_i-C_{ii}`$, then subtract the latter from the first. Without replacements this yields $`t`$. With any replacement the result is uniform, since every letter enters with nonzero coefficient. No flag is needed. This works at every true label, so both exact optimal formulas are also minimax when randomized guessing is permitted.

For example, $`p=2,k=3`$ gives 512 physical states over a known base point. Four perfect pulses determine the type while the best chance of recovering the physical state is still $`1/32`$. With independent bit flips of probability $`1/10`$ the channel has $`\rho=4/5`$. The exact best four-pulse type success falls to $`881/1250=0.7048`$.

### A binary plateau even with adaptive queries

For $`p=2`$ the first extra query after the threshold buys **nothing**. The next one strictly helps whenever $`0\lt \rho\lt 1`$. With $`m=k+1`$,

```math
 P_{\rm type}(m+1)=P_{\rm type}(m)=\frac{1+\rho^m}{2},
 \qquad
 P_{\rm type}(m+2)\ge\frac{1+\rho^m(3-\rho^2)/2}{2}.
```

For the second inequality, read one of the trace shares three times and use majority for that share. The majority has sign correlation $`(3\rho-\rho^3)/2`$ with its true bit. The other $`m-1`$ correlations multiply independently.

For the equality, fix the protocol seed, pad to $`m+1`$ readings and remove known affine offsets from each response as it arrives. Every queried linear form $`F_i`$ is nonzero and is fixed by the responses strictly before $`i`$. For any path $`y`$ of responses define

```math
 U(y)=\mathbb E_Z\left[(-1)^t
   \prod_{i=1}^{m+1}\left(1+\rho(-1)^{y_i+F_i(Z)}\right)\right]
 =\sum_{S:\,\sum_{i\in S}F_i=t}
    \rho^{|S|}(-1)^{\sum_{i\in S}y_i}.
```

Here the condition in the sum is equality of linear forms. The identity follows by orthogonality under uniform $`Z`$. The two joint probabilities of this path and each type differ by $`2^{-(m+1)}U(y)`$, by the channel likelihood. Thus the optimal probability for this tree is $`(1+\mathbb E_{\rm fair}|U|)/2`$, where the expectation uses independent **fair** response bits regardless of the actual channel.

Every contributing subset has size at least $`m`$ by the noiseless lower bound. On a path without repeated forms at most one subset contributes. Two different omissions giving the same sum would require equal forms, and comparing an omission with the full set would require a zero form. Hence $`|U|\le\rho^m`$ there.

On a path with repeated forms let $`j`$ be the first repeat, of position $`i\lt j`$. A contributing subset cannot contain both copies, since deleting both contradicts minimality. It must therefore omit exactly one copy, and swapping which copy it omits works equally well. Consequently $`|U|\le 2\rho^m\mathbf 1_{\{y_j=y_i\}}`$. The event that the first repeat is at $`j`$ and its partner $`i`$ are fixed **before** the fair bit $`y_j`$ is seen. Averaging this bound over first repeats and including the paths without repeats gives $`\mathbb E_{\rm fair}|U|\le\rho^m`$. Ignoring the last query attains the claimed value.

The [finite checker](../research/frontier/information.py) independently optimizes the full binary decision tree for $`k=2`$. It uses unnormalized posterior weights $`w_z`$, terminal value $`\max_t\sum_{z:\mathrm{tr}(C)=t} w_z`$, and the recursion

```math
 V_{r+1}(w)=\max_F\sum_y V_r\big((w_z W(y\mid F(z)))_z\big)
```

with channel law $`W`$. Each subtree can be optimized separately once its first letter is known. There are ten distinct queries after removing offsets. For $`\rho=4/5`$ the exact optimal type probabilities at budgets three, four and five are $`189/250,189/250,5013/6250`$. Thus the majority construction is optimal at five in this instance.

### The cost of reliable identification grows as k log k

For fixed $`p`$ and $`0\lt \rho\lt 1`$ put $`a=\lfloor k/2\rfloor`$ and $`r=1+p\rho/(1-\rho)`$. Even with all frame choices and feedback,

```math
 P_{\rm type}(q)
 \le\frac1p+\left(1-\frac1p\right)
     \left(1-r^{-q/a}\right)^a
 \le\frac1p+\left(1-\frac1p\right)\exp(-a r^{-q/a}).
```

The key is a family of hidden perturbations invisible in **every** sum region. Give the observer the coset of $`Z`$ modulo the subspace generated by adding one to $`C_{2i,2i}`$ and subtracting one from $`C_{2i-1,2i}`$ for $`1\le i\le a`$. With a known representative the remaining coefficients $`X_i`$ are independent uniform field elements, and the unknown part of the trace is their sum. Each coordinate query involves at most one $`X_i`$, since the pairs of rows are disjoint. Each sum query cancels all of them for every frame.

Fix a protocol seed. Even after an adaptive transcript, the posterior factors over the coefficients. Indeed on a fixed path the chosen queries are fixed and every likelihood factor uses at most one coefficient. If $`n_i`$ factors involve $`X_i`$, its posterior maximum divided by its minimum is at most $`r^{n_i}`$ by the channel law. Thus its law contains a uniform component of weight at least $`r^{-n_i}`$. Independent sampling from these mixtures makes the trace uniform whenever any uniform component is chosen. Its best conditional success is bounded by

```math
 \frac1p+\left(1-\frac1p\right)\prod_i(1-r^{-n_i}).
```

Use the arithmetic-geometric mean inequality on the factors and then on $`r^{-n_i}`$, with $`\sum_i n_i\le q`$. Removing the extra coset information cannot improve success.

### Sharp dependence on noise and confidence

For $`0\lt \delta\le1/4`$, the minimum query budget ensuring type error at most $`\delta`$ satisfies

```math
 \boxed{\quad q_{\min}=\Theta_p\left(k+
        \frac{k\log(k/\delta)}{\rho\log(1+p\rho/(1-\rho))}\right).\quad}
```

The constants depend only on $`p`$, uniformly over $`0\lt \rho\lt 1`$. This holds both for the uniform law and in the worst case over labels. In particular very noisy requests cost order $`k\log(k/\delta)/\rho^2`$. This counts color requests only. Waiting to reach the desired frame may cost additional physical time.

**Lower bound.** Again give away the coset. Write $`P_i`$ for the random posterior of $`X_i`$ and $`U`$ for the uniform field law. Let $`D(P\Vert Q)=\sum_x P(x)\log(P(x)/Q(x))`$. The expected evidence satisfies

```math
 \mathbb E\sum_i\big[D(P_i\Vert U)+D(U\Vert P_i)\big]
 \le q\,\rho\log r.
```

Indeed the left side equals the expected sum of $`\log(P_i(X_i)/P_i(X'_i))`$ for independent uniform alternatives $`X'_i`$ independent of everything else. Each ratio telescopes into successive likelihood ratios because the priors are uniform. At a given step condition on the true coefficients, alternatives, seed and history. At most one coefficient is queried. The two predicted colors either coincide, giving zero, or differ, giving expected log likelihood ratio $`(\beta-(1-\rho)/p)\log r=\rho\log r`$.

Put $`u_i=p\min_x P_i(x)`$. By the same mixture argument the conditional type error is at least $`(1-1/p)W`$, where $`W=1-\prod_i(1-u_i)`$. Thus $`\mathbb E W\le2\delta`$. With probability at least $`1/3`$ one has $`W\le3\delta`$ and therefore $`\sum_i u_i\le-\log(1-3\delta)\le12\delta`$. On this event

```math
 \sum_i D(U\Vert P_i)\ge
 \frac1p\sum_i\big(\log(1/u_i)-1\big)
 \ge \frac ap\left(\log\frac{a}{12\delta}-1\right).
```

The first inequality separates the smallest atom and bounds the other $`p-1`$ logarithms by concavity, using $`(p-1)\log(p/(p-1))\le1`$. The second is Jensen's inequality. This proves the required information bound for sufficiently large $`k/\delta`$. For bounded ratios, conditional success for the trace cannot exceed $`\max_x P_1(x)`$ by convolution. Hence $`\mathbb E\max_x P_1(x)\ge3/4`$, so with probability at least $`1/3`$ this maximum is at least $`5/8`$. On that compact set $`D(P_1\Vert U)`$ has strictly positive minimum. This supplies a constant lower bound on $`q\rho\log r`$. The term linear in $`k`$ follows from the noiseless threshold.

**Upper bound.** Repeat each of the $`k+1`$ trace queries independently $`s`$ times and take a plurality. Write $`\gamma=(1-\rho)/p`$. For a fixed false letter the probability of at least as many occurrences as the true letter is at most $`B^s`$, where

```math
 B=2\sqrt{\beta\gamma}+(p-2)\gamma
   =1-(\sqrt\beta-\sqrt\gamma)^2.
```

Indeed on that event $`r`$ raised to half the difference of the false and true counts is at least one, and has expectation $`B^s`$. A union bound gives error at most $`(k+1)(p-1)B^s`$. The positive continuous ratio $`(-\log B)/(\rho\log r)`$ tends to $`1/4`$ as $`\rho`$ decreases to zero and $`1/2`$ as it increases to one, by the displayed formula. It is bounded below away from zero for fixed $`p`$. Choosing $`s`$ by rounding up $`\log((k+1)(p-1)/\delta)/(-\log B)`$ proves the claim.

## Precedents and scope

[Dong and Qiao](https://arxiv.org/abs/2408.02397) prove an entropy plus dimension formula for exponentially shrinking dynamical balls of hyperbolic measures. [Liberzon and Mitra](https://liberzon.csl.illinois.edu/research/0235.pdf) study estimation entropy and model detection under data-rate constraints. The estimates here use two independent scales, finite windows, and explicit covering multiplicity. In the typical result the window is synchronized and the suspension has a neutral time coordinate. The proof uses the pressure, Gibbs and geometric results cited above.

The two channel arguments are versions of classical guessing and Rényi bounds. See [Issa, Wagner and Kamath](https://arxiv.org/abs/1807.07878) and [Polyanskiy and Verdú](https://people.lids.mit.edu/yp/homepage/data/arirenyi.pdf). The noisy parity problem for coordinate queries has a classical order $`k\log k`$ lower bound, including under a uniform prior. See [Evans and Pippenger](https://www.cs.ubc.ca/~will/papers/dectree.pdf). The sum queries here are allowed to mix every row. The paired perturbations explain why these more general transported queries still incur that order of cost. No historical priority claim is made.

Run `python research/frontier/information.py` for [independent finite tests](../research/frontier/information.py) of the optimal noisy probabilities, a two-scale counting example and the channel algebra. These tests do not verify the hyperbolic or analytic theorems in a proof assistant.
