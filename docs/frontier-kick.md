# A single push separates fourteen states behind the same signal

[Results](frontier-hidden.md) · [The seven-sheet experiment](frontier-three.md) · [How to require more pulses](frontier-pulses.md) · [Physical noise](frontier-noise.md) · [Exact checks](../research/frontier/kick.py)

Two chaotic systems can agree on every passive angular record, with its period and return map. **Move the state once along the horizontal axis, by an arbitrarily small nonzero amount.** A suitably placed pair then reveals both the system and which of its seven possible states was present. The observer need not even know the size or sign of the displacement.

This is a deterministic result about exact measurements. The pulse occurs at a specified crossing in the signal. The systems are known, including their placement, and we control the direction of the pulse. We first prove the one-pulse statement, then remove the special placement at the cost of more pulses.

## One pulse of unknown amplitude

Use either the [thin hyperbolic pair](frontier-plykin.md) of any prescribed common Hausdorff dimension strictly between two and three or the [two solids](frontier-solid.md). For each pair there are smooth placements in ordinary space for which the following holds simultaneously.

- The same sensor $`h(X,Y,Z)=X/\sqrt{X^2+Y^2}`$ near both sets gives exactly the original common records. Its seven-sample map with step $`1/13`$ recovers the common three-dimensional base state. There are fourteen possible initial states in the two systems combined.
- After these samples, wait for the next decreasing zero of the reading. Apply the single translation $`(X,Y,Z)\mapsto(X+\epsilon,Y,Z)`$. Take seven samples starting immediately after the push, again with step $`1/13`$. These data determine the unknown $`\epsilon`$, the system and the original state for **every** initial state on the attractors and every $`0<|\epsilon|\le\epsilon_0`$, with one common positive $`\epsilon_0`$.
- At any one prescribed base crossing we can arrange the same horizontal coordinates for all fourteen lifts. Their first readings after any common small displacement then agree exactly. Later samples carry the missing information.
- The minimum number of pushes for this task is one. With zero pushes, unlimited exact observation leaves all fourteen candidates.

The same construction works for any finite list of such phase-preserving suspended covers with a common planar base section, embedded upstairs with a common azimuth as below. The base and section hypotheses matter.

### Geometry of the crossing

Use the [common azimuth implementation](frontier-solid.md#one-physical-sensor-in-ordinary-three-space). The physical angle is a common function of the base point, initially the clock plus a small smooth correction. Make the correction small enough in first derivatives that the corrected angle increases strictly along the flow. Each turn has one decreasing zero of the cosine at $`X=0,Y>0`$. Near that section write

```math
 \tau=X/Y,\qquad h=\tau/\sqrt{1+\tau^2}.
```

The base has smooth coordinates $`(\tau,u_1,u_2)`$ near this crossing, where $`u=(u_1,u_2)`$ are planar coordinates on the base section extended along the phase collar. Indeed the crossing section is a small graph in the suspension chart over an ordinary page away from the seam. For the thin set use a compact neighborhood in the punctured planar page. For the solid use a slightly enlarged page with collars. The same seven-sample map embeds a neighborhood of the compact base set after shrinking these enlargements. To see the last assertion, full rank gives local embeddings there by continuity. Any collisions in successively smaller neighborhoods would limit to a collision on the compact set or to a single point with a locally embedded neighborhood.

Place the two systems in disjoint compact regions by vertical separation. This leaves their angles unchanged. At the crossing write $`w=(y,z)=(Y,Z)`$. The two embedded sections together have a smooth projection $`u=q(w)`$ to the base page. It is a local diffeomorphism and has precisely the desired sheets above the observed compact section. Use an open enlargement throughout. We can arrange equal $`y`$ at all lifts of one prescribed point $`u_*`$. Move those finitely many distinct plane points to distinct heights on the same vertical line. Smooth isotopies supported in the half-plane $`y>0`$ realize these moves by following disjoint-from-the-other-points paths one at a time, with temporary positions when necessary. Extend each change in a phase collar with a cutoff in phase. The entire placement change fixes the angle. A fixed horizontal coordinate by itself therefore need not identify the model.

### Programming the geometry while keeping every reading

We arrange that in a smaller collar the projection from ambient coordinates to base coordinates is **exactly**

```math
  (X,Y,Z)\longmapsto
  \left(\tau,\ q(Y,Z)+\tau (Y,Z)\right).
```

This is a choice of smooth coordinates for the flows, made once before the experiment. It leaves $`\tau`$ fixed. Here is why the prescribed projection is realizable. Label a point over the section by $`w`$ and continue it at fixed base page coordinate $`q(w)`$ through the phase collar. Its original plane position is $`E_\tau(w)`$, with $`E_0(w)=w`$. Prescribe instead the position $`v=V_\tau(w)`$ solving

```math
 q(v)+\tau v=q(w),\qquad V_0(w)=w .
```

The implicit function theorem gives a unique near-identity branch on a common small collar by compactness, since $`Dq`$ is invertible. Blend $`V_\tau`$ back to $`E_\tau`$ by a smooth cutoff equal to one near zero and supported in that collar. If necessary use a second spatial cutoff outside the required compact patch. All blended plane maps are close to the identity in $`C^1`$ in the page variables. They are embeddings by openness on a compact enlargement. Equivalently extend their small differences from the original maps by zero outside a larger patch and use the inverse function theorem and degree one. The phase coordinate stays fixed, so the full change is an embedding as well, regardless of the size of the phase derivative of the cutoff. The angle never changes in these coordinates.

Push the vector fields forward by these embeddings and extend with smooth cutoffs outside the required neighborhoods. All pre-existing passive records, including local return data in the common charts, are preserved. Smooth diffeomorphisms on the compact neighborhoods are locally bi-Lipschitz and preserve the stated fractal dimensions. The two fields may be combined using their disjoint supports.

### Exact inverse and resolution

Immediately before the push the true state is $`(0,y,z)`$ and the base state is $`(0,u)`$. The first seven passive readings and known base dynamics give $`u`$. Immediately afterwards the physical state is $`(\epsilon,y,z)`$. The new seven readings give $`(\tau',u')`$ on the base. Compactness supplies a uniform displacement bound keeping the translated state inside the required chart and observation neighborhood, even at a boundary point. The formula just proved gives

```math
 \tau'=\frac{\epsilon}{y},\qquad
 u'_1-u_1=\epsilon,\qquad u'_2-u_2=\tau' z .
```

Consequently

```math
 \boxed{\quad \epsilon=u'_1-u_1,\qquad
 y=\frac{u'_1-u_1}{\tau'},\qquad
 z=\frac{u'_2-u_2}{\tau'} .\quad}
```

Recover the original state by the known inverse flow from the identified crossing. No comparison across different experimental runs or resets is needed.

On compact patches $`y`$ is bounded above and bounded away from zero, and $`|z|`$ is bounded. An error of at most $`\delta`$ in the recovered base coordinates gives errors $`O(\delta/|\epsilon|)`$ in $`y,z`$ whenever $`\delta`$ is sufficiently small compared with $`|\epsilon|`$. Smooth compact embeddings have Lipschitz inverses on their images, by the local lower derivative bound near the diagonal and compactness off it. Thus the same order suffices for recovering the discrete sheet label in a local trivialization from perturbed delay vectors, using a nearest feasible vector on the compact model. The gap between distinct lifts over a point has a positive uniform lower bound by compactness and local injectivity. This estimate treats timing separately and assumes the specified trigger. Conversely at a fixed crossing and amplitude all post-push vectors differ by at most $`O(|\epsilon|)`$ by smoothness and equality at zero. Worst-case accuracy on the scale of the displacement is genuinely needed. An arbitrarily weak test offers no fixed noise tolerance.

## A bound independent of this design

Keep any of the original coordinated angle placements of the seven-sheet pair with strictly increasing corrected phase. The assignment of the physical azimuth itself, not just its cosine, is common to all lifts. Assume as before that each attractor and the common regular attractor are connected, and that the regular flow has a dense forward orbit with dense tails. These properties hold for both examples. There is no need to put the two systems in separate regions for the following result.

For every passive base history with a regular lift having dense forward tails, a sequence of **at most thirteen** arbitrarily small horizontal pushes identifies all fourteen candidates in one run. This applies almost surely for the full-support ergodic laws obtained from the regular flow. The times may depend on the passive record and the known models. Unlike the preceding theorem, this bound uses prescribed amplitudes.

### Why different candidates have different response histories

For an infinitesimal push in $`X`$ the instantaneous derivative is

```math
  \partial_X h=\frac{1-h^2}{R},\qquad R=\sqrt{X^2+Y^2}.
```

If two candidates agree in this derivative at all future times on the undisturbed orbit, their radii agree there, first away from the angular extrema and then everywhere by continuity. Represent both candidates using fixed labels in a common regular frame. Under time evolution their labels remain constant in the moving frame. Density gives equality of the two radius functions for **every** regular frame. Changing the frame by deck transformations gives this equality for the entire simultaneous orbit of the label pair.

For two different points of the Fano plane the orbit contains every ordered pair of distinct points, since two distinct nonzero binary vectors are independent. The same holds for two different lines. For a point and a line the orbit is all incident pairs or all nonincident pairs. Both bipartite graphs are connected. Any two points have a common incident line and also a common avoiding line, and every line has neighbors. Thus in every case equality forces the radius to be the same on all seven sheets within at least one system at every base point.

On that system equality of the azimuth and radius would leave only height to distinguish the seven states. Ordering by height gives seven globally continuous disjoint sections, by local triviality and absence of ties. Their images split the attractor into disjoint nonempty relatively open pieces, contradicting connectedness. This proves pairwise separation of the response histories. The argument works after any waiting time because the orbit has dense tails.

### Why a finite sequence works without resets

Begin with one block of fourteen candidates. As long as a block contains two candidates, choose a later time when their undisturbed response derivatives differ and refine the partition by all response derivatives at that time. Each step adds at least one block. After at most thirteen times every pair is separated. All these times can be planned before any push, using the recovered base state and the list of lifts.

Use a displacement vector $`a=(a_1,\ldots,a_j)`$ of amplitudes at those times. For each pair take the difference between the two readings immediately after a selected separating push. At zero this smooth scalar function vanishes. Its partial derivative in that push amplitude is nonzero, regardless of the earlier times. Choose a vector $`v`$ outside the finite union of the kernels of these differentials, with all coordinates positive if desired. With $`a=\epsilon v`$ every difference is nonzero for all sufficiently small positive $`\epsilon`$. There are only finitely many times, so all perturbed paths stay within the coordinate neighborhoods needed up to the last test for sufficiently small amplitudes. Compare the observed post-push values with the precomputed fourteen predictions. The proof does not claim that thirteen is optimal for arbitrary placements.

## Context and checks

The [seven-sheet construction](frontier-plykin.md) supplies the dynamical and topological input. [The finite checker](../research/frontier/kick.py) verifies the point and line orbit argument, the exact inverse on coincident horizontal positions, and the separation calculation with rational arithmetic. The collar realization, uniform bounds and dense-orbit argument are geometric proofs.

Universal inputs and separation of states have a substantial history in nonlinear control. See [Wang and Sontag on observability and universal inputs](https://sontaglab.org/FTPDIR/orders_ioequations_state_space_dimensions_wang_sontag_reprint_siam1995.pdf) and [Sontag on numbers of experiments for analytic systems](https://arxiv.org/abs/math/0111135). Here the accessible measurement and pulse are fixed ambient formulas. The one-pulse theorem uses a designed placement preserving every passive reading. The second theorem quantifies over placements with the stated common angle. [Other allowed actuators](frontier-pulses.md) can have very different exact thresholds.
