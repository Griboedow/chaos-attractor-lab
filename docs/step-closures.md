# Switch obstructions and symbolic dynamics in numerical iterations

[Portrait register](attraction-audit.md#case-index) · [RK23](rk23-controller/manuscript.md) · [RK45](rk45-controller/manuscript.md) · [Missing predecessors](#why-deterministic-equality-fails) · [Sinkhorn shifts](#binary-shifts-in-both-positive-matrices) · [The remote two-cycle](#the-two-positive-sinkhorn-matrices) · [278-step orbit](#the-278-step-phase-slip)

## Runge–Kutta controllers

**Theorem.** For RK23 Cases 381 and 883 and RK45 Cases 335 and 448, every nonzero oscillator state and positive proposed step eventually enter a compact block given by the same normalized inequalities. Entry is uniform on compact subsets of this punctured domain. The full state then stays strictly inside the block. Each of the four archived portrait starts already lies in its interior. In normalized coordinates the eventual bounds include

```math
2\cdot10^{-6}<\|y\|_P<10,\qquad 0.1\lt h<1000.
```

No orbit in this domain can converge to a point or a two-cycle. In fact **every limit set has at least three points**. These assertions also hold allowing either decision at exact equality of the error with one.

There is a compact core that attracts every compact subset of this domain. The core is invariant with equality for the closed relation allowing both decisions. The implemented strict acceptance convention sends this core into itself. In each case **some points have no deterministic predecessor in the core**. No compact set attracting all compact subsets of this punctured domain can satisfy deterministic equality. The estimates do not establish positive entropy or identify the plotted components.

### The trial and its error

Use the parameters read as exact binary64 rationals from the [RK23](../results/rk23-controller/oscillator/render/analysis.json) and [RK45](../results/rk45-controller/oscillator/render/analysis.json) records. Use the exact Runge–Kutta coefficients. The proof covers safety and minimum rejection factors 0.9 and 0.2 both as decimals and lifted binary64 values. The autonomous real recurrence omits a clock and endpoint clipping.

Write $`y=(q,p)`$ for the oscillator state divided by absolute tolerance, $`A(q,p)=(p,-q-2\zeta p)`$, and set

```math
P=\begin{pmatrix}1&\zeta\\\zeta&1\end{pmatrix},
\qquad r=\sqrt{y^T P y},\qquad
\lambda=-\zeta+i\sqrt{1-\zeta^2}.
```

At trial size $`s`$ put $`v=R(sA)y`$, $`e=E(sA)y`$. Let $`c`$ denote the exponent denominator in the controller.

```math
\begin{array}{c|c|c|c}
 & c & R(z) & E(z)\\ \hline
\mathrm{RK23} &3&1+z+z^2/2+z^3/6 & z^3(1+z)/48\\
\mathrm{RK45} &5&\sum_{j=0}^5z^j/j!+z^6/600 & z^5(5z^2-39z+97)/120000
\end{array}
```

The trial error and the next proposal after acceptance are

```math
w^2=\frac12\sum_{i=1}^{2}
\left(\frac{e_i}{1+\rho\max(|y_i|,|v_i|)}\right)^2,
\qquad h'=s\min(L,\sigma w^{-1/c}).
```

The first trial uses the proposed $`h`$. Acceptance is at $`w<1`$, and $`L=10`$ for immediate acceptance or $`L=1`$ after rejections. Rejection multiplies the trial size by $`\max(\eta,\sigma w^{-1/c})`$ and retries from the **same** state. Here $`\sigma\ge0.9`$ and $`\eta\ge0.2`$ are the two factors above. Use the limiting value at zero error.

Write $`R_s=|R(s\lambda)|`$, $`E_s=|E(s\lambda)|`$. Direct multiplication, or the complex coordinate $`q-i(p+\zeta q)/\sqrt{1-\zeta^2}`$, gives $`r'=R_s r`$ at acceptance and $`\|e\|_P=E_s r`$. Since $`\zeta<0.96`$ and $`\rho<10^{-5}`$, the eigenvalues $`1\pm\zeta`$ of $`P`$ imply

```math
w\le 4 E_s r,\qquad
E_s r\le 2+10^{-4}\max(r,r')\quad\text{if accepted}.
```

Indeed $`w\le\|e\|_2/\sqrt2`$, and acceptance gives $`\|e\|_2\le\sqrt2(1+\rho\max(\|y\|_2,\|v\|_2))`$. Every retry loop terminates, uniformly on compact sets, since trial size decreases geometrically and $`E_s\to0`$.

### Polynomial certificates

For the four settings the following inequalities hold with $`H=2`$ for RK23 and $`H=33/10`$ for RK45.

```math
\begin{aligned}
R_s&<1 && (0\lt s\le H), & R_s&<4 E_s && (s\ge H),\\
R_s&>12 && (s\ge5), & R_s&>1/50 && (s\ge0),\\
R_s&>\tfrac32(s/10)^3 && (0\le s\le5).
\end{aligned}
```

To verify, square both sides, form the difference in the positive direction and divide the first difference by $`s`$. The [verifier](../research/closures/steps_runge_kutta.py) checks a positive left endpoint and zero real roots on each stated closed interval by exact rational polynomial arithmetic. It uses $`\lambda^2=-1-2\zeta\lambda`$ and $`|a+b\lambda|^2=a^2-2\zeta ab+b^2`$ for real $`a,b`$.

### A lower bound that includes the proposal

The key quantity is

```math
V=r\min\{1,(h/10)^3\}.
```

For every accepted update, including any preceding rejections,

```math
V'\ge\min\{1.08 V,\ 2.4\cdot10^{-6}\}.
```

For $`s\ge5`$, use $`h'\ge0.9s`$ and $`12(0.45)^3>1.08`$. Now let $`s<5`$. Write $`B(t)=(1+t)/48`$ for RK23 and $`B(t)=(5t^2+39t+97)/120000`$ for RK45, so $`E_t\le t^c B(t)`$.

- With no rejection, $`h=s`$. If $`h'\ge10`$, the last polynomial inequality gives $`V'>1.5V`$. If $`h'<10`$ and the tenfold cap applies, $`V'=1000 R_s V`$. Otherwise $`r(h')^c\ge0.9^c/(4B(5))`$, so $`r(h')^3\ge0.9^c/(4B(5)10^{c-3})>0.12`$.
- After any rejection, the immediately preceding rejected size $`t`$ satisfies $`t\le5s<25`$. Since $`s\ge0.9t w(t)^{-1/c}`$, we have $`rs^c\ge0.9^c/(4B(25))`$. Now $`0.9s\le h'\le s<5`$, hence $`r(h')^3\ge0.9^{c+3}/(4B(25)5^{c-3})>0.12`$.

In the last alternatives $`V'=R_s r(h')^3/1000>2.4\cdot10^{-6}`$, as required. Thus every compact family in the punctured domain eventually has $`V>2\cdot10^{-6}`$ permanently. A bound on the solution alone would leave open an excursion to zero followed by runaway proposed steps.

### The strict block

Use the closed conditions $`r\le10`$, $`V\ge2\cdot10^{-6}`$, $`0.1\le h\le1000`$ to define $`D`$. For $`s\ge H`$, acceptance implies $`r'<8+0.0004\max(r,r')`$. For smaller steps the radius strictly decreases. This gives strict preservation of $`r\le10`$ and a uniform upper radius bound $`M`$ for all orbits starting in any given compact family.

To see uniform entry below 10, choose $`d>0`$ so small that $`4M s^c B(s)<(0.9/2)^c`$ on $`0\lt s\le d`$. Such trials are accepted immediately, with at least doubling of a fresh proposal. A reduced trial after rejection exceeds $`0.2d`$. These facts and $`h'\ge0.9s`$ bound all accepted sizes below by a positive constant depending on $`d`$ and the initial lower proposal. While $`r\ge10`$, small steps therefore have a uniform contraction factor by compactness, and steps above $`H`$ contract by a factor at most 0.801.

Once $`r\le10`$, trials through 0.8 are accepted and fresh proposals through 0.12 at least double, by substituting those endpoints in $`40s^c B(s)`$. After a rejection the accepted trial exceeds 0.16. Thus $`h>0.1`$ eventually and strictly persists. Finally for $`s\ge100`$ use $`E_s\ge s^3(s-1)/48`$ or $`E_s\ge s^7/24000`$ respectively. The second follows by expanding the squared modulus of the quadratic factor, whose coefficients in $`s`$ are positive. As soon as both radius bounds hold, such trials violate $`E_s r\le2.001`$. Hence $`h'<1000`$. This proves strict trapping and uniform entry. The verifier checks each portrait start using $`0<\log h<2`$ and $`0.01\lt r<10`$.

### What the hard threshold changes

On $`D`$ allow acceptance or rejection at $`w=1`$. This relation $`T`$ has compact graph. The number of trials is uniformly bounded, and for each number of rejections the defining inequalities are closed and the output continuous on that branch. Its images $`T^n(D)`$ are nested nonempty compact sets. Their intersection $`K`$ attracts the block uniformly by compactness. Also $`T(K)=K`$ because the predecessor sets of any point of $`K`$ intersect every stage in nested nonempty compact sets. For the deterministic map $`F`$, this proves $`F(K)\subseteq K`$ and uniform attraction on compact subsets of the punctured domain. The inclusion is strict, as shown below.

At zero solution the unrestricted proposal grows tenfold at every update. The exclusion of zero in this result is essential.

### Why deterministic equality fails

**Theorem.** In all four cases, $`F(K)\subsetneq K`$. In fact no compact set $`C`$ in the punctured domain satisfies both $`F(C)=C`$ and uniform attraction of every compact subset of that domain. This is a global obstruction. It does not exclude strict local attractors with smaller basins.

A missing predecessor matters only if its output must be retained. We prove both requirements. Write $`X=(y,s)`$ for a state at the very first trial with $`w=1`$, and $`Y=R(sA)y`$. The accepted output would be $`Z=(Y,\sigma s)`$. The deterministic rule rejects that trial.

The [interval verifier](../research/closures/steps_threshold.py) proves the existence of the following switch states, with two versions of the safety factors as above. The table shows approximate locations of the **inputs** $`X`$. The records provide numerical seeds, with all decisions checked again in interval arithmetic.

| Case and record | $`q`$ | $`p`$ | $`s`$ | Block length | Proposal floor $`f`$ | Ratio floor $`l`$ |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| [381](../records/steps-switch-381.json) | 0.708404 | −0.762583 | 3.279400 | 10 | 0.5 | 2/16 |
| [883](../records/steps-switch-883.json) | 0.328023 | −0.361810 | 4.078878 | 21 | 0.8 | 3/16 |
| [335](../records/steps-switch-335.json) | 0.259409 | −0.962520 | 3.936833 | 74 | 1.2 | 4/16 |
| [448](../records/steps-switch-448.json) | −0.534868 | 0.312280 | 3.515090 | 33 | 1.2 | 5/16 |

#### Histories reaching the switch

For each case, there is an infinite past of deterministic updates in $`D`$ ending at $`X`$. Moreover we can vary the terminal squared error continuously to $`1-\delta`$ for all sufficiently small $`\delta\ge0`$ while retaining such a past. Here are the details of the certificate.

Use paths indexed by blocks $`j\le0`$, with positions $`i=0,\ldots,m`$ in each block of length $`m`$. The first two rows of an invertible stored frame $`L`$ are $`L_s`$ and the remaining row is $`L_u`$. The residual $`g_\delta`$ contains three boundary equations per block. The first two are $`L_s(x_{j,0}-x_{j-1,m})`$. The third is $`L_u(x_{j,m}-x_{j+1,0})`$ for negative $`j`$, replaced by $`w(x_{0,m})^2-1+\delta`$ for the last block. The other equations are $`x_{j,i}-F(x_{j,i-1})`$ for $`1\le i\le m`$. Zero residual matches the duplicate endpoints and realizes the required past.

The centers $`p`$ consist of an indefinitely repeated block followed by seventeen blocks leading to the switch. Five initial copies and twelve blocks from the record seed the latter part. Finite approximate corrections improve the centers. They are subsequently checked as exact dyadics, including the exceptional join to the repeating past. Use the supremum of component magnitudes on bounded paths. On residuals let $`\|\cdot\|_*`$ multiply interior entries by $`W=256`$ before taking that supremum. Put $`\epsilon=2^{-51}`$.

For each block take the matrix of its residual slopes with respect to its own variables, using dyadic midpoints of the slope enclosures at the center. The verifier encloses the exact inverse by Arb and uses these inverses as a block diagonal operator $`B`$. It establishes

```math
\begin{aligned}
\|g_0(p)\|_* &<\epsilon/4,\qquad
\epsilon\|B\|_{*\to\infty}<10^{-13},\\
\|I-D_{\mathrm{own}}g_\delta(x)B\|_{*\to *}&<1/4,\qquad
\|D_{\mathrm{other}}g_\delta(x)B\|_{*\to *}<1/4.
\end{aligned}
```

Here the first derivative term uses variables from the output block only. In each block $`j`$, take $`x`$ within $`\epsilon\|B_j\|_{*\to\infty}`$ of its center. The script bounds the weighted absolute row sum of the change in local slopes from the midpoint matrix, multiplied by $`\|B_j\|_{*\to\infty}`$. All preterminal acceptance decisions and caps are strict on these boxes. At absolute values and maxima, interval slopes include each active branch. The resulting bounds apply along line segments by absolute continuity. The derivative from other blocks uses $`L_s`$ on the previous final point or $`L_u`$ on the next initial point, never both in a single row. The script tests the corresponding weighted row sums after multiplication by the supplying inverse. It also checks that the larger boxes of radius $`10^{-13}`$ are in $`D`$ via $`1\lt h<10`$ and $`10^{-5}\lt r^2<100`$.

Consequently $`v\mapsto v-g_\delta(p+Bv)`$ is a contraction with factor below $`1/2`$ on $`\|v\|_*\le\epsilon`$. It maps that ball into itself whenever $`0\le\delta\le\epsilon/4`$. Its fixed point varies continuously with $`\delta`$, by the same uniform contraction estimate. This proves the claimed histories. In particular $`X\in K`$ and $`Z\in T(K)=K`$.

#### Why no other step can produce the same output

First, every proposal and every accepted size on $`K`$ is at least the floor $`f`$ in the table. Use $`r\le M=10`$ except for Case 883. In that case the rational polynomial verifier strengthens the first two bounds to $`R_s<1`$ through $`s=2.4`$ for $`s>0`$, and $`R_s<2.4 E_s`$ thereafter. Thus $`M=5`$ suffices on $`K`$ by uniform absorption and $`T(K)=K`$.

For $`s\le5f`$ the same verifier proves $`E_s\le b s^c`$ for $`b=0.08,0.065,0.005,0.005`$ in table order, with $`4 M b f^c<0.9^c`$. Thus $`s\sigma w^{-1/c}`$ exceeds $`f`$ there. A rejection either starts above $`5f`$ and retains at least a fifth of its size, or uses this latter bound. A trial at or below $`f`$ must be accepted. A proposal at least $`f`$ therefore retains that floor, both immediately and after retries. A smaller proposal increases by a factor uniformly above one until it reaches the floor. Uniform entry from $`K`$ proves the assertion.

If a deterministic update produced $`Z`$ at accepted size $`ts`$, then $`t<1`$ since its growth factor is strictly above $`\sigma`$. The verifier checks $`ls\lt f`$, so $`t>l`$. Invertibility forces the incoming solution to be $`y_t=R(tsA)^{-1}Y`$. The output growth formula implies

```math
\sigma s\le ts\,\sigma w(y_t,ts)^{-1/c},
\qquad \frac{w(y_t,ts)^2}{t^{2c}}\le1 .
```

But the last quotient is **strictly above one** for $`l\le t<1`$. To check this, write $`R(tsA)=aI+bA`$, $`d=a^2-2\zeta ab+b^2`$. Then

```math
y_t=\frac{N}{d},\quad
N=((a-2\zeta b)I-bA)Y,\quad
J=t^{-c}E(tsA)N.
```

All numerators here are polynomials in $`t`$. The verifier evaluates

```math
\sum_{i=1}^{2}
\left(\frac{J_i}{d+\rho\max(|N_i|,d|Y_i|)}\right)^2 -2
```

on a subdivision of $`[l,1]`$, recentering each polynomial at the subinterval midpoint. It verifies either strict positivity or a strictly negative slope on each piece for all terminal states in the certified enclosure. At $`t=1`$ the expression is exactly zero for the proved switch state. Proceeding right to left proves positivity everywhere else. This contradicts the required growth inequality, even if a cap was used. Therefore $`Z\notin F(K)`$.

Finally suppose a compact $`C`$ satisfied both requirements of the theorem. Uniform entry from $`C`$ and $`F(C)=C`$ imply $`C\subseteq D`$, hence $`C\subseteq K`$. For every sufficiently small positive $`\delta`$ the terminal state in the construction is accepted immediately. Its output has arbitrarily long deterministic histories from $`D`$, so uniform attraction from $`D`$ puts that output in $`C`$. As $`\delta`$ decreases to zero the outputs tend to $`Z`$. Compactness gives $`Z\in C`$, contradicting $`F(C)\subseteq F(K)`$. This proves the obstruction.

### No one- or two-point limit set

A two-step return of a nonzero solution with accepted sizes $`s,t`$ requires

```math
R(s\lambda)R(t\lambda)-1=f(s,t)+g(s,t)\lambda=0.
```

Thus both rational polynomials $`f,g`$ vanish. The diagonal greatest common divisor in each case is $`s`$ after monic normalization, excluding equal positive sizes. The resultant eliminating $`t`$ has the following positive real roots, counting distinct roots. Each entry $`j`$ means exactly one root strictly between $`j/1000`$ and $`(j+1)/1000`$. The verifier isolates all positive roots by exact rational intervals.

| Case | Cells |
| --- | --- |
| 381 | 1138, 1727, 2843, 3426 |
| 883 | None |
| 335 | 1262, 3115, 3554 |
| 448 | None |

By symmetry both sizes are on this list. Suppose $`s\lt t`$. The smaller accepted size cannot have followed a rejection, since then its next proposal would be at most $`s`$. Its incoming proposal must therefore equal $`s`$, so $`s\ge0.9t`$ from the preceding larger step. Every two distinct positive roots violate that ratio. This also excludes fixed points by repetition. The limit set of any orbit has an outgoing edge at every point by subsequence extraction in the compact graph. A set of one or two points would contain a cycle of length at most two, a contradiction.

### Reproduction

Use Python 3.12 with SymPy and python-flint 0.9.0.

```sh
python research/closures/steps_runge_kutta.py
python research/closures/steps_threshold.py
```

## The two positive Sinkhorn matrices

For the **exact inputs of Cases 150 and 987**, the [unequal-rate iteration](sinkhorn-unequal-rates.md#map-and-input-design) has exactly one least-period-two orbit in each case. Both are saddles with two expanding directions. Neither can belong to **any** compact attracting set. This differs from the [sparse integer example](sinkhorn-phase-slip-marker.md#exact-exclusion-of-a-distinct-period-two-orbit), where the least-period-two orbit disappears.

| Case | Lower column coordinate | Upper column coordinate |
| --- | ---: | ---: |
| 150 | −87.023562 | 81.458774 |
| 987 | −218.715196 | 215.808946 |

Values are shown within 0.000001. The [verifier](../research/closures/steps_sinkhorn.py) lifts the binary64 log kernels and rates in the [original record](../results/sinkhorn-unequal-rates/selected-100m/3x2-rows0000.json) to dyadic rationals and forms the marginals in real arithmetic.

### Reduction to two column coordinates

Use $`u=(x,z)`$ for the anchored row coordinates and $`y`$ for the column coordinate. Set $`\alpha=1+a`$ and $`\beta=1+b`$ for the row and column rates, respectively. Write $`p_i=K_{i1}/(K_{i0}+K_{i1})`$ and $`C=\log(\sum_i K_{i1}/\sum_i K_{i0})`$.

```math
\begin{aligned}
H_i(y)&=\log(1-p_i+p_i e^y),\qquad
F(y)=(H_0-H_1,H_0-H_2),\\
G(x,z)&=C+\log\frac{K_{00}+K_{10}e^x+K_{20}e^z}{K_{01}+K_{11}e^x+K_{21}e^z},\\
u'&=-a u+\alpha F(y),\qquad y'=-b y+\beta G(u').
\end{aligned}
```

Since $`p_1\lt p_0\lt p_2`$, $`F_1`$ increases and $`F_2`$ decreases. The same row ordering makes $`G_x>0>G_z`$. In particular, $`F_1'-F_2'=H_2'-H_1'<1`$ and $`G_x,-G_z`$ are differences of probabilities, each less than one. Hence $`0<(G\circ F)'<1`$, with $`G(F(0))=0`$. This also proves uniqueness of the fixed point.

If the two $`y`$ coordinates coincide, the rows coincide because $`a>1`$. Otherwise order them $`y_0\lt y_1`$ and define $`c=1/(\alpha-2)`$, $`d=\beta/(2-\beta)`$, so $`9\lt c<51`$ and $`8\lt d<20`$. Solving the two linear recursions around a pair gives

```math
\begin{aligned}
u_j&=F(y_j)+c(F(y_j)-F(y_{1-j})),\\
y_j&=G(u_j)+\tfrac{d-1}{2}(G(u_j)-G(u_{1-j})).
\end{aligned}
```

These equations are equivalent to closing the orbit. Put $`G_j=G(u_j)`$. Then $`G_1-G_0=(y_1-y_0)/d>0`$. Since $`y_0\lt G_0\lt G(F(y_0))`$ and $`y_1>G_1>G(F(y_1))`$, the two coordinates straddle zero.

### Every pair is remote

Let $`\delta=y_1-y_0`$. If both coordinates have modulus at most one, the interval tests on $`[-1,1]`$ give $`F_1',-F_2'>1/8`$ and $`(d/dt)G(t,-t)>1/4`$. Each row coordinate has modulus greater than $`c\delta/8>\delta`$, with signs $`(+,-)`$ at the upper state and reversed at the lower state. Integrating between $`\pm\min(\delta,1)`$ gives $`G_1-G_0>\min(\delta,1)/2\ge\delta/4`$, impossible. The script checks the slopes on 256 closed subintervals.

At least one coordinate therefore has modulus greater than one. With $`s=\pm1`$ the verifier checks

```math
sc F_1(s)>4,\qquad -sc F_2(s)>3,\qquad sG(4s,-3s)>3.
```

The two column coordinates straddle zero, so the first two bounds apply to the respective magnitudes of $`c(F(y_1)-F(y_0))`$. Therefore $`G_1>3`$ and $`G_0<-3`$. Substitution gives $`y_1>24`$ and $`y_0<-24`$. Each $`G_j`$ lies between the extreme $`\ell_i=C+\log(K_{i0}/K_{i1})`$, in $`(-13,13)`$, so $`|y_j|<260`$.

Conversely, using the displayed pair equations to update $`(y_0,y_1)`$ defines a continuous self-map of $`[-260,-24]\times[24,260]`$. Indeed, these estimates already hold on that entire rectangle. Both row coordinates at each end have modulus above 50, as checked from $`c(F(24)-F(-24))`$.

### Contraction and instability

The verifier obtains the following bounds in the max norm.

- For $`|y|\ge23`$, $`\|DF(y)\|<0.001`$. Each $`H_i'`$ differs from its limiting value by at most $`e^{-23}`$ times the odds $`p_i/(1-p_i)`$ at the negative end or their reciprocal at the positive end. Using $`e^{-24}`$ instead gives a bound below $`10^{-6}`$ for the error in the value of $`F_1`$ from its limit at either end by $`\log(1+t)\le t`$.
- For $`x,z`$ of opposite signs with both magnitudes at least 49, $`\|DG\|<10^{-12}`$. In either column the row with positive exponent dominates. Relative to that row $`i`$, the remaining weights are bounded by $`(K_{0j}e^{-49}+K_{3-i,j}e^{-98})/K_{ij}`$. Twice the sum over columns bounds the gradient norm. The sum itself bounds the error in $`G`$ from $`\ell_i`$.

The pair self-map consequently has Lipschitz bound $`d(1+2c)\,10^{-3}10^{-12}<10^{-10}`$. Its unique fixed pair gives the sole least-period-two orbit. Replacing $`G_0,G_1`$ in the column equations by $`\ell_2,\ell_1`$ changes the result by less than $`10^{-9}`$, giving the table.

In the original three-dimensional map, the Jacobian at each point differs from $`\mathrm{diag}(-a,-a,-b)`$ in max row-sum norm by less than 0.0031, directly by the chain rule. As $`1.019\lt a<1.11`$ and $`0\lt b<0.901`$, the return derivative differs from $`\mathrm{diag}(a^2,a^2,b^2)`$ by less than 0.01. Gershgorin separation gives exactly two multipliers outside and one inside the unit circle.

### Escaping states accumulate on the pair

A saddle may belong to a larger attracting set. Here this possibility is excluded by an escape argument.

Let $`m,M`$ be the lower and upper limiting values of $`F_1`$. The two-step row formula gives

```math
x''\ge a^2 x+\alpha(m-aM),\qquad
U=\frac{aM-m}{\alpha-2}.
```

Consequently $`x>U`$ forces escape, by geometric growth of $`x-U`$ every other step. The upper phase of the pair has $`x`$ within $`(1+2c)10^{-6}<0.001`$ of $`U`$.

For an arbitrary positive even length $`N`$, follow the reference pair starting in its upper phase. Prescribe initial column perturbation zero and terminal row perturbation $`(0.001,0)`$. Write deviations as $`e_t`$ in the rows and $`v_t`$ in the column. With the reference states denoted by bars, solve the remaining equations simultaneously.

```math
\begin{aligned}
e_t&=\big(\alpha[F(\bar y_t+v_t)-F(\bar y_t)]-e_{t+1}\big)/a,\\
v_{t+1}&=-b v_t+\beta[G(\bar u_{t+1}+e_{t+1})-G(\bar u_{t+1})].
\end{aligned}
```

Use the maximum over all times of the component max norms weighted by $`1.01^{N-t}`$ at time $`t`$. On the closed ball of radius 0.01 the tail derivative bounds apply throughout. Updating all right sides simultaneously and retaining the two prescribed values has Lipschitz constant at most

```math
\max\{(1.01+0.001\alpha)/a,\ b/1.01+10^{-12}\beta\}<1.
```

It maps the ball into itself since the unprescribed outputs vanish at zero and the prescribed magnitudes are at most 0.001. Its fixed point supplies a genuine orbit with initial error at most $`0.01/1.01^N`$ that escapes after the terminal displacement. Thus the upper phase has escaping states arbitrarily close. Invariance would require a compact attracting set containing either phase to contain both, contradicting neighborhood attraction.

## Higher returns

The exact same positive kernels admit the following certified periodic saddles. Each listed period has at least one such orbit, without a completeness claim at higher periods.

| Case | One expanding multiplier | Two expanding multipliers |
| --- | --- | --- |
| 150 | 8, 12 | 4, 6, 40, 80 |
| 987 | | 24, 28, 40, 76 |

For each seed the verifier refines a dyadic point $`p`$ by Newton steps. For period $`n`$ set $`R=T^n-I`$, $`r=2^{-(4n+80)}`$, $`X=p+[-r,r]^3`$. With a fixed dyadic approximate inverse $`B`$, it then checks

```math
\|I-BDR(X)\|_\infty<1/4,\qquad \|BR(p)\|_\infty\lt r/4.
```

These interval bounds make $`x\mapsto x-BR(x)`$ a strict self-contraction on $`X`$ and imply $`B`$ invertible. Every proper divisor is excluded by an interval coordinate difference. For the characteristic polynomial $`P`$ of the return derivative, write $`(1-s)^3P((1+s)/(1-s))=\sum_{j=0}^3a_j s^j`$. The Routh test counts sign changes in $`a_3,a_2,(a_2a_1-a_3a_0)/a_2,a_0`$. The script certifies all four signs strictly. Thus there are no unit multipliers, including $`-1`$, and the count is precisely the number outside the unit circle. This gives saddle orbits in the same maps as the portraits. Their membership in the pictured bands remains open.

## Binary shifts in both positive matrices

**Theorem.** For each of the two positive kernels there is a compact Cantor set $`\Lambda`$ on which the indicated iterate of the real map $`T`$ is topologically conjugate to the full two-sided binary shift. Both sets are uniformly hyperbolic, with two expanding dimensions and one contracting dimension. The all-zero code is a point of the corresponding certified 40-cycle.

| Case | Iterate $`N`$ | Lower bound on entropy per update | Reproduction inputs |
| --- | ---: | --- | --- |
| 150 | 2,960 | $`\log(2)/2960`$ | [Two paths and frame](../records/steps-150.json) |
| 987 | 1,520 | $`\log(2)/1520`$ | [Two paths and frame](../records/steps-987.json) |

The per-update statement concerns the compact invariant set $`K=\bigcup_{i=0}^{N-1}T^i\Lambda`$. The shift embeds genuine chaotic dynamics into the archived equations. **This particular invariant set does not attract a neighborhood.** A larger attracting set could contain it. These results do not prove that the sampled orbit is dense or that it even has two positive asymptotic exponents.

### Two paths and one matching rule

The [verifier](../research/closures/steps_shadow.py) uses two approximate paths $`p^A,p^B`$ of length $`N`$ with endpoints indexed 0 and $`N`$. The first repeats a period-40 orbit. The second follows it, takes an excursion, then comes back. The seeds came from numerical close returns, with long periodic tails added before refinement. Their origin and the accuracy of the floating-point refinement are immaterial to the proof tests. The verifier checks the final binary64 centers as **exact dyadics**. At some common time their distance in max norm exceeds $`1/5`$. Every state of path A lies within $`\epsilon=2^{-34}`$ of the corresponding point enclosed by the period-40 certificate.

Given **any** word $`\omega\in\{A,B\}^{\mathbb Z}`$, let $`p_j=p^{\omega_j}`$. Seek actual paths $`z_{j,i}\in\mathbb R^3`$ with $`j\in\mathbb Z`$ and $`0\le i\le N`$. The two copies of a joining endpoint are separate unknowns. The frame $`L`$ is the stored integer matrix divided by $`2^{23}`$, with first row $`L_s`$ and last two rows $`L_u`$. Its determinant is checked to be nonzero. Use the residual

```math
\begin{aligned}
g_{j,0}(z)&=\big(L_s(z_{j,0}-z_{j-1,N}),\,
                 L_u(z_{j,N}-z_{j+1,0})\big),\\
g_{j,i}(z)&=z_{j,i}-T(z_{j,i-1}),\qquad 1\le i\le N.
\end{aligned}
```

The zero equations match all three coordinates at every join. Splitting the conditions puts the incoming stable coordinate and outgoing unstable coordinates in one finite linear solve. No spectral assumption on the frame is needed.

Use the supremum of component magnitudes on bounded paths. On bounded residuals use the same norm with entries at $`i>0`$ multiplied by $`W=1024`$. Denote the latter norm by $`\|\cdot\|_*`$. The verifier checks

```math
\|g(p)\|_*<\epsilon/4
```

by testing both paths and every ordered pair of neighboring endpoints. The goal is to correct all joins at once, including for nonperiodic words.

### A finite certificate uniform over words

At internal steps replace $`DT(p_{j,i})`$ by an integer matrix divided by $`2^{23}`$. Arb encloses the discrepancy of each entry strictly below $`2^{-23}`$. Leave the identity and frame terms unchanged. Call the resulting operator $`D`$. Write $`D=D_0+D_1`$ where $`D_0`$ contains only variables from the same block as the output. The other terms $`D_1`$ use one neighboring block per boundary row. Let $`B`$ act separately on each block by one of two square matrices. A floating sparse solve suggests each matrix, then it is rounded to a dyadic matrix with denominator $`2^{25}`$.

The following are exact tests of absolute row sums. The stars indicate residual norms, while the unmarked output uses the path norm.

```math
\begin{aligned}
\|B\|_{*\to\infty}&\le100,\\
\|(I-D_0 B)_{\mathrm{internal}}\|_{*\to *}&<1/3,\\
\|(I-D_0 B)_{\mathrm{boundary}}\|_{*\to *}&<1/12,\\
\|D_1 B\|_{*\to *}&<1/4 .
\end{aligned}
```

For the last bound the test multiplies the first row of $`L`$ by the **last** three rows of each candidate inverse and the other two rows by its **first** three rows. This covers either neighboring path independently. In particular $`\|I-DB\|_{*\to *}<1/3`$.

The verifier forms these products as signed 64-bit integers in chunks of at most 64 columns. Its entry bounds 400 and 10 on the unscaled dyadic values of the preconditioner and local derivatives respectively imply an integer product sum of magnitude at most $`(31\cdot400+1)2^{48}<2^{63}`$ for each entry, including the identity. Before weighted summation it bounds each absolute residual entry by $`2^{48}`$, allowing up to $`256\cdot 2^{48}`$ only for transferred internal inputs. The largest possible partial sum, including the preceding checked chunks, is bounded by

```math
(1024+3\cdot1024+64\cdot256)2^{48}<2^{63}.
```

The inverse row sums themselves use at most 10,000 entries of magnitude below $`400\cdot2^{25}`$ with only three columns weighted by 1,024. Hence no integer norm comparison can wrap. The printed decimal summaries are not used in acceptance.

### Nonlinear correction

The max-norm Lipschitz bound 45 for $`DT`$ follows from the model directly. Each $`F_i`$ has derivative bounded by one and second derivative bounded by $`1/4`$, by the logistic formulas. Each logarithm of a weighted exponential sum in $`G`$ has gradient norm at most one as a linear functional, and Hessian norm at most one as a bilinear form. Indeed the latter is a covariance of two variables with values in $`[-1,1]`$ for unit direction vectors. Thus both bounds for the difference $`G`$ are at most two. The row update has first and second derivative bounds 3.25 and 0.55. For the column update use $`\beta(2\cdot3.25^2+2\cdot0.55)<45`$.

On paths within $`100\epsilon`$ of their centers, each unweighted internal derivative row therefore differs from the rounded row by at most $`3\cdot2^{-23}+45\cdot100\epsilon<10^{-6}`$. Consequently

```math
\|I-Dg(z)B\|_{*\to *}
<1/3+1024\cdot100\cdot10^{-6}<1/2.
```

Here $`Dg(z)`$ denotes the exact derivative of the residual. The map $`v\mapsto v-g(p+Bv)`$ is a strict contraction of the closed residual ball of radius $`\epsilon`$ into itself. Its fixed point yields a genuine bi-infinite orbit within $`100\epsilon`$ of the chosen paths. All estimates hold on bounded sequences, with the usual complete supremum norms.

Each block of $`B`$ is invertible by the tests on $`I-D_0B`$ and finite dimensionality. There are only two such blocks, so $`B`$ has a bounded inverse on the sequence spaces. The derivative estimate also holds for the average derivative on any segment in the path neighborhood. Multiplying by $`B`$ and using the Neumann series makes that average invertible. Hence the orbit is unique throughout the stated path neighborhood. In particular the all-A word gives the previously certified 40-cycle.

### Conjugacy and hyperbolicity

The corrected state $`z_{0,0}`$ depends continuously on the word in the product topology. Each finite contraction iterate from zero uses only finitely many letters there, and convergence is uniform in the word. Distinct words give different orbits by the $`1/5`$ separation. They also give different states at time zero since $`T`$ is a diffeomorphism. The continuous injection from the compact word space is a homeomorphism onto its image $`\Lambda`$. Shifting the word advances the orbit by $`N`$. This proves conjugacy, and hence the entropy lower bound. It also gives infinitely many periodic saddles once hyperbolicity is established.

For completeness, the same inequalities yield a uniform splitting. Along any corrected path the inverse linear residual operator is

```math
[Dg(z)]^{-1}=B\sum_{k\ge0}(I-Dg(z)B)^k .
```

The $`k`$th summand propagates input by at most $`k`$ blocks and has norm at most $`100\cdot2^{-k}`$. Thus a forcing confined to one join gives exponentially decaying corrections in both time directions. Write $`Q=T^N`$, $`x_j=z_{j,0}`$. Prescribe a jump $`u`$ at the join into block zero by putting $`L_s u`$ in the first boundary row of block zero and $`-L_u u`$ in the last two boundary rows of block $`-1`$. All other residuals vanish. The unique bounded solution has initial block variations $`w_j`$ satisfying

```math
w_{j+1}-DQ(x_j)w_j =
\begin{cases}u,&j=-1,\\0,&j\ne-1.\end{cases}
```

The two vectors $`w_0`$ and $`-DQ(x_{-1})w_{-1}`$ sum to $`u`$. The first decays exponentially forwards and the second backwards. Their subspaces of forward- and backward-bounded vectors intersect trivially, since a two-sided bounded homogeneous solution would contradict invertibility. A bounded solution at block starts lifts to a bounded path by finiteness of $`N`$ and bounded derivatives on the compact set. This proves an invariant direct sum, with uniform exponential bounds from the series. The projections are continuous by uniform convergence and finite dependence of each operator term on neighboring derivative blocks. Their ranks are constant by continuity and a dense shift orbit. At the all-A word the derivative is a power of the certified period-40 derivative, giving stable rank one and unstable rank two.

### Why these particular sets do not attract

The finite union $`K`$ of Cantor sets above is totally disconnected. Indeed, any nontrivial compact connected subset would be a finite union of closed totally disconnected pieces. One piece would have nonempty relative interior by the Baire theorem. A clopen neighborhood in that Cantor set contained in the relative interior would separate the connected subset. Here one can choose a sufficiently small cylinder of the Cantor coding and intersect it with the subset.

Suppose $`K`$ attracted uniformly from a neighborhood. At the all-A orbit introduce the same join perturbation as above, now of size $`t u`$ for a nonzero unstable vector $`u`$. The implicit function theorem applies to the bounded path equations by the inverse just proved. For all small $`t`$ this gives paths uniformly close to the reference, with a genuine backward orbit up to the **left** copy of the perturbed join. That endpoint varies on a continuous curve with derivative $`DQ(x_{-1})w_{-1}=-u`$ at zero. Everything on its backward orbit lies in the prescribed neighborhood. Uniform attraction applied from arbitrarily early times forces the entire endpoint curve into $`K`$, a contradiction. The same proof at block starts excludes attraction of $`\Lambda`$ under $`Q`$.

### Check the shift certificates

Use Python 3.12 with NumPy, SciPy and python-flint 0.9.0. From the repository root run

```sh
OPENBLAS_NUM_THREADS=1 python research/closures/steps_shadow.py
```

The thread setting reduces overhead in the sparse solves. It is not a mathematical hypothesis. The validator reads the same positive log kernels as the period-two proof, independently reconstructs the period-40 enclosures and checks both paths for every kernel.

## The 278-step phase slip

The [previous numerical replay](sinkhorn-phase-slip-marker.md#two-short-numerical-replays-of-a-phase-slip) at the **sparse** kernel and rates $`(4039/2000,19/10)`$ is now certified. The same interval test proves least period 278 and two expanding multipliers. It independently recovers the [earlier 138-cycle](sinkhorn-certified-138-orbit.md).

| Period | Confident changes on the two parities | Unique marker | Earliest lead after four-step look-ahead |
| --- | --- | ---: | ---: |
| 138 | 12 and 15 | 128 | 18 |
| 278 | 136 and 135 | 118 | 13 |

Index zero is the enclosed seed. The verifier applies the archived decimal thresholds to the entire interval orbit, checking strict signs for each comparison used in the parity vote, confident labels, box membership and lag-four distance. This establishes the marker on two exact cycles. It does not identify a causal mechanism for the band transition.

### Verify the matrix results

Use Python 3.12 and python-flint 0.9.0. All acceptance tests use outward-rounded Arb balls.

```sh
python research/closures/steps_sinkhorn.py
```
