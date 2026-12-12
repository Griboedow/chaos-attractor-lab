# A second remote period-four branch in sparse Sinkhorn scaling

[Transition at infinity](frontier-steps-escape.md#a-period-four-branch-at-infinity) · [Small periodic orbits](sinkhorn-period-two-boundary.md) · [Band experiment](sinkhorn-band-merging.md) · [Verifier](../research/frontier/steps_mirror.py)

## Result

Let $`\alpha_*\in(2.018413349926847,2.018413349926848)`$ be the [algebraic rate](frontier-steps-escape.md#why-the-rate-is-algebraic). The sparse map with column rate 1.9 has a second remote family of **least-period-four saddles for every row rate** $`\alpha_* \lt \alpha\le2.020`$. This family has two expanding multipliers. Its second row coordinate at phase zero exceeds 117 and tends to positive infinity as $`\alpha`$ decreases to $`\alpha_*`$.

The [other remote branch](frontier-steps-escape.md#below-the-transition) exists just below the same critical rate and has one expanding multiplier. The two directions at infinity differ. The exact map need not have a reflection symmetry.

At each of 2.019, 2.0195 and 2.020 this gives another four-cycle in addition to the [previously certified small one](sinkhorn-period-two-boundary.md). No identification of either family with a band-merging mechanism is implied.

## Normalization at infinity

Use the [real sparse map](frontier-steps-phase.md#one-exact-sparse-map) $`T_a`$, with $`a=\alpha-1`$. For $`s>0`$ write

```math
F_{a,s}(p)=s T_a(p/s).
```

The origin of time is chosen at the phase normalized to $`p=(x,1,y)^\top`$. The actual state is $`p/s`$. At $`s=0`$ the map extends in the indicated sign regions to the positively homogeneous part. The four phases have signs

```math
(-,+,-),\quad (+,+,+),\quad (-,-,-),\quad (+,+,-).
```

The homogeneous part commutes with $`(x,z,y)\mapsto(z,x,-y)`$. Thus at zero the linear return in these signs is conjugate by that reflection to the linear return in the [first sign sector](frontier-steps-escape.md#the-affine-map-for-each-sign-choice). Its determinant test for a unit multiplier is exactly the same.

For $`q=(x,y,a)^\top`$ seek a root of

```math
f(q,s)=F_{a,s}^4(p)-p=0,\qquad
0\le s\le17/2000 .
```

We prove existence of a continuous, locally unique branch with $`a'(s)>1/200`$. At zero its parameter must be $`a_*=\alpha_*-1`$ by the determinant test. At the final endpoint $`a>1.020`$. Hence every rate in the stated interval occurs exactly once along this branch. The unscaled second row coordinate is $`1/s\ge2000/17`$. In fact $`(\alpha-\alpha_*)/s\to a'(0)>0`$ at this end of the branch. Four different sign patterns imply least period four.

## Smooth scaled logarithms

Every logarithmic term after rescaling uses a function of the form

```math
L(v,s)=s\log(l+r e^{v/s}),\qquad l,r>0 .
```

On either strict sign of $`v`$ choose $`(c,t)=(r,l/r)`$ for positive $`v`$ and $`(l,r/l)`$ for negative $`v`$. With $`w=|v|/s`$ and $`u=t e^{-w}`$ the stable evaluation is

```math
\begin{aligned}
L(v,s)&=v_+ +s(\log c+\log(1+u)),\\
L_v&=\begin{cases}1/(1+u)&v>0,\\ u/(1+u)&v\lt0,\end{cases}\\
L_s&=\log c+\log(1+u)+w u/(1+u).
\end{aligned}
```

Both $`u`$ and $`\log(1+u)+w u/(1+u)`$ decrease in $`w\ge0`$ and tend to zero. The derivative of the latter is $`-wu/(1+u)^2`$. Thus the verifier uses endpoint monotonicity on each box, including the zero limit when the interval in $`s`$ starts at zero. These formulas extend with continuous one-sided derivatives to $`s=0`$ away from the zero planes.

## Verification over closed intervals

The [verifier](../research/frontier/steps_mirror.py) covers the entire parameter interval in $`s`$ by 32,768 equal closed intervals. For each, let $`s_m`$ be its midpoint and $`\delta`$ its radius. Numerical corrections propose a dyadic $`q_0`$. On the closed max-norm box $`X`$ of radius $`r=4\cdot10^{-7}`$ about this center and the full interval in $`s`$, the script propagates both the state and the derivatives with respect to the three initial coordinates and $`a,s`$. All branch signs are strict on the required inputs. The first coordinate is negative, the second is one, and $`1.0184\lt a\lt1.021`$.

Write $`N=D_q f`$, $`L=\partial_s f`$ and let $`B`$ be a dyadic preconditioner computed at the midpoint. The checks are

```math
k=\|I-BN\|_\infty\lt1/10,\qquad
\|B f(q_0,s_m)\|_\infty+\delta\|BL\|_\infty\lt r/5 .
```

The second estimate uses the mean value formula in $`s`$. These bounds prove invertibility and contraction of $`q\mapsto q-Bf(q,s)`$ on $`X`$ for every fixed $`s`$. Each root lies within $`r/4`$ of its center. Consecutive centers differ by less than $`r/3`$, so at a common endpoint either root lies in both boxes. Uniqueness joins the local branches.

Differentiation gives $`N q'=-L`$. For $`h`$ the negative midpoint of $`BL`$, the interval bound

```math
\|q'-h\|_\infty\le
\frac{\|h+BL\|_\infty+k\|h\|_\infty}{1-k}
```

proves $`1/200\lt a'(s)\lt1`$. The same one-sided estimate holds at the endpoints. No step of the numerical predictor is used as evidence for continuation.

## Multiplier count

Let $`M`$ be the state derivative of the fourth iterate at a normalized root, and $`D=M-I`$. Scaling preserves the state derivative for positive $`s`$. The verifier checks $`\det N\lt0`$ and $`\mathrm{tr}(M)\lt-20`$ on every box. The determinant of $`M`$ is $`(0.9a^2)^4\in(0,1)`$ by the triangular row and column steps.

At a root with $`s>0`$, differentiating $`s T_a^4(p/s)`$ at fixed $`p,a`$ gives $`L=-D p/s`$. The first two columns of $`N`$ are $`D e_1,D e_3`$. Cramer's rule gives

```math
s a'(s)\det N=\det[D e_1,D e_3,D p]=-\det D=\det(I-M)\lt0 .
```

For the characteristic polynomial $`P(t)=\det(tI-M)`$ this yields $`P(1)\lt0`$. Moreover $`P(-1)+P(1)=-2\mathrm{tr}(M)-2\det M>0`$ and $`P(0)\lt0`$. Hence there is one eigenvalue below −1, one between −1 and zero, and one above one. The cycle is a hyperbolic saddle throughout the stated interval.

## Reproduction

From the repository root with Python 3.12 and python-flint 0.9.0 run

```sh
python research/frontier/steps_escape.py
python research/frontier/steps_mirror.py
```
