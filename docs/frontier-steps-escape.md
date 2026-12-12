# Escape and bounded motion in unequal-rate Sinkhorn scaling

[Positive examples](frontier-steps-positive.md) · [Sparse bands](sinkhorn-band-merging.md) · [Starting cells](frontier-steps-cells.md) · [Four-step ray certificate](../research/frontier/steps_escape.py)

## Results

For both positive examples an explicit continuous vector separates **all bounded orbits from all escaping orbits**. Every bounded orbit approaches a canonical compact invariant set. This set fails neighborhood attraction because it contains the remote two-cycle with escaping points arbitrarily close.

The [sparse integer example](frontier-steps-phase.md#one-exact-sparse-map) admits a complete classification of escapes with bounded column coordinate throughout the closed row-rate interval $`[2.018,2.020]`$, with column rate $`1.9`$.

- The set of escaping starts with bounded column coordinate has **Hausdorff dimension exactly two** and zero volume. All these orbits have alternating exponential row growth with the same limiting two-phase pattern in the remaining coordinates, up to a time shift.
- A **remote period-four saddle moves to infinity** at a row rate between 2.018413349926847 and 2.018413349926848. A second family of exact orbits escapes in all three coordinates at and above this rate. Its growth is linear at equality. Throughout the original scan from 2.019 to 2.020 its exponential factor per four updates is between 1.001 and 1.006.

Thus there is no compact global attractor on the full finite-coordinate domain in any of these examples. These results do not settle local attraction of the displayed bands.

## Positive kernels

Use the [anchored equations](step-closures.md#reduction-to-two-column-coordinates) with row vector $`u=(x,z)`$, scalar $`y`$, row rate $`\alpha=1+a>2`$ and column rate $`\beta=1+b`$ with $`0\lt b\lt1`$. Write $`T`$ for the map

```math
u'=-a u+\alpha F(y),\qquad y'=-b y+\beta G(u').
```

For a strictly positive kernel the functions $`F,G`$ are bounded. Each ratio inside a logarithm is bounded by the extreme ratios of its positive coefficients. Set

```math
R=\frac{\alpha\sup\|F\|_\infty}{a-1},\qquad
Y=\frac{\beta\sup|G|}{1-b},\qquad
E(u_0,y_0)=u_0+\alpha\sum_{j=0}^\infty(-a)^{-j-1}F(y_j).
```

The series converges uniformly. It defines a continuous vector with

```math
E(Tx)=-aE(x),\qquad
\|u_n-(-a)^n E(x)\|_\infty\le R,\qquad
|y_n|\le b^n|y_0|+Y
```

for a starting state $`x=(u_0,y_0)`$. These identities follow by shifting the series and summing the scalar column recurrence. Hence the zero set $`Z=E^{-1}(0)`$ is exactly the set of starts with bounded forward orbit. Every other orbit escapes exponentially. For every fixed $`y_0`$ and every target $`w\in\mathbb R^2`$, the map $`u\mapsto w-(E(u,y_0)-u)`$ sends the closed max-norm ball of radius $`R`$ about $`w`$ into itself. Its Brouwer fixed point realizes $`E=w`$. In particular nonescaping and escaping starts exist in every column slice.

### A maximal compact invariant set

The map $`T`$ is a diffeomorphism. Put

```math
D=\{(u,y):\|u\|_\infty\le R,\ |y|\le Y\},\qquad
K=\bigcap_{j\in\mathbb Z}T^j D.
```

Every bounded full orbit lies in $`D`$. For the row estimate apply $`E=0`$ at each time. For the column estimate start arbitrarily far in the past. Thus $`K`$ is compact, $`T(K)=K`$, and it contains every compact set invariant with equality.

Every compact subset of $`Z`$ approaches $`K`$ uniformly. Otherwise take a sequence of starting states in that compact subset and times tending to infinity whose states stay a fixed positive distance from $`K`$. A subsequence converges by the uniform coordinate bounds. At each fixed positive or negative time offset the limiting state lies in $`D`$ by the same bounds and continuity of the iterates. This gives a point of $`K`$, a contradiction.

For Cases 150 and 987 the [remote two-cycle](step-closures.md#escaping-states-accumulate-on-the-pair) belongs to $`K`$ and has escaping points arbitrarily close. Consequently $`K`$ does not attract any neighborhood. Any neighborhood attracted to a compact set must lie in the interior of $`Z`$.

## Sparse kernel and bounded columns

Take kernel rows $`(2,4),(3,0),(0,3)`$ with targets equal to its sums. In the rest of the report $`1.018\le a\le1.020`$ and $`b=0.9`$. Write

```math
\begin{aligned}
m&=(x+z)/2,\qquad d=x-z,\\
H(y)&=\log((2+4e^y)/6),\qquad L(y)=H(y)-y/2,\\
G(x,z)&=\log\frac{7(2+3e^x)}{5(4+3e^z)} .
\end{aligned}
```

One update is

```math
m'=-a m+\alpha L(y),\qquad
d'=-a d+\alpha y,\qquad
y'=-b y+\beta G(x',z').
```

Here $`L(0)=0`$ and $`|L'|\le1/2`$. Define

```math
c_-=\log(7/10),\qquad c_+=\log(7/5).
```

For two large negative rows $`G`$ approaches $`c_-`$. For two large positive rows $`G-(x-z)`$ approaches $`c_+`$.

### Every escape with bounded column has the same limiting phases

Suppose $`y_n`$ stays bounded. The row forcing is then bounded, so the series argument above gives $`x_n=(-a)^n u+O(1)`$ and $`z_n=(-a)^n v+O(1)`$ for some scalars $`u,v`$. The column recurrence makes $`G(x_n,z_n)`$ bounded. Uniformly in the rows,

```math
G(x,z)=x_+-z_++O(1),\qquad t_+=\max(t,0).
```

Taking even and odd subsequences after division by $`a^n`$ gives $`u_+=v_+`$ and $`(-u)_+=(-v)_+`$. Thus $`u=v`$. Either both rows are bounded or they escape together with nonzero amplitude. After a time shift write that amplitude as $`R>0`$, so even rows are eventually positive. The difference $`d_n`$ is bounded.

For odd $`n`$ write $`G(x_n,z_n)=c_-+f_n`$, and for even $`n`$ write $`G(x_n,z_n)=c_++d_n+f_n`$. For the orbits just described $`f_n\to0`$ faster than exponentially, by factoring the leading terms in the two logarithms. The limiting phases of $`(d,y)`$ are

```math
\begin{aligned}
d_1^*&=c_-+c_+,&
y_0^*&=\frac{a\beta c_--(a-1)d_1^*}{1+ab},\\
d_0^*&=(\alpha y_0^*-d_1^*)/a,&
y_1^*&=-b y_0^*+\beta c_- .
\end{aligned}
```

Indeed these solve the alternating equations with $`f_n=0`$. The indices 0 and 1 mean even and odd. The elementary bounds $`-0.4\lt c_-\lt-0.3`$ and $`-0.03\lt d_1^*\lt0`$ imply $`|d_0^*|\lt0.86`$, $`|y_0^*|\lt0.41`$, $`|y_1^*|\lt0.76`$.

For convergence let $`D_j=(d_{2j}-d_0^*,y_{2j}-y_0^*)^\top`$. Direct substitution gives

```math
\begin{aligned}
D_{j+1}&=A D_j+B_j,\\
A&=\begin{pmatrix}
a^2&-\alpha(a+b)\\
\beta a^2&b^2-\alpha\beta(a+b)
\end{pmatrix},\\
B_j&=\begin{pmatrix}
\alpha\beta&0\\
\beta(\alpha\beta-b)&\beta
\end{pmatrix}
\binom{f_{2j+1}}{f_{2j+2}} .
\end{aligned}
```

The trace lies between −5.53 and −5.50 and the determinant $`a^2 b^2`$ between 0.83 and 0.85. Evaluating the characteristic polynomial at the endpoints gives eigenvalues $`-6\lt\lambda_u\lt-5`$ and $`-0.2\lt\lambda_s\lt-0.1`$. Each spectral projection $`P_s,P_u`$ has max-operator norm below four, by $`P_s=(A-\lambda_u I)/(\lambda_s-\lambda_u)`$, the corresponding formula for $`P_u`$ and $`\|A\|_\infty\lt9`$.

Every bounded solution on the half-line has the form

```math
D_j=\lambda_s^j v+
\sum_{l=0}^{j-1}\lambda_s^{j-1-l}P_s B_l
-\sum_{l=j}^{\infty}\lambda_u^{j-1-l}P_u B_l,
\qquad v=P_s D_0 .
```

This follows by solving forward in the contracting direction and backward in the expanding direction. Both sums tend to zero when $`f_n\to0`$. The odd equation then gives the other phase.

### Existence and exact dimension of this escape set

Prescribe $`R\ge100`$ and a vector $`v`$ on the stable line of $`A`$ with $`\|v\|_\infty\le0.01`$. We solve for the whole sequence $`f_n`$, $`n\ge1`$, in the closed supremum ball of radius $`10^{-8}`$.

Given that sequence, obtain the even coordinates from the displayed solution and the odd coordinates by one step using $`c_-+f_{2j+1}`$. Since $`\|B_j\|_\infty\le8\|f\|_\infty`$, the geometric sums imply

```math
\sup_j\|D_j\|_\infty\le\|v\|_\infty+48\|f\|_\infty .
```

The phase bounds and odd equations give $`|d_n|\lt2`$, $`|y_n|\lt1`$ everywhere. Reconstruct the mean from the bounded correction to its prescribed growth,

```math
m_n=R(-a)^n+\widetilde m_n,\qquad
\widetilde m_n=\sum_{l=0}^{\infty}
\frac{(-1)^l\alpha}{a^{l+1}}L(y_{n+l}).
```

It satisfies the exact mean recurrence and $`|\widetilde m_n|\le\alpha/(2(a-1))\lt57`$. Thus $`x_n=m_n+d_n/2`$ and $`z_n=m_n-d_n/2`$ have the desired alternating sign and magnitudes at least $`100a^n-58`$.

Define the new residual sequence by evaluating the exact column function and subtracting the appropriate limiting expression. Its entries are

```math
\begin{cases}
\log(1+\tfrac32 e^{x_n})-\log(1+\tfrac34 e^{z_n}) & n\text{ odd},\\
\log(1+\tfrac23 e^{-x_n})-\log(1+\tfrac43 e^{-z_n}) & n\text{ even}.
\end{cases}
```

Both the absolute value and the sum of absolute row derivatives are below $`3e^{58-100a^n}`$. This stays below $`10^{-17}`$ even after multiplication by $`a^n`$, since $`t e^{-100t}`$ decreases for $`t\ge1`$ and $`e^3>20`$.

For two choices of inputs denote differences in supremum norm by $`\Delta`$. The even bound and the odd equations give

```math
\max(\Delta d,\Delta y)\le4\Delta v+150\Delta f,\qquad
\Delta\widetilde m\le57\Delta y.
```

The row derivative estimate therefore bounds the difference of the new residuals by

```math
10^{-17}(\Delta R+230\Delta v+8700\Delta f).
```

This is a contraction for fixed $`R,v`$. Its fixed point supplies an exact escaping orbit. The specified residuals now decay faster than exponentially, so the limiting phase argument applies.

The resulting map from parameters $`(R,v)`$ to the initial state is bi-Lipschitz. For the upper estimate the two fixed residuals differ by at most $`2\cdot10^{-17}(\Delta R+230\Delta v)`$, which bounds the differences in all initial coordinates by the preceding estimates. For the inverse estimate recover $`v=P_sD_0`$ and use

```math
\Delta R\le|\Delta m_0|+230\Delta v+10^{-12}\Delta R
```

from the bound for $`\widetilde m`$. This proves dimension two for the constructed sheet.

Conversely every bounded-column escaping orbit, after a sufficiently late shift with the correct parity, has amplitude at least 100, stable parameter at most 0.01 and residuals bounded by $`10^{-8}`$. Its bounded difference and column coordinates obey the half-line formula. The mean correction is uniquely determined by boundedness and the amplitude. Hence uniqueness of the contraction puts the shifted state on the sheet. The original set of such escaping starts is exactly the countable union of its inverse images under nonnegative iterates, including the sheet itself. The map is a smooth diffeomorphism, so these inverse images preserve Hausdorff dimension by local bi-Lipschitz estimates. This proves dimension exactly two and zero three-dimensional volume.

## A period-four branch at infinity

This section concerns a second region of the same sparse map. The column coordinate need no longer be bounded. Let $`\mathcal D`$ consist of initial states for which **every** coordinate has magnitude at least 50 at every nonnegative time, with signs repeating in the following order.

| Time modulo four | $`x`$ | $`z`$ | $`y`$ |
| ---: | --- | --- | --- |
| 0 | + | − | + |
| 1 | + | + | − |
| 2 | − | − | + |
| 3 | + | + | + |

Write $`a_*`$ for the root in $`[1.018,1.020]`$ of

```math
p(a)=81a^5+9a^4+181a^3-281a^2+100a-100 .
```

The critical row rate $`\alpha_*=1+a_*`$ lies strictly between **2.018413349926847 and 2.018413349926848**. The following classification holds for $`2.0184\le\alpha\le2.020`$.

| Row rate | Behavior of every start in $`\mathcal D`$ |
| --- | --- |
| $`\alpha\lt\alpha_*`$ | Convergence to the unique period-four orbit with this itinerary. It is a saddle with one expanding multiplier. |
| $`\alpha=\alpha_*`$ | Linear escape in the magnitudes of all three coordinates. |
| $`\alpha>\alpha_*`$ | Exponential escape in all three coordinate magnitudes. |

The set $`\mathcal D`$ has **Hausdorff dimension two** in all three regimes. The saddle moves to infinity at inverse-linear speed in $`\alpha_*-\alpha`$. The sign and magnitude restrictions matter. The theorem concerns a remote part of the map and supplies no identification of a mechanism for the observed changes of bands near the origin.

### The affine map for each sign choice

In $`H(y)`$ replace the logarithm by $`y_++h`$ where $`h=\log(2/3)`$ for positive $`y`$ and $`h=\log(1/3)`$ for negative $`y`$. Replace $`G(X,Z)`$ at the new rows by

```math
X_+-Z_++g,\qquad
g=\log\frac{7c_x}{5c_z},
```

where $`c_x=3`$ for positive $`X`$ and 2 otherwise, and $`c_z=3`$ for positive $`Z`$ and 4 otherwise. Follow the specified signs to obtain four successive affine pieces. Write $`M_i w+c_i`$ for their composition through step $`i`$, starting with $`M_0=I,c_0=0`$, and put $`M=M_4,c=c_4`$.

The [interval verifier](../research/frontier/steps_escape.py) proves the following bounds for every $`a\in[1.018,1.020]`$.

- There is an eigenvector $`v=(1,z,y)^\top`$ of $`M`$ with $`\|v\|_\infty\lt2`$ and eigenvalue $`0.998\lt\lambda\lt1.006`$. On $`[1.019,1.020]`$ one has $`\lambda>1.001`$. All vectors $`M_i v`$ have the prescribed signs with magnitudes above 0.01.
- The trace of $`M`$ is below −20 and all $`\|M_i\|_\infty\lt100`$.
- There is a vector $`u`$ with first coordinate zero and a scalar $`0.74\lt\gamma\lt0.76`$ satisfying $`(I-M)u+\gamma v=c`$. The offsets obey $`\|M_i u+c_i\|_\infty\lt2`$.

Here and below matrix norms use maximum absolute row sum. Define $`q(R)=R v+u`$. The affine return therefore has the simple form

```math
M q(R)+c=q(\lambda R+\gamma).
```

For the interval proof subdivide the range of $`a`$ into 2,048 closed intervals. For $`b_0=(z,y,\lambda)`$ write $`g_0(b_0)=(M-\lambda I)(1,z,y)^\top`$. On each interval numerical refinement gives a dyadic center $`b_c`$ and nonsingular preconditioner $`B`$. On the max-norm box of radius $`r=1/2000`$ around it the tests establish $`\|I-BDg_0\|_\infty\lt1/100`$ and $`\|B g_0(b_c)\|_\infty\lt3r/5`$. The map $`b_0\mapsto b_0-Bg_0(b_0)`$ contracts the box into itself. The sign and multiplier inequalities hold on this entire box.

For the affine correction, form $`N`$ from $`v`$ and the final two columns of $`I-M`$. With a dyadic preconditioner $`T_0`$ and trial center $`p_0`$, check $`\eta=\|I-T_0 N\|_\infty\lt1`$. The true $`(\gamma,u_2,u_3)^\top`$ differs from $`p_0`$ by at most $`\|T_0(Np_0-c)\|_\infty/(1-\eta)`$.

### Why the rate is algebraic

Every linear piece has determinant $`-a^2 b`$ by the triangular updates. The remaining eigenvalues $`\mu,\nu`$ of $`M`$ have sum below −20.998 and product $`(a^2b)^4/\lambda`$ in $`(0,0.8)`$. Their quadratic is negative at −20 and positive at zero. Thus $`\nu\lt-20`$ and $`-0.04\lt\mu\lt0`$. The three eigenvalues are simple. Each spectral projection $`P_\xi`$ has norm below 2,000, by the product formula

```math
P_\xi=\prod_{\zeta\ne\xi}\frac{M-\zeta I}{\xi-\zeta}.
```

Indeed the product of the two gaps exceeds 19, and the two numerator factors have norms below 200 and 102 in some order.

Direct multiplication gives

```math
(1-\lambda)(1-\mu)(1-\nu)=\det(I-M)
=-\frac{19}{10000}(a+1)^2(9a+10)p(a).
```

The script checks this polynomial identity at thirteen rational arguments. This suffices since the four linear factors have entries of degree at most one, giving determinant degree at most twelve. The script checks the two signs at the quoted root bracket by exact arithmetic. Differentiating gives $`p'(a)=405a^4+36a^3+543a^2-562a+100>500`$ on the interval. This proves uniqueness and a simple crossing of $`\lambda`$ through one, from below. The normalized eigenvector and affine correction vary smoothly by simplicity and the verified inverses.

When $`1.0184\le a\lt a_*`$, use $`p(1.0184)>-0.008`$ and the positive prefactor below 0.15. Since $`(1-\mu)(1-\nu)>21`$, the affine fixed point $`q(R_*)`$ has

```math
R_*=\frac{\gamma}{1-\lambda}>\frac{0.74\cdot21}{0.0012}>12000.
```

### Error estimates in the remote region

Write $`T`$ for the exact sparse update and $`E(w)=T^4(w)-Mw-c`$. Suppose the first five states, including the start, have the prescribed signs and every coordinate has magnitude at least $`L>0`$. Then

```math
\|E(w)\|_\infty\le10^5e^{-L},\qquad
\|DE(w)\|_\infty\le10^6 e^{-L}.
```

The second estimate is also a Lipschitz bound between any two such starts, even if an intermediate point on the line segment does not follow the prescribed signs.

To see this, the omitted term in $`H`$ and its derivative have magnitudes at most $`2e^{-L}`$. For $`G`$ the corresponding bounds on magnitude and gradient row sum are $`3e^{-L}`$. The updated rows thus have errors at most $`5e^{-L}`$ and Lipschitz errors at most $`5e^{-L}`$. Each exact and affine row update has Lipschitz constant below four. The column update gives a total one-step error below $`25e^{-L}`$ and Lipschitz error below $`50e^{-L}`$, since $`\beta(2\cdot5+3\cdot4)\lt50`$. These estimates compare the two input columns and then the two updated row pairs inside their respective convex sign regions. Both exact and affine full steps have Lipschitz constants below 13. Propagating the four errors gives the constants above from $`25\sum_{j=0}^3 13^j`$ and $`4\cdot13^3\cdot50`$.

In particular, for $`R\ge10000`$ these conclusions hold with $`L=0.005R`$ throughout the closed ball of radius $`10^{-3}`$ about $`q(R)`$. The corresponding affine phases have margins above $`0.01R-2-0.1`$ by the bounds on $`M_i`$ and the offsets. Inductively the current exact state differs from its affine phase by less than one. The next exact row pair is then within $`4+5e^{-L}`$ of its affine value, establishing its signs and margin before using the column estimate. The full accumulated error is bounded by $`10^5e^{-L}\lt1`$ and the column retains its margin. This proves the induction without presupposing the itinerary.

### Below the transition

On the unit circle $`|\zeta|=1`$, spectral decomposition gives

```math
\|(\zeta I-M)^{-1}\|_\infty
\le2000\left(\frac1{1-\lambda}+\frac1{0.96}+\frac1{19}\right)
\lt5000R_*.
```

The equation $`w=(I-M)^{-1}E(q(R_*)+w)`$ contracts the closed ball of radius $`10^{-3}`$ into itself. Both its value bound and its Lipschitz constant are below $`5000R_*10^6 e^{-0.005R_*}\lt10^{-4}`$. Its fixed point supplies a true four-cycle. All four phase signs differ, proving least period. Along the straight matrix homotopy from $`M`$ to the exact return derivative the unit circle stays in the resolvent by the same norm estimate. Thus there is one expanding multiplier and two contracting multipliers.

The first coordinate at phase zero differs from $`R_*`$ by less than $`10^{-3}`$. Consequently

```math
\lim_{\alpha\uparrow\alpha_*}(\alpha_*-\alpha)x_0
=\frac{\gamma(a_*)}{\lambda'(a_*)}>0.
```

### Every orbit staying in the specified phases

For any orbit in $`\mathcal D`$ decompose the return states as

```math
w_j=T^{4j}(w_0)=q(r_j)+s_j+t_j,
```

where $`s_j,t_j`$ lie in the $`\mu,\nu`$ eigenspaces respectively. Projecting the error gives

```math
\begin{aligned}
r_{j+1}&=\lambda r_j+\gamma+\xi_j,\\
s_{j+1}&=\mu s_j+P_\mu E(w_j),\\
t_{j+1}&=\nu t_j+P_\nu E(w_j).
\end{aligned}
```

Here $`\xi_j`$ is the first coordinate of $`P_\lambda E(w_j)`$. Each error has norm below $`10^{-12}`$ since $`L=50`$ suffices. The last recurrence has a bounded solution from the future sum. Any other solution differs by $`\nu^j t`$ for some nonzero vector $`t`$, forcing an alternating sign in at least one coordinate since the other terms are $`O(1.01^j)`$. This contradicts the prescribed signs at returns. Thus $`t_j`$ is bounded, and the geometric sums give $`\|s_j+t_j\|_\infty\lt10^{-10}`$ eventually.

If $`\lambda\ge1`$, eventually $`r_j>49`$ by the first coordinate. It increases by at least 0.73 per return. Hence the error tends to zero by the remote-region estimate. At equality $`r_j/j\to\gamma`$. Above equality $`r_j/\lambda^j`$ converges to a positive constant by summing the recurrence. All intermediate phases differ from $`r_j M_i v`$ by bounded amounts. This proves the asserted growth in every coordinate.

If $`\lambda\lt1`$, first use $`\limsup|r_j-R_*|\le10^{-12}/(1-\lambda)`$. Eventually $`r_j>0.99R_*>10000`$ and the remote-region estimate improves the error bound to $`10^5e^{-0.004R_*}`$. For any bounded solution of $`z_{j+1}=Mz_j+f_j`$, the forward sums on the two contracting directions and the future sum on the expanding direction give

```math
\limsup_j\|z_j\|_\infty\le5000R_*\limsup_j\|f_j\|_\infty
```

by the same three geometric factors used in the resolvent bound. Apply this to $`w_j-q(R_*)`$. Its limiting upper norm is below $`5000R_*10^5e^{-0.004R_*}\lt10^{-3}`$. Now compare the orbit with the exact fixed point of the return in that ball. The Lipschitz bound on $`E`$ and the same limsup inequality give zero limiting distance. This proves convergence and uniqueness within the specified phases.

### Existence and dimension of the set of starts

First consider two starts in $`\mathcal D`$. Use the three spectral projections of their difference at each return. If the $`\nu`$ component is nonzero and at least as large in norm as both others, its norm grows by a factor above 19 at the next return and remains dominant. Indeed the full difference has norm at most three times the dominant component, so the projected error in a difference is bounded by $`3\cdot2000\cdot10^6 e^{-50}`$ times that component. Both orbits are $`O(1.01^j)`$, a contradiction. Thus projection to the two remaining eigenspaces has a Lipschitz inverse on its image. This gives dimension at most two.

For the lower bound below the transition, solve for perturbations of $`q(R_*)`$ on the half-line. The recurrence $`z_{j+1}-Mz_j=f_j`$ has a bounded linear right inverse of norm below $`5000R_*`$ with zero initial projections on the contracting directions. Use forward sums on them and the future sum on the other direction. Add the homogeneous solution with any prescribed initial components of norm at most $`10^{-4}`$ on the two contracting lines. With $`f_j=E(q(R_*)+z_j)`$ this is a contraction of the closed sequence ball of radius $`10^{-3}`$ by the preceding estimates. The resulting orbits stay in $`\mathcal D`$ and the projection contains a two-dimensional rectangle.

For $`\lambda\ge1`$ choose $`R_0\in[10000,10001]`$ and set $`R_{j+1}=\lambda R_j+\gamma`$. Seek the exact return states in the form $`q(R_j)+e^{-\kappa j}z_j`$ with $`\kappa=0.001`$. This requires

```math
z_{j+1}-e^\kappa M z_j=
e^{\kappa(j+1)}E(q(R_j)+e^{-\kappa j}z_j).
```

The scaled matrix has one contracting eigenvalue $`e^\kappa\mu`$ and two expanding eigenvalues. The corresponding right inverse with zero initial contracting component has norm below $`10^7`$. Indeed the spectral projections are unchanged, $`e^\kappa\lambda-1>0.001`$, and the other two geometric factors are below two. Add a homogeneous solution on the contracting line with initial norm at most $`10^{-4}`$. Since $`R_j\ge10000+0.74j`$, both the forcing bound and its Lipschitz bound on the sequence ball of radius $`10^{-3}`$ are below $`2\cdot10^6 e^{-50}`$. This again gives a contraction into that ball. In particular these escaping starts exist even at the critical rate.

For fixed contracting component the starting state depends continuously on $`R_0`$. One way to see this is to take a diagonal limit of the uniformly bounded solutions for converging parameters. The limit satisfies the recurrence and initial projection, and boundedness enforces the future sums on the expanding components. Uniqueness identifies the limit. The resulting initial $`r_0`$ differs from $`R_0`$ by at most $`2000\|z_0\|_\infty`$. In fact $`P_\lambda z_0`$ comes only from the right inverse, of response norm at most $`10^7\cdot2\cdot10^6 e^{-50}`$ before projection. Thus $`|r_0-R_0|\lt0.01`$. Varying $`R_0`$ fills at least the interval $`[10000.01,10000.99]`$ in this coordinate for every prescribed contracting component. The projection again contains a rectangle. This proves dimension two in every regime.

## Reproduction

The continuous escape coordinate and the bounded-column classification use only analytic estimates. For the algebraic factorization, critical bracket and four-step interval bounds run the following command from the repository root with Python 3.12 and python-flint 0.9.0.

```sh
python research/frontier/steps_escape.py
```
