# Two independently prescribed component counts

[Lab](../README.md) · [Single twist](frontier-rotor.md) · [Finite certificates](frontier-islands.md) · [Exact constants and example parameters](../research/frontier/twins.py)

**Theorem.** For any two positive integers $`k_+,k_-`$ there is an open set of triples $`(r,a,B)`$ for which the analytic diffeomorphism

```math
 F(x,y,z)=(rz,\ \mathrm{Re}\,W,\ \mathrm{Im}\,W),\qquad
 W=e^{i(a+Bz)}(1-r+rx+i r y)
```

has **two disjoint attracting sets**. For each sign $`s`$, the corresponding set has exactly $`k_s`$ connected components. They are nondegenerate, have zero volume and are cyclically permuted by one update. The entropy on that set is at least $`(\log 2)/(2k_s)`$. Every positive multiple of $`2k_s`$ is a return time for a periodic point, with at least $`2^m`$ fixed points of $`F^{2mk_s}`$ in a single component.

No upper limit on the counts, coprimality condition or equality between them is needed. The construction uses a small but **strictly positive** contraction ratio. Another [calculation](frontier-islands.md) checks specific solutions of the single-count problem at substantially larger ratios. Here attraction means compact invariance with equality and uniform attraction of a neighborhood. Transitivity of the whole attracting set is not assumed.

A separate [planar polynomial family](frontier-polynomial.md) supports arbitrary finite lists. The present construction keeps the original trigonometric formula.

## Two independent controls

First put $`r=0`$ temporarily. In the coordinate $`u=s z`$, for $`s=+1,-1`$, the third coordinate evolves by $`g_s(u)=\sin(Bu+s a)`$. Set $`t_s=B+s a`$. We will choose $`t_+,t_-`$ in a rectangle, with $`B=(t_++t_-)/2`$ and $`a=(t_+-t_-)/2`$.

Use any integer $`n\ge 6`$ and put $`d=1.94`$. The sides of the rectangle have half-length $`0.14`$. Center side $`s`$ at $`2\pi n+\pi/2`$ for a one-component target, and at $`2\pi n+\pi`$ otherwise. Throughout this rectangle $`B>39`$ and $`|a|<0.93`$. For a fixed sign omit the subscript $`s`$, and write $`k=k_s`$.

**One component.** Set

```math
 c=\frac{2\pi n+\pi/2-s a}{B},\qquad
 \delta=2/B^2,\qquad
 t-(2\pi n+\pi/2)-dB\delta=0.
```

The last expression is negative on the left face of the rectangle and positive on the right, since $`2d/B<0.1`$. At a solution $`c=1-d\delta`$. Thus $`g(c+\delta X)=\cos(B\delta X)`$ has normalized value close to $`d-X^2`$.

**At least two components.** Use the following inverse branch, critical point and scale.

```math
\begin{aligned}
 h(v)&=(\arcsin v-s a)/B,\qquad P=h^{k-2},\qquad c=(\pi/2-s a)/B,\\
 D&=P'(c),\qquad Q=-B^3\cos(t)/2,\qquad \delta=D/Q.
\end{aligned}
```

The equation on this side is

```math
 \sin t-P(c)+dD\delta=0.
```

On $`[-0.1,0.1]`$, the branch $`h`$ maps into $`[-0.027,0.027]`$ and $`0<h'<0.026`$. We have $`0<c<0.065`$, $`0<D\le1`$, $`Q>0.49B^3`$ and $`0<\delta<0.000035`$. Hence the last equation has positive left side on the left face and negative on the right, since $`\sin(0.14)>0.139`$.

There is a simultaneous zero for the two equations. To see this directly, orient each continuous residual to be positive on its left face and negative on its right face. Add the residual vector to the parameter vector and project coordinatewise back onto the rectangle. Brouwer's fixed point theorem gives a fixed point. The strict face signs force it into the interior, where both residuals vanish. From now on use this choice of $`B,a`$ for both signs.

## Uniform control over any return time

Let $`I=[-1.955,1.955]`$. In the one-component case Taylor's formula gives, for $`X\in I`$,

```math
 \left|\frac{g(c+\delta X)-c}{\delta}-(d-X^2)\right|
 \le\frac{16}{3B^2}<0.0036.
```

For $`k\ge2`$ the first two updates give $`g^2(c+v)=\sin(t+B(\cos(Bv)-1))`$, so

```math
 |g^2(c+v)-\sin t-Qv^2|
 \le (B^5/24+B^6/8)|v|^4.
```

With $`v=\delta X`$, divide by $`D\delta=Q\delta^2`$ and use $`\delta\le1/Q`$. The resulting error is less than $`0.0004`$. Thus the normalized second update, measured from $`P(c)`$ in units $`D\delta`$, differs from $`X^2-d`$ by less than $`0.0004`$.

The remaining $`k-2`$ steps can be estimated without multiplying forward roundoff. For $`|v|\le0.1`$,

```math
 \left|(\log P')'(v)\right|\le \frac{0.1}{0.99}\sum_{j\ge0}0.026^j<0.105.
```

Consequently $`(P(c+\delta Y)-P(c))/(D\delta)`$ differs from $`Y`$ by at most $`2(e^{0.21\delta}-1)<0.00002`$ for $`|Y|\le2`$. Since $`P`$ is increasing, the second update equals $`P(c+\delta Y)`$ for some $`Y`$ within $`0.00042`$ of $`X^2-d`$. Applying the forward branch now gives $`g^k(c+\delta X)=c+\delta Y`$ exactly.

This argument also locates the intermediate updates. When $`k\ge2`$, the first is $`\cos(B\delta X)>0.99`$. Updates two through $`k-1`$, if present, are iterates of $`h`$ applied to $`c+\delta Y`$. They have magnitude at most $`1.031/B`$.

## Restore the three-dimensional diffeomorphism

Write $`K=\max(k_+,k_-)`$. Keep the centers and scales just found. Use any $`r>0`$ and perturbed angles $`a',B'`$ satisfying

```math
 r+|a'-a|+|B'-B|<
 \frac{\min(\delta_+,\delta_-)}{10000(B+2)^K}.
```

The sign-specific solid box $`T_s`$ is defined by $`|x|,|y|\le2`$ and $`s z=c_s+\delta_s X`$ with $`X\in I`$. The cube of radius two in max norm maps strictly inside itself. In fact $`|W|\le1+3r`$. For an initial point of either box, the error in the signed third coordinate from the corresponding scalar orbit is at most $`B`$ times the preceding error plus $`4(r+|a'-a|+|B'-B|)`$. Summing this geometric bound up to $`K`$ gives less than $`0.001\min(\delta_+,\delta_-)`$. The normalized return thus differs by less than $`0.005`$ from one of the two quadratics

```math
 X\longmapsto d-X^2\quad(k=1),\qquad X\longmapsto X^2-d\quad(k\ge2).
```

Both approximate returns take $`I`$ strictly inside itself with this error. Therefore $`F^{k_s}(T_s)\subset\mathrm{int}T_s`$. Here and below $`F`$ uses the perturbed parameters.

No earlier positive iterate of $`T_s`$ meets $`T_s`$. Neither does any of the first $`k_s`$ phases, starting at time zero, meet $`T_{-s}`$. For detail, when both counts exceed one, $`|a|\le0.14`$ and each center in signed coordinates is at least $`1.43/B`$. The early iterates near zero have modulus at most $`1.032/B`$, whereas the boxes have half-width at most $`1.955/(0.49 B^3)`$. When only one count exceeds one, the other box is on the opposite side near magnitude one. In the returning signed coordinate, an intermediate iterate of $`h`$ differs from $`-s a/B`$ by at most $`0.101/B`$. It is separated from its own center by at least $`1.469/B`$. The first image near magnitude one always has the sign of its own side. For two one-component targets the boxes simply have opposite signs.

For each sign put

```math
 C_s=\bigcap_{j\ge0}F^{jk_s}(T_s),\qquad
 A_s=\bigcup_{j=0}^{k_s-1}F^j C_s.
```

The nested intersection is nonempty and connected. Invertibility gives equality $`F^{k_s}C_s=C_s`$. If two of the displayed phases met, applying the inverse map until one of them was at phase zero would contradict the box separations. The same argument separates the two sets, reducing the other phase modulo its own count. These finitely many disjoint connected compact sets are the exact components. Nested compactness gives uniform attraction of $`T_s`$ along returns and hence of the union of its phases under all updates. This union contains $`A_s`$ in its interior. Since the Jacobian determinant is $`r^3<1`$, each invariant set has zero volume.

## Two choices every two returns

Let $`R=F^{k_s}`$. On each of the disjoint longitudinal intervals $`[-1.4,-0.08]`$ and $`[0.08,1.4]`$ take both transverse coordinates in $`[-2,2]`$. At their endpoints the first coordinate in the normalized chart after $`R^2`$ lies strictly on opposite sides of $`[-1.4,1.4]`$. Indeed the square of the positive-leading quadratic is $`(X^2-d)^2-d`$, and the other square is its negative. At magnitude $`0.08`$ the former exceeds $`1.79`$, while at magnitude $`1.4`$ it is below $`-1.93`$. Successive errors contribute less than $`(1+2\cdot1.955)0.005`$.

Assign either interval independently at each of $`m`$ consecutive visits, with cyclic boundary conditions. On the product of the chosen boxes, impose that the next point equal the image under $`R^2`$. Each longitudinal residual has opposite strict signs on its two faces, since the next interval lies in $`[-1.4,1.4]`$. Each transverse residual has opposite strict signs on the corresponding faces of the **next** point by strict trapping. Ordering the equations by these coordinates and using the same projected Brouwer argument realizes every word. These periodic points belong to $`C_s`$, by their arbitrarily deep prehistories in $`T_s`$ under $`R`$. They are separated at a common positive scale whenever two words differ. This gives the stated entropy and rules out singleton components. A primitive word has least period $`m`$ under $`R^2`$, with no assertion that its least period under $`F`$ must equal $`2mk_s`$.

## Rational parameters for any two counts

The proof gives a practical parameter generator. Let $`t_s^0`$ denote the corresponding side center. The fixed point problem can also be written as

```math
 \Phi_s(t)=
 \begin{cases}
 t_s^0+2d/B & k_s=1,\\
 t_s^0-\arcsin\!\big(P(c)-dD^2/Q\big) & k_s\ge2.
 \end{cases}
```

The map takes the rectangle into itself by the same side estimates. Its max-norm Lipschitz constant is below $`0.04`$. Here are details to make the large counts reproducible. Differentiate in any parameter direction of max norm one. The absolute derivatives of $`a,B`$ are at most one. For the second row, $`c`$ and every successive $`h`$-iterate have directional derivative of magnitude below $`0.03`$ by induction, using $`0.026\cdot0.03+1.027/39<0.03`$. Initially the branch derivative is one with parameter derivative zero. At each step the branch derivative is multiplied by $`h'(v)`$, whose logarithmic parameter derivative has magnitude bounded by $`1/39+0.1\cdot0.03/0.99`$. Induction therefore gives $`|\partial D|<0.001`$. Also $`|\partial\log Q|\le3/39+\tan(0.14)<0.23`$. The arcsine argument has modulus below $`0.07`$, and the derivative of this row is bounded by

```math
 \frac{0.03+d\cdot0.000035(0.002+0.23)}{\sqrt{1-0.07^2}}<0.04.
```

The first row has derivative at most $`2d/39^2`$. Thus iteration converges to the unique solution in the rectangle.

Use the integer $`H=10^5(7n+6)^{2K+1}`$. Find integers $`m_+,m_-`$ for which $`t'=m/H`$ belongs to the rectangle and has residual below $`2/H`$ in max norm. Rounding a sufficiently good iterate suffices. The exact solution is within $`3/H`$. Use

```math
 r=1/H,\qquad a'=(m_+-m_-)/(2H),\qquad B'=(m_++m_-)/(2H).
```

Indeed $`D\ge B^{2-k}`$ for $`k\ge2`$, so all scales satisfy $`\delta\ge2/B^{K+1}`$. Since $`7n+6>B+2`$, even $`7/H`$ lies strictly inside the perturbation budget.

For instance the pair **three and two** works with $`H=58706834227200000`$, $`2Ha'=2256881809175280`$ and $`2HB'=4792945994299092874`$. Long counts demand high precision. Rounding the printed parameters to binary64 can destroy the target return.

## Reproduction

Run `python research/frontier/twins.py` to check the uniform inequalities and five pairs of rational parameters using Arb. Use `python research/frontier/twins.py 7 53` to generate a specific pair. The program treats numerical iteration as a proposal and checks the residual afresh on the exact rational parameters. The quantifier over all positive integer pairs follows from the uniform bounds above.
