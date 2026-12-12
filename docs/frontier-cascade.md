# 158 windows in one binary64 rounding interval

[Lean verification of the return argument](frontier-cyclic.md) · [Interactive diagram](https://griboedow.github.io/research/chaos-attractor-lab/docs/frontier.html?family=precision&case=192#viewer)

[Lab](../README.md) · [Parameter generator for arbitrary pairs](frontier-twins.md) · [Grid search](frontier-islands.md) · [Interval data](../records/frontier-cascade.json) · [Arb proof](../research/frontier/cascade.py)

Take the [single-twist diffeomorphism](frontier-rotor.md)

```math
 F(x,y,z)=(rz,\ \mathrm{Re}\,W,\ \mathrm{Im}\,W),\qquad
 W=e^{i(a+Bz)}(1-r+rx+i r y),\qquad
 r=1/4,\quad a=-\arcsin(1/4).
```

**One real parameter suffices.** For every integer $`k=5,\ldots,192`$ we exhibit a closed interval of positive length for $`B`$. Throughout that interval a local attracting set has exactly $`k`$ connected components. They are cyclically permuted and have zero volume. On each component two independent choices occur every $`2k`$ updates. In particular the entropy of the attracting set is at least $`(\log 2)/(2k)`$.

The intervals are strictly ordered by $`k`$. Every real number in every one of the **158** intervals from 35 through 192 rounds to the very same binary64 number `4.164316659596123`. The other coefficients are the same in all cases. None of those 158 certified intervals contains the rounded value itself. A binary64 input alone cannot encode which of these parameter intervals was intended. This is a distinction between real systems. It does not imply 158 coexisting regimes at one point, certify the rounded map or exclude additional attractors.

| Count | Approximate twist | Longitudinal scale |
| ---: | ---: | ---: |
| 5 | 4.145480260894235 | 0.001673 |
| 20 | 4.164316659147363 | $`3.87\cdot10^{-11}`$ |
| 64 | 4.164316659596123 | $`1.69\cdot10^{-33}`$ |
| 192 | 4.164316659596123 | $`1.53\cdot10^{-98}`$ |

Use the [exact data](../records/frontier-cascade.json) for computation. The decimal column is deliberately too coarse to reproduce the last two regimes. The interval lengths are proved lower bounds on the range of persistence. Neither maximality of the windows nor an extrapolation past 192 enters the result.

## One quadratic comparison for every row

Each row holds $`k`$ and six signed hexadecimal integers $`m,x,y,z,u,v`$. Set $`H=2^{7k+80}`$. Throughout the proof

```math
 B\in[(m-1)/H,(m+1)/H],\qquad
 P_0=(x,y,z)/H,\qquad V_0=(u/H,v/H,1).
```

The local chart uses a positive dyadic scale $`h`$ specified below. In this chart the solid box $`T`$ is the image of

```math
 P=P_0+h w V_0+h^2(t_1,t_2,0),\qquad
 \begin{aligned}
 -0.949&\le w\le2.850,\\
 -0.075&\le t_1\le0.375,\\
 -8.75&\le t_2\le0.65.
 \end{aligned}
```

The verifier proves the following statements on the **whole** box and parameter interval.

1. For each of the first $`k-1`$ positive updates the third coordinate stays outside the full initial third-coordinate range.
2. At update $`k`$ both transverse coordinates lie strictly between their respective initial bounds.
3. The new longitudinal coordinate equals $`w^2-1.91w+e`$ with $`-0.032<e<0.125`$.

The vertex and endpoint values give strict trapping. The nested intersection of all forward images under $`F^k`$ is connected and invariant under this return. The [cyclic argument](frontier-twins.md#restore-the-three-dimensional-diffeomorphism) gives an attracting set of exactly $`k`$ components.

For the entropy bound translate to $`U=w-0.955`$. The return is $`U'=U^2-D+e`$ with $`D=0.955^2+0.955`$. Use two strips $`0.035\le |U|\le1.08`$. On the inner faces $`U'`$ is negative and after two returns $`U''`$ exceeds $`1.08`$. On the outer faces $`U'`$ is again negative and $`U''<-1.08`$. The script checks the four extremal inequalities as fractions. The [cyclic box argument](frontier-twins.md#two-choices-every-two-returns) gives at least $`2^j`$ points separated in the $`2kj`$-step Bowen metric and fixed by $`F^{2kj}`$ inside the same component, for every $`j\ge1`$.

## How to follow a box thinner than the displayed decimals

For fixed parameters write $`P_j=F^j(P_0)`$, $`J_j=DF(P_j)`$. Propagate the formal coefficients

```math
 V_{j+1}=J_jV_j,\qquad
 Q_{j+1}=J_jQ_j+\tfrac12D^2F(P_j)[V_j,V_j],\qquad
 C_{j+1}=J_j C_j,
```

starting with $`Q_0=0`$ and $`C_0`$ the first two coordinate columns. The checker uses the dyadic midpoint of the enclosure for $`1/(Q_k)_3`$ as $`h`$ and checks positivity. Only the actual verified inequalities matter. The center need not be periodic and the tangent need not be an eigenvector.

At time $`j`$ enclose every point in the form

```math
 P_j+h w V_j+h^2\big(w^2Q_j+C_j t+Z_j d_j+(A_j,L_j,0)\big).
```

Initially $`Z,A,L`$ vanish. The moving direction starts at $`d_0=(0,0,1)`$. Compute $`\lambda_j=(J_j d_j)_3`$ and $`d_{j+1}=J_j d_j/\lambda_j`$, checking that the denominator avoids zero. This stores each large longitudinal displacement just once. Intersecting a thin curved strip by a fresh axis-aligned box after every step would discard essential correlations.

To see the nonlinear remainder, denote the displacement divided by $`h`$ by $`b+e`$, with $`b=wV_j`$. Let $`Y+iZ`$ denote the last two coordinates of $`P_{j+1}`$ and set

```math
 L=B(b_3+e_3),\quad L_0=Bb_3,\quad
 U+iV=r e^{i(a+B(P_j)_3)}(b_1+e_1+i(b_2+e_2)).
```

Write $`U_0+iV_0`$ for this expression with $`e=0`$, locally reusing the letter $`V`$. The exact new complex coordinate is $`(Y+iZ+h(U+iV))e^{ihL}`$. Remove its constant and linear terms and the pure quadratic term in $`b`$. Divide the remaining nonlinear error by $`h^2`$. It is enclosed by

```math
\begin{aligned}
 E={}&-(Y+iZ)(L^2-L_0^2)/2\\
 &+i\big((U+iV)L-(U_0+iV_0)L_0\big)-h(U+iV)L^2/2\\
 &+(Y+iZ+h(U+iV))(T+iS),\\
 |T|&\le h^2|L|^4/24,\qquad |S|\le h|L|^3/6.
\end{aligned}
```

These are ordinary Taylor bounds for the cosine and sine. Factor the differences before evaluating them to avoid interval cancellation. Now put $`G=J_j(A_j,L_j,0)+(0,\mathrm{Re}\,E,\mathrm{Im}\,E)`$. The updated remainder is $`Z_{j+1}=\lambda_j Z_j+G_3`$, with $`(A_{j+1},L_{j+1},0)=G-G_3d_{j+1}`$. This proves the enclosure by induction. At the end, subtract the initial center, read the third component in units of $`h`$, subtract its multiple of $`V_0`$ and divide the two transverse components by $`h^2`$. The verifier groups these operations coefficient by coefficient before interval evaluation and bisects only the initial longitudinal interval.

## Discovery and independent replay

The optional [search program](../research/frontier/cascade_candidates.py) solves $`F^k(P)=P`$ and $`DF^k(P)V=-1.91V`$, with $`V_3=1`$, by multiple shooting. Starting with the degenerate sine map at zero contraction, it increases the contraction to one quarter and then refines the entire periodic chain at high precision. The expanding orbit segments motivated the small transverse scale.

Run `python research/frontier/cascade.py 5 64 192` for three complete checks or omit the counts to verify all 188 rows. The independent proof uses only Python, python-flint and the compact integer table. It also checks the ordering of all intervals and both endpoints of every asserted rounding bin. No root solve or convergence assumption is part of verification.

The [diagram checker](../research/frontier/return_view.py) evaluates 65 equally spaced positions at the interval midpoint with transverse coordinates zero. It bounds each stored longitudinal output to within one millionth. The shaded comparison uses the whole-box inequalities above.
