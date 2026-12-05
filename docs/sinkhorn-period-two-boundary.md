# An exact curve of two-cycles at the Sinkhorn row rate 2

The [phase-slip note](sinkhorn-phase-slip-marker.md#exact-exclusion-of-a-distinct-period-two-orbit) rules out least period two just above row relaxation 2 for the sparse kernel with rows (2,4), (3,0), (0,3) and its own marginals. At row rate exactly 2, the same iteration instead has an entire curve of two-cycles. A numerical period-four branch above 2 approaches one particular pair on that curve.

## Exact family

Write E = exp(y), H = log((2+4E)/6), and J = H−y. At row rate 2, subtracting the two row update equations in x forces H(y₀) = H(y₁). Since H is strictly increasing, a two-cycle has the same y at both points. Adding the row equations then gives the pair in coordinates (x,z,y) as (H ± t, J ± s, y), with the signs taken together and t ≥ 0 after choosing the order of the points.

For any positive column rate, the column equation now requires G(x,z) = y at each point, where G(x,z) = log(7(2+3 exp(x))/(5(4+3 exp(z)))). With h = exp(H), this gives

```math
21e^{\pm t}-15e^{\pm s}=(20E-14)/h.
```

Subtract and add the two equations to obtain

```math
s=\operatorname{arsinh}\!\left(\tfrac75\sinh t\right),\qquad
k=21\cosh t-15\cosh s
=\frac{216}{21\cosh t+15\cosh s},\qquad
E=\frac{84+2k}{120-4k}.
```

The identity for k follows by multiplying its difference and sum forms and using 21 sinh(t) = 15 sinh(s). In particular 0 < k ≤ 6, so E is positive and finite for each finite t ≥ 0. Substituting recovers both update equations; the derivation also shows that this parametrizes every finite two-cycle for this kernel at row rate 2. At t = 0 the pair is the origin; at every t > 0 its two points are distinct.

## Numerical period-four continuation at column rate 1.90

Differentiating along the curve gives a tangent multiplier +1 for the second iterate. Its determinant is 0.81 from the exact per-step determinant (1−α)²(1−β). If its trace is −0.81, its two other multipliers are −1 and −0.81. The trace plus 0.81 has a unique simple zero near t = 0.1806121617; the exact sign test is proved below. The neutral +1 is present throughout the curve, so this is not the standard isolated period-doubling setting.

Damped Newton on the fourth iterate, using analytic derivatives, gives a numerical root at each sampled positive row-rate offset. The table shows the Euclidean separation from its second iterate in the same coordinates. These are numerical roots, not validated enclosures.

| Row rate minus 2 | Distance after 2 steps | Distance divided by sqrt(offset) |
| ---: | ---: | ---: |
| 0.0195 | 0.70173813 | 5.02525 |
| 0.0001 | 0.04391619 | 4.39162 |
| 0.00001 | 0.01388048 | 4.38939 |
| 0.000001 | 0.00438917 | 4.38917 |
| 0.00000001 | 0.00043891 | 4.38915 |

At the listed offsets all measured four-step residuals are below 4e−15, while the two-step distances are nonzero and far larger. The points approach the boundary pair numerically. The distance ratios are consistent with square-root splitting; neither a local unfolding nor a causal link to the observed phase slips is proved.

## Reproduce

Run the following JavaScript with Node.js. The root at offset 0.0195 is supplied as the initial guess; the code traces it down to the boundary, not a census of all period-four points.

```js
console.log(JSON.stringify((() => {
const beta=1.9;
const norm=a=>Math.hypot(...a);
const minus=(a,b)=>a.map((v,i)=>v-b[i]);
const I=()=>[[1,0,0],[0,1,0],[0,0,1]];
const mul=(a,b)=>a.map(r=>r.map((_,j)=>r.reduce((s,v,k)=>s+v*b[k][j],0)));
const tr=a=>a.reduce((s,r,i)=>s+r[i],0);
function step(p,a){
 const [x,z,y]=p, E=Math.exp(y), H=Math.log((2+4*E)/6), d=4*E/(2+4*E), r=1-a;
 const X=r*x+a*H,Z=r*z+a*(H-y),u=3*Math.exp(X),v=3*Math.exp(Z);
 const gx=u/(2+u),gz=-v/(4+v);
 const Y=(1-beta)*y+beta*Math.log(7*(2+u)/(5*(4+v)));
 return [[X,Z,Y],[[r,0,a*d],[0,r,a*(d-1)],[beta*gx*r,beta*gz*r,1-beta+beta*a*(gx*d+gz*(d-1))]]];
}
function iterate(p,a,n){
 let D=I();
 for(let i=0;i<n;++i){const [q,J]=step(p,a);p=q;D=mul(J,D);}
 return [p,D];
}
function boundary(t){
 const s=Math.asinh(1.4*Math.sinh(t)), k=216/(21*Math.cosh(t)+15*Math.cosh(s));
 const E=(84+2*k)/(120-4*k), y=Math.log(E), H=Math.log((2+4*E)/6);
 return [[H+t,H-y+s,y],[H-t,H-y-s,y]];
}
function linear(A,b){
 A=A.map((r,i)=>[...r,b[i]]);
 for(let j=0;j<3;j++){
  let p=j;for(let i=j+1;i<3;i++)if(Math.abs(A[i][j])>Math.abs(A[p][j]))p=i;
  [A[j],A[p]]=[A[p],A[j]];
  for(let i=j+1;i<3;i++){const h=A[i][j]/A[j][j];for(let k=j;k<=3;k++)A[i][k]-=h*A[j][k];}
 }
 const x=[0,0,0];for(let i=2;i>=0;i--){let a=A[i][3];for(let j=i+1;j<3;j++)a-=A[i][j]*x[j];x[i]=a/A[i][i];}
 return x;
}
function root(p,a){
 for(let i=0;i<80;i++){
  const [q,D]=iterate(p,a,4),F=minus(q,p),d=linear(D.map((row,i)=>row.map((v,j)=>v-(i===j))),F);
  if(norm(F)<1e-14)return p;
  let found=false;
  for(let j=0;j<30;j++){const v=p.map((t,k)=>t-d[k]*2**(-j));if(norm(minus(iterate(v,a,4)[0],v))<norm(F)){p=v;found=true;break;}}
  if(!found)break;
 }
 return p;
}
const scalar=t=>tr(iterate(boundary(t)[0],2,2)[1])+0.81;
let l=.18,h=.181;for(let i=0;i<42;i++){let c=(l+h)/2;if(scalar(c)>0)l=c;else h=c;}
const t=(l+h)/2,pair=boundary(t);
const closure=[.01,.1,.18,t,.3,1,3].map(t=>{const [p,q]=boundary(t);return [t,norm(minus(step(p,2)[0],q)),norm(minus(step(q,2)[0],p))]});
const ds=Array.from({length:400},(_,i)=>.0195*(.98**i)).filter(d=>d>1e-8).concat([1e-8]); let p=[-.45182105934655,-.10144645210605,-.15913173519358],samples=[];
const targets=[.0195,1e-4,1e-5,1e-6,1e-8];
for(let d of [...new Set(ds.concat(targets))].sort((a,b)=>b-a)){const a=2+d;p=root(p,a);const f=iterate(p,a,4)[0];const gap=norm(minus(iterate(p,a,2)[0],p));if(targets.includes(d))samples.push({d,p,residual:norm(minus(f,p)),gap,scaled:gap/Math.sqrt(d)});if(norm(minus(f,p))>2e-13||gap<0.0001)throw Error(JSON.stringify({d,p,gap,residual:norm(minus(f,p))}));}
return {t,pair,endpointSigns:[scalar(.18),scalar(.181)],closure,samples};
})(), null, 2));
```

## Extension to all positive kernels of the same sparsity

Let the rows be (A,B), (C,0), (0,D) with A, B, C, D > 0, and use the kernel's own marginals.
At α = 2 and any β > 0, put a = C(B+D), b = D(A+C), and take t ≥ 0. The complete finite family is (H ± t,J ± s,y), where

```math
s=\operatorname{arsinh}((a/b)\sinh t),\quad
k=\frac{a^2-b^2}{a\cosh t+b\cosh s},\quad
E=\frac{A(B+D)(A+B+k)}{B(A+C)(A+B)-Bk}.
```

Here y = log E, H = log((A+B E)/(A+B)), and J = H−y. Indeed, the row swap argument above still applies. The two column equations become
```math
a e^{\pm t}-b e^{\pm s}
=\frac{B(A+C)E-A(B+D)}{e^H}.
```
Their difference fixes s, and their sum gives k = a cosh t−b cosh s and the displayed expression for E. The denominator of k is at least a+b, so k lies between 0 and a−b. At these endpoints the numerator and denominator of E are positive: at k = 0 this is immediate; at k = a−b = BC−AD they both equal AB(A+B+C+D). They are affine in k. Thus E is positive throughout. This also covers a = b without taking a limit. The pair at t = 0 is the origin; at every t > 0 it has least period two.

For **0 < α < 2 and 0 < β ≤ 2** there is no distinct finite two-cycle for any kernel in this family. If the two y values differ, label them so δ = y₁−y₀ > 0. The row differences are x₁−x₀ = α(H(y₁)−H(y₀))/(α−2) < 0 and z₁−z₀ = α(J(y₁)−J(y₀))/(α−2) > 0, since H increases and J decreases. The column log ratio G increases in x and decreases in z, so G₁−G₀ < 0, contradicting (2−β)δ = β(G₁−G₀). If the two y values are equal, subtracting the row equations at α ≠ 2 forces the states to coincide. Combined with the [above-2 exclusion](sinkhorn-phase-slip-marker.md#exact-exclusion-of-a-distinct-period-two-orbit), this shows that for the integer example at β = 1.90, α = 2 is the only positive row rate with distinct finite two-cycles.

## The transverse crossing is unique and simple in the integer example

For β = 19/10, the sign test for the trace can be established exactly in the variable k of the integer example:

```math
\operatorname{tr}(DF^2)+0.81=\frac{28Q(k)}{44100 L(k)},\quad
Q(k)=361k^5+6498k^4-542898k^3-1290384k^2+325146312k-1763596800,
```

where L = 311040+51120k−240k²−20k³. To derive it, put h = exp(H) = 24/(30−k), q = H′ = (42+k)/72, and S± = 2+3h exp(±t). The row derivative with respect to y is the vector v = (2q,2(q−1)). The scaled column gradient at each member is g± = β(1−2/S±,−1+20E/(7S±)), using G = y there. The Jacobian of one full iterate uses g at its image, with blocks (−I,v; −g,1−β+g·v). Multiplying these two matrices gives

```math
\operatorname{tr}(DF^2)=3-2\beta+\beta^2
\left(1-\frac{2C_0}{S_+}\right)\left(1-\frac{2C_0}{S_-}\right),
\quad C_0=2q+(1-q)20E/7=(42+k)/21 .
```

Using cosh t = (k+216/k)/42 gives S₊S₋ = L/D₀ and S₊+S₋ = M/D₀, with D₀ = 7k(30−k)² and M = 155520+20016k−960k²+4k³. Expanding yields Q above; L is positive because S₊S₋ and D₀ are positive.

At k = 0 and 6, Q has opposite signs: −1763596800 and 34789824. On [0,6], dropping the positive higher terms in Q′ and bounding the negative terms at 6 gives Q′ ≥ 251028720. Exact integer evaluation brackets the unique root between 5.866277838448 and 5.866277838449. The denominator in the formula for k strictly increases with a nonzero derivative for t > 0, so the trace crossing is unique and simple along t > 0. The tangent multiplier stays +1. At the crossing, the distinct transverse multipliers are −1 and −0.81. Since their product is 0.81, the derivative of their trace with respect to the multiplier at −1 is 1−0.81 ≠ 0, proving that it crosses −1 with nonzero speed.

This is a linear statement along the exact curve, not a proof of the nonlinear period-four unfolding or a link to the phase slips.
