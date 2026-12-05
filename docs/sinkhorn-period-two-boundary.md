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

Differentiating along the curve gives a tangent multiplier +1 for the second iterate. Its determinant is 0.81 from the exact per-step determinant (1−α)²(1−β). If its trace is −0.81, its two other multipliers are −1 and −0.81. Numerically the trace plus 0.81 changes sign between t = 0.180 and 0.181, with a zero near 0.1806121617. The neutral +1 is present throughout the curve, so this is not the standard isolated period-doubling setting.

Damped Newton on the fourth iterate, using analytic derivatives, gives a nearby exact-closure candidate at each sampled positive row-rate offset. The table shows the Euclidean separation from its second iterate in the same coordinates. These are numerical roots, not validated enclosures.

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
