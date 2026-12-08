// Run with Node.js >= 16: node ikeda-fixed-point-classification.js
// Reproduces the root count and strict linear stability windows for the exact
// parameters b=.96, theta=2.7, c=27, for all 0<=r<1.
// The spin phase is theta-c/(1+u). For equilibria, z=1/(1-b*exp(i*phase));
// u=|z|² is equivalent to u*(1+b²-2*b*cos(phase))-1=0.
// Printed decimal endpoints are for display only. All decisions use integers.
// All reported brackets are decimal strings, with outward-rounded endpoints.
function certify() {
// Fixed-point interval arithmetic: endpoints scaled by 10^45. No binary floats in checks.
const D=10n**45n, A=(a,b=a)=>[a,b], integer=n=>A(BigInt(n)*D);
const floor=(a,b)=>{if(b<0n){a=-a;b=-b}return a/b-(a%b<0n?1n:0n)};
const ceil=(a,b)=>-floor(-a,b), q=(a,b)=>A(floor(BigInt(a)*D,BigInt(b)),ceil(BigInt(a)*D,BigInt(b)));
const add=(a,b)=>A(a[0]+b[0],a[1]+b[1]), neg=a=>A(-a[1],-a[0]), sub=(a,b)=>add(a,neg(b));
const min=p=>p.reduce((x,y)=>x<y?x:y),max=p=>p.reduce((x,y)=>x>y?x:y);
const mul=(a,b)=>{let p=a.flatMap(x=>b.map(y=>x*y));return A(floor(min(p),D),ceil(max(p),D))};
const sig=a=>a[0]>0n?1:a[1]<0n?-1:0;
const div=(a,b)=>{if(!sig(b))throw Error('zero divisor');let p=a.flatMap(x=>b.map(y=>[x*D,y]));return A(min(p.map(([x,y])=>floor(x,y))),max(p.map(([x,y])=>ceil(x,y))))};
const intdiv=(a,n)=>A(floor(a[0],BigInt(n)),ceil(a[1],BigInt(n)));
const abs=n=>n<0n?-n:n;
function trig(box,sine){
 const m=(box[0]+box[1])/2n, width=max([m-box[0],box[1]-m]);
 if(abs(m)>25n*D)throw Error('bad Taylor range');
 const x=A(m), nx2=neg(mul(x,x)); let term=sine?x:integer(1), sum=term;
 // Use 100 terms. The omitted series is alternating with decreasing magnitudes
 // here (|x|<=25), so the first omitted monomial bounds the point Taylor remainder.
 for(let k=1;k<=100;k++){let j=2*k+(sine?1:0);term=intdiv(mul(term,nx2),j*(j-1));if(k<100)sum=add(sum,term)}
 const pad=width+max(term.map(abs));return A(sum[0]-pad,sum[1]+pad);
}
const one=integer(1), b=q(96,100), t=q(27,10), c=integer(27), d=mul(b,b), twob=mul(integer(2),b);
function at(u,slope){
 const v=add(one,u),p=sub(t,div(c,v)),s=mul(twob,trig(p,false)),B=sub(add(one,d),s);
 if(!slope)return sub(mul(u,B),one);
 const g=neg(div(mul(mul(mul(twob,trig(p,true)),u),c),mul(v,v)));
 return {s,g,U:sub(B,g)};
}
const todo=[A(0n,625n*D)], roots=[];let excluded=0;
while(todo.length){
 let [l,h]=todo.pop(),box=A(l,h);
 if(sig(at(box,false))){excluded++;continue}
 const sl=sig(at(A(l),false)), sh=sig(at(A(h),false)), slope=sig(at(box,true).U);
 if(sl&&sh&&slope){
  if(sl===sh){excluded++;continue}
  while(h-l>10n**12n){let m=(l+h)/2n,sm=sig(at(A(m),false));if(!sm)throw Error('indeterminate');if(sm===sl)l=m;else h=m}
  roots.push(A(l,h));continue
 }
 if(h-l<10n**36n)throw Error('unresolved');let m=(l+h)/2n;todo.push(A(m,h),A(l,m));
}
const expect=(x)=>{if(!x)throw Error('check failed')};
const fmt=x=>{
 const a=abs(x).toString().padStart(46,'0');
 return (x<0n?'-':'')+a.slice(0,-45)+'.'+a.slice(-45);
};
const bracket=x=>x.map(fmt);
const coexistenceR=q(95346,1000000);
expect(roots.length===7);
const outcomes=[];
for(const [i,u]of roots.entries()){
 const {s,g,U}=at(u,true);
 if(i%2){expect(sig(U)===-1);outcomes.push({u:bracket(u),stability:"never; real multiplier > 1"});continue}
 expect(sig(U)===1);
 const B=add(add(one,d),s), m=sub(B,g), flip=div(neg(add(B,g)),m);
 const a0=sub(one,d), a1=sub(mul(d,g),mul(a0,s)), a2=mul(d,sub(a0,g));
 const Q=r=>add(a0,mul(r,add(a1,mul(a2,r))));
 expect(sig(m)===1&&sig(a2)===1&&sig(Q(one))===1);
 const vertex=div(neg(a1),mul(integer(2),a2));
 expect(sig(vertex)===1&&sig(sub(one,vertex))===1&&sig(Q(vertex))===-1);
 function root(a,b,sa){while(b-a>10n**20n){let m=(a+b)/2n,s=sig(Q(A(m)));expect(s);if(s===sa)a=m;else b=m}return A(a,b);}
 const m0=(vertex[0]+vertex[1])/2n;expect(sig(Q(A(m0)))===-1);
 const lower=root(0n,m0,1), upper=root(m0,D,-1);
 if(i===6)expect(sig(flip)===-1);else expect(sig(sub(flip,lower))===1&&sig(sub(upper,flip))===1);
 if(i===6) {
  expect(sig(Q(coexistenceR))===-1);
  expect(sig(sub(coexistenceR,lower))===1);
}
else expect(sig(add(add(B,g),mul(m,coexistenceR)))===-1);
outcomes.push({u:bracket(u),
  stability:i===6?"[0, lower) or (upper, 1)":"(upper, 1)",
  secondSchurZero:bracket(flip),lower:bracket(lower),upper:bracket(upper)});
}
// The four upper crossings arrive in this order; the low-r window ends
// strictly earlier. Thus the stable-equilibrium count is 1,0,1,2,3,4.
const upperIndices=[0,2,6,4];
const bounds=j=>outcomes[j].upper.map(t=>BigInt(t.replace('.','')));
for(let j=1;j<upperIndices.length;j++)
 expect(bounds(upperIndices[j])[0] > bounds(upperIndices[j-1])[1]);
expect(BigInt(outcomes[6].lower[1].replace('.','')) < bounds(0)[0]);
return {excluded,allUnstableAt:"0.095346",outcomes};
}
console.log(JSON.stringify(certify(), null, 2));
