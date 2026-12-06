// Standalone Node.js: outward-rounded fixed-point BigInt arithmetic.
const S=10n**360n;
const factorial=n=>{let p=1n;for(let i=2n;i<=n;i++)p*=i;return p;};
if(302n*S*2n**301n>=300n*factorial(301n))throw Error('exp remainder');
if(8n*S>=3n*1241n*2n**1241n)throw Error('log remainder');
const N=k=>[BigInt(k)*S,BigInt(k)*S];
function floor(a,b){if(b<0n)return floor(-a,-b);return a/b-(a%b<0n?1n:0n);}
const ceil=(a,b)=>-floor(-a,b);
const ratio=(a,b)=>[floor(BigInt(a)*S,BigInt(b)),ceil(BigInt(a)*S,BigInt(b))];
function dec(s){
 const neg=s.startsWith('-');if(neg)s=s.slice(1);
 const [a,b='']=s.split('.');
 return ratio((neg?-1n:1n)*BigInt(a+b),10n**BigInt(b.length));
}
const add=(a,b)=>[a[0]+b[0],a[1]+b[1]],neg=a=>[-a[1],-a[0]],sub=(a,b)=>add(a,neg(b));
const min=a=>a.reduce((x,y)=>x<y?x:y),max=a=>a.reduce((x,y)=>x>y?x:y);
const abs=a=>max([-a[0],a[1]]);
function mul(a,b){const p=a.flatMap(x=>b.map(y=>x*y));return [floor(min(p),S),ceil(max(p),S)];}
function div(a,b){if(b[0]<=0n&&b[1]>=0n)throw Error('zero denominator interval');return mul(a,[floor(S*S,b[1]),ceil(S*S,b[0])]);}
const scale=(a,k)=>mul(a,N(k)), q=(a,k)=>[floor(a[0],BigInt(k)),ceil(a[1],BigInt(k))];
const dot=(a,b)=>a.reduce((v,x,i)=>add(v,mul(x,b[i])),N(0));
const transpose=A=>A[0].map((_,i)=>A.map(r=>r[i]));
const mm=(A,B)=>A.map(r=>transpose(B).map(c=>dot(r,c)));
const mv=(A,b)=>A.map(r=>dot(r,b));
const id=()=>[[N(1),N(0),N(0)],[N(0),N(1),N(0)],[N(0),N(0),N(1)]];
const mid=a=>(a[0]+a[1])/2n,point=x=>[x,x];
const vm=(a,b)=>a.map((v,i)=>sub(v,b[i]));
const ma=(a,b)=>a.map((r,i)=>vm(r,b[i]));
const wnorm=v=>max(v.map(abs));
function exp(a){
 if(abs(a)>2n*S)throw Error('exponential outside certified range');
 let t=N(1),sum=t;
 for(let j=1;j<=300;j++){t=q(mul(t,a),j);sum=add(sum,t);}
 // For |a|<=2, Taylor tail <= (2^301/301!)/(1-2/302) < 1/S.
 return [sum[0]-1n,sum[1]+1n];
}
function unitLog(a){
 const z=div(sub(a,N(1)),add(a,N(1)));
 if(a[0]<=0n||abs(z)*2n>=S)throw Error('log outside certified range');
 let z2=mul(z,z),t=z,sum=t;
 for(let j=1;j<620;j++){t=mul(t,z2);sum=add(sum,q(t,2*j+1));}
 // At |z|<1/2, tail after 620 terms < 2*(1/2)^1241/(1241*(1-1/4)) < 1/S.
 return [2n*sum[0]-1n,2n*sum[1]+1n];
}
const log2=unitLog(N(2));
function log(a){
  let k=0;
  if(a[0]<=0n)throw Error('nonpositive logarithm');
  while(a[1]>2n*S){a=q(a,2);k++;}
  while(a[0]<S/2n){a=scale(a,2);k--;}
  return add(unitLog(a),scale(log2,k));
}
const alpha=ratio(4039,2000),beta=ratio(19,10),r=sub(N(1),alpha),s=sub(N(1),beta);
function step([x,z,y]){
 const e=exp(y), hh=add(N(2),scale(e,4)),h=log(q(hh,6));
 const p=div(scale(e,4),hh),u=mul(alpha,p),v=mul(alpha,sub(p,N(1)));
 const X=add(mul(r,x),mul(alpha,h)),Z=add(mul(r,z),mul(alpha,sub(h,y)));
 const ex=scale(exp(X),3),ez=scale(exp(Z),3),a=add(N(2),ex),b=add(N(4),ez);
 const Y=add(mul(s,y),mul(beta,log(div(scale(a,7),scale(b,5)))));
 const gx=mul(beta,div(ex,a)),gz=neg(mul(beta,div(ez,b)));
 return [[X,Z,Y],[[r,N(0),u],[N(0),r,v],[mul(gx,r),mul(gz,r),add(s,add(mul(gx,u),mul(gz,v)))]]];
}
function orbit(p,n){
 const states=[],I=id();let J=I;
 for(let i=0;i<n;i++){states.push(p);let y,D;try{[y,D]=step(p)}catch(e){throw Error(e.message+' at '+i+' with '+p.map(v=>v.map(number)))}p=y;J=mm(D,J);}
 return {p,J,states};
}
// The rounded inverse only chooses the fixed rational preconditioner.
// Its quality is checked independently by intervals over the whole box.
function inverse(J){
 const A=J.map((r,i)=>[...r,...id()[i]].map(mid));
 for(let j=0;j<3;j++){
  let p=j;for(let i=j+1;i<3;i++)if(abs(point(A[i][j]))>abs(point(A[p][j])))p=i;
  [A[j],A[p]]=[A[p],A[j]];const den=A[j][j];
  A[j]=A[j].map(e=>floor(e*S,den));
  for(let i=0;i<3;i++)if(i!==j){const t=A[i][j];A[i]=A[i].map((e,k)=>e-floor(t*A[j][k],S));}
 }
 return A.map(r=>r.slice(3).map(point));
}
function number(x){return Number(String(x)+'e-360');}
function fmt(n){const k=n<0n?-n:n;return (n<0n?'-':'')+String(k/S)+'.'+String(k%S).padStart(360,'0');}
const SPEC={n:138,seed:['0.355208060102801','0.536474690616847','-0.038411804207109844']};
function certify(spec){
 let p=spec.seed.map(dec).map(mid).map(point), z, B;
 for(let i=0;i<4;i++){z=orbit(p,spec.n);B=inverse(ma(z.J,id()));p=vm(p,mv(B,vm(z.p,p))).map(mid).map(point);}
 z=orbit(p,spec.n);B=inverse(ma(z.J,id()));
 const radius=S/10n**155n;
 const box=p.map(x=>[x[0]-radius,x[1]+radius]);const Z=orbit(box,spec.n);
 const shift=wnorm(mv(B,vm(z.p,p)));
 const c=max(ma(id(),mm(B,ma(Z.J,id()))).map(r=>r.reduce((s,v)=>s+abs(v),0n)));
 if(c>=2n*(S/10n**9n)||shift>=3n*(S/10n**182n)||shift+ceil(c*radius,S)>=radius)throw Error('fixed-point contraction did not certify '+[number(c),number(shift),number(radius)]);
 const differences=[];
 for(let n=1;n<spec.n;n++)if(spec.n%n===0){
   const d=max(vm(Z.states[n],box).map(v=>max([0n,v[0],-v[1]])));
   if(d<=S/1000n)throw Error('proper divisor not excluded '+n);
   differences.push({n,lowerInf:number(d)});
 }
 return {p,z,Z,shift,c,differences,radius};
}
const result=certify(SPEC);
console.log({n:SPEC.n,center:result.p.map(v=>fmt(v[0])),radius:number(result.radius),shift:number(result.shift),contraction:number(result.c),divisorChecks:result.differences});

function certifyPhase(result){
 const ds=[['9.5321383451','-6.8051391366','-12.5212672795'],['-6.2900956803','5.7301053976','1.1515290807']].map(a=>a.map(dec));
 const lo=['-0.0518565981','-0.6720895127'].map(dec),hi=['0.4765420257','-0.1640339899'].map(dec);
 const alignment=['9.0413057113','16.6581047648','-0.7839534600'].map(dec);
 const al=dec('1.7239426096');
 const at=i=>result.Z.states[(i%138+138)%138];
 const lows=['0.308','0.400','-0.030'].map(dec), highs=['0.327','0.444','-0.021'].map(dec);
 const cutoff=dec('0.0452'),maxDist=mul(cutoff,cutoff);
 let align=0;
 for(let i=0;i<1000;i++){
  const h=dot(at(i),alignment);
  if(h[0]>=al[1])align+=i%2===0?1:-1;else if(h[1]<al[0])align+=i%2===1?1:-1;else throw Error('uncertain parity alignment');
 }
 const labels=[[],[]],hits=[],prev=[-1,-1];
 for(let i=-138;i<138;i++){
  const X=at(i),j=((i%2+2)%2)^(align<0);
  const x=dot(X,ds[j]);
  const label=x[0]>=hi[j][1]?0:x[1]<=lo[j][0]?1:x[0]>lo[j][1]&&x[1]<hi[j][0]?-1:-2;
  if(label===-2)throw Error('uncertain phase label '+i);
  if(label>=0){
    const l=label^(Math.floor(i/2)&1);
    if(prev[j]>=0&&prev[j]!==l&&i>=0)labels[j].push(i);
    prev[j]=l;
  }
  if(i<0)continue;
  if(X.some((s,k)=>s[1]<lows[k][0]||s[0]>highs[k][1]))continue;
  const diff=vm(X,at(i+4)),sq=dot(diff,diff);
  if(sq[0]>maxDist[1])continue;
  if(sq[1]>maxDist[0]||X.some((s,k)=>s[0]<lows[k][1]||s[1]>highs[k][0]))throw Error('uncertain marker at '+i);
  hits.push({i,distance:sq.map(x=>Math.sqrt(number(x)))});
 }
 if(JSON.stringify(labels)!=='[[12],[15]]'||hits.length!==1||hits[0].i!==128)throw Error('unexpected phase-slip events');
 return {align,labels,hits,lead:(labels[0][0]+138-hits[0].i)-4};
}
const trace=M=>M.reduce((t,r,i)=>add(t,r[i]),N(0));
let det=mul(mul(r,r),s),D=N(1);for(let i=0;i<SPEC.n;i++)D=mul(D,det);
const T=trace(result.Z.J),Q=q(sub(mul(T,T),trace(mm(result.Z.J,result.Z.J))),2);
console.log({phase:certifyPhase(result), trace:T.map(number),q:Q.map(number),det:D.map(number)});

const realLo=dec('0.000000577'),realHi=dec('0.000000579');
const real=[realLo[0],realHi[1]];
const chi=x=>sub(mul(x,add(mul(x,sub(x,T)),Q)),D);
const pairProd=div(D,real),pairSum=sub(T,real);
const disc=sub(mul(pairSum,pairSum),scale(pairProd,4));
const modulusLo=dec('13.14'),modulusHi=dec('13.18');
if(chi(realLo)[1]>=0n||chi(realHi)[0]<=0n||disc[1]>=0n||
 pairProd[0]<mul(modulusLo,modulusLo)[1]||pairProd[1]>mul(modulusHi,modulusHi)[0])throw Error('spectrum did not certify');
console.log({stable:real.map(number),unstableModulus:pairProd.map(x=>Math.sqrt(number(x)))});
