// Standalone JavaScript. Run with Node.js. Uses BigInt intervals at 650 decimal places.
// Trimmed scientific strings are for orientation. Every acceptance test uses exact BigInt bounds.

const SCALE=10n**650n;
function decimal(s){
 const [mantissa,ex="0"]=String(s).toLowerCase().split("e");
 const [integer,fraction=""]=mantissa.split(".");
 const z=BigInt(integer+fraction), power=650+Number(ex)-fraction.length;
 if(power<0)throw Error("decimal has too many digits");
 return z*10n**BigInt(power);
}
function floor(a,b){if(b<0n)return floor(-a,-b);return a/b-((a<0n&&a%b!==0n)?1n:0n);}
const ceil=(a,b)=>-floor(-a,b);
const min=(...a)=>a.reduce((x,y)=>x<y?x:y);
const max=(...a)=>a.reduce((x,y)=>x>y?x:y);
const abs=a=>a<0n?-a:a;
const point=x=>[x,x];
const exact=s=>point(decimal(s));
const add=(a,b)=>[a[0]+b[0],a[1]+b[1]];
const neg=a=>[-a[1],-a[0]];
const sub=(a,b)=>add(a,neg(b));
function mul(a,b){const p=a.flatMap(x=>b.map(y=>x*y));return [floor(min(...p),SCALE),ceil(max(...p),SCALE)];}
function div(a,b){if(b[0]<=0n&&b[1]>=0n)throw Error("denominator");return [min(...a.flatMap(x=>b.map(y=>floor(x*SCALE,y)))),max(...a.flatMap(x=>b.map(y=>ceil(x*SCALE,y))))];}
const divideInt=(a,n)=>[floor(a[0],n),ceil(a[1],n)];
const magnitude=a=>max(abs(a[0]),abs(a[1]));
const mid=a=>(a[0]+a[1])/2n;
const expand=(a,h)=>[a[0]-h,a[1]+h];
const sum=a=>a.reduce(add,exact(0));
const mm=(a,b)=>a.map(row=>b[0].map((_,j)=>sum(row.map((v,k)=>mul(v,b[k][j])))));
const mv=(a,b)=>a.map(row=>sum(row.map((v,k)=>mul(v,b[k]))));
const minus=(a,b)=>a.map((row,i)=>row.map((v,j)=>sub(v,b[i][j])));
const eye=()=>Array.from({length:3},(_,i)=>Array.from({length:3},(_,j)=>exact(i===j?1:0)));
const matrixNorm=M=>max(...M.map(row=>row.map(magnitude).reduce((a,b)=>a+b,0n)));
const vecNorm=v=>max(...v.map(magnitude));
function trig(a){
 const center=mid(a), range=max(center-a[0],a[1]-center);
 const t=divideInt(point(center),32n);
 const A=magnitude(t);
 if(A>SCALE)throw Error("Taylor bound");
 const t2=mul(t,t);
 let s=t,c=exact(1),ts=t,tc=exact(1),remainder=SCALE;
 for(let k=1n;k<=256n;k++){
   ts=divideInt(neg(mul(ts,t2)),(2n*k)*(2n*k+1n));
   tc=divideInt(neg(mul(tc,t2)),(2n*k)*(2n*k-1n));
   s=add(s,ts);c=add(c,tc);
   remainder=ceil(remainder,(2n*k-1n)*(2n*k));
   if(remainder<=2n)break;
 }
 // Both polynomial truncations have remainder at most 1/(2k)! on |t|<=1.
 s=expand(s,remainder);c=expand(c,remainder);
 for(let k=0;k<5;k++)[s,c]=[mul(exact(2),mul(s,c)),sub(mul(c,c),mul(s,s))];
 return [expand(s,range),expand(c,range)];
}
function step(p,r){
 const [x,y,u]=p, one=exact(1), b=exact(".96"), R=sub(one,r);
 const U=add(mul(r,u),mul(R,add(mul(x,x),mul(y,y)))), w=add(one,U);
 const [s,c]=trig(sub(exact("2.7"),div(exact("27"),w)));
 const X=add(one,mul(b,sub(mul(x,c),mul(y,s)))), Y=mul(b,add(mul(x,s),mul(y,c)));
 const g=[mul(mul(exact(2),R),x),mul(mul(exact(2),R),y),r], h=div(exact("27"),mul(w,w));
 const hx=neg(mul(Y,h)),hy=mul(sub(X,one),h);
 return [[X,Y,U],[[mul(b,c),neg(mul(b,s)),exact(0)].map((v,j)=>add(v,mul(hx,g[j]))),[mul(b,s),mul(b,c),exact(0)].map((v,j)=>add(v,mul(hy,g[j]))),g]];
}
function cycle(p,r,n){
 let D=eye();const orbit=[];
 for(let i=0;i<n;i++){orbit.push(p);const [w,J]=step(p,r);p=w;D=mm(J,D);}
 return {p,D,orbit};
}
function solve(A,b){
 A=A.map((row,i)=>[...row.map(mid),mid(b[i])]);
 for(let j=0;j<3;j++){
   let k=j;for(let i=j+1;i<3;i++)if(abs(A[i][j])>abs(A[k][j]))k=i;
   [A[j],A[k]]=[A[k],A[j]];
   const v=A[j][j];A[j]=A[j].map(x=>x*SCALE/v);
   for(let i=0;i<3;i++)if(i!==j){const f=A[i][j];A[i]=A[i].map((x,k)=>x-f*A[j][k]/SCALE);}
 }
 return A.map(row=>point(row[3]));
}
const sci=v=>{if(v===0n)return "0";const s=v.toString();return s[0]+"."+s.slice(1,9)+"e"+(s.length-1-650);};
function certify(seed,rstr,n,radius,refine){
 const r=exact(rstr), h=decimal(radius);let p=seed.map(exact), iterations=0;
 for(;iterations<refine;iterations++){
   const C=cycle(p,r,n), e=C.p.map((x,j)=>sub(x,p[j]));
   if(vecNorm(e)<h/10n)break;
   const d=solve(minus(C.D,eye()),e);
   p=p.map((v,j)=>point(mid(sub(v,d[j]))));
 }
 const center=cycle(p,r,n), box=cycle(p.map(x=>expand(x,h)),r,n), J0=minus(center.D,eye());
 const col=eye().map((_,j)=>solve(J0,eye().map(row=>row[j])));
 const B=col.map((_,i)=>col.map(row=>row[i]));
 const R=minus(eye(),mm(B,minus(box.D,eye()))), rho=matrixNorm(R);
 const shift=vecNorm(mv(B,center.p.map((x,j)=>sub(x,p[j]))));
 const rad=shift+ceil(rho*h,SCALE);
 let M=eye(),k=0,factor=SCALE;
 for(;k<128&&factor>=SCALE;){M=mm(box.D,M);k++;factor=matrixNorm(M);if(factor>100000n*SCALE)break;}
 let separation=null;
 for(let i=0;i<n;i++)for(let j=i+1;j<n;j++){
   const gaps=box.orbit[i].map((x,l)=>max(x[0]-box.orbit[j][l][1],box.orbit[j][l][0]-x[1],0n));
   const g=max(...gaps);separation=separation===null?g:min(separation,g);
 }
 const digits=p.map(([x])=>{const s=abs(x).toString().padStart(651,"0");return (x<0n?"-":"")+s.slice(0,-650)+"."+s.slice(-650);});
 return {r:rstr,n,radius,iterations,precondNorm:sci(rho),centerShift:sci(shift),imageRadius:sci(rad),strict:rad<h && rho<SCALE,minimal:separation>0n,attraction:factor<SCALE,power:k,factor:sci(factor),gap:sci(separation),digits,box};
}

function cross(a,b){
 let gap=null;
 for(const p of a.box.orbit)for(const q of b.box.orbit){
 const distance=max(...p.map((x,j)=>max(x[0]-q[j][1],q[j][0]-x[1],0n)));
 gap=gap===null?distance:min(gap,distance);
 }return gap;
}

const jobs = [
  [
    ".1",
    6,
    [
      "3.84807232550793181819798883709756758687934891931286526807344",
      "2.11071882213973925383653505052845094614984207478204433731174",
      "13.0308809249919524910637392417448800755531543353507526400672"
    ],
    "1e-42",
    0
  ],
  [
    ".1",
    18,
    [
      "-1.58125944673347960756553391736233107296624655291584514937169",
      "1.11505049037557768220071867471969093677471266052554799239877",
      "9.34319091094530709744237807224747749140303533358141098302944"
    ],
    "1e-42",
    0
  ],
  [
    ".09616",
    36,
    [
      ".261073026587252",
      "4.084153245883245",
      "18.088031455379646"
    ],
    "1e-100",
    12
  ],
  [
    ".0954",
    72,
    [
      ".210260652342599",
      "4.081587469496281",
      "18.156611756707093"
    ],
    "1e-130",
    12
  ],
  [
    ".095355",
    144,
    [
      "-.419561338427612",
      "3.901598083981637",
      "18.179178308753820"
    ],
    "1e-215",
    12
  ],
  [
    ".095346",
    6,
    [
      "3.8474927809744597",
      "2.122302065835723",
      "13.104070180406307"
    ],
    "1e-100",
    12
  ],
  [
    ".095346",
    288,
    [
      "3.591542070437577",
      "-.960927439119502",
      "7.910650946206725"
    ],
    "1e-305",
    12
  ],
  [".0953431326",6,["3.84745342017872245433055896559408831388026510148262505852300040684","2.12443446703879909461775592480317943024598288499107222488084001107","13.11870220831328280670676944492862579929838949707821771829828504809"],"1e-100",9]
];
const runs = jobs.map(([r, n, seed, radius, steps]) =>
  certify(seed, r, n, radius, steps)
);
for (const run of runs) {
  if (!run.strict || !run.attraction || !run.minimal) {
    throw Error("Certificate failed for r=" + run.r + ", period=" + run.n);
  }
  const {box, digits, ...summary} = run;
  console.log(JSON.stringify(summary));
}
for (const [i,j] of [[0,1],[5,6]]) {
  const gap = cross(runs[i],runs[j]);
  if (gap <= 0n) throw Error("Cycle separation failed.");
  const phaseSeparation = sci(gap);
  console.log(JSON.stringify({r:runs[i].r, periods:[runs[i].n,runs[j].n],phaseSeparation}));
}

