// Numerical reproducibility only; not interval arithmetic. Node.js, no dependencies.

function fixedCheck(digits, rstr, n, seed) {
 const S=10n**BigInt(digits);
 const abs=x=>x<0n?-x:x;
 const dec=s=>{let [a,b=""]=String(s).split(".");return BigInt(a+b.padEnd(digits,"0"));};
 const C=dec("27"),B=dec("0.96"),T=dec("2.7"), r=dec(rstr), R=S-r;
 const mul=(a,b)=>a*b/S, div=(a,b)=>a*S/b;
 const I=[S,0n,0n,0n,S,0n,0n,0n,S];
 const norm=v=>v.reduce((m,w)=>abs(w)>m?abs(w):m,0n);
 function trans(a){let x=a/32n,s=x,c=S,ds=x,dc=S,x2=mul(x,x);for(let i=1n;i<150n;i++){ds=-mul(ds,x2)/(2n*i*(2n*i+1n));dc=-mul(dc,x2)/(2n*i*(2n*i-1n));s+=ds;c+=dc;if(ds===0n&&dc===0n)break;}for(let i=0;i<5;i++)[s,c]=[2n*mul(s,c),mul(c,c)-mul(s,s)];return [s,c];}
 function ret(p,keep=false){let L=I, phases=[];for(let i=0;i<n;i++){if(keep)phases.push(p);let [x,y,u]=p,v=mul(r,u)+mul(R,mul(x,x)+mul(y,y)),w=S+v,[s,c]=trans(T-div(C,w)),a=mul(B,mul(x,c)-mul(y,s)),b=mul(B,mul(x,s)+mul(y,c)),h=div(C,mul(w,w)),dx=2n*mul(R,x),dy=2n*mul(R,y),m=-mul(b,h),e=mul(a,h),bc=mul(B,c),bs=mul(B,s);
 let J=[bc+mul(m,dx),-bs+mul(m,dy),mul(m,r),bs+mul(e,dx),bc+mul(e,dy),mul(e,r),dx,dy,r];let K=[];for(let j=0;j<9;j++){let i3=j-j%3,k=j%3;K[j]=(J[i3]*L[k]+J[i3+1]*L[k+3]+J[i3+2]*L[k+6])/S;}L=K;p=[S+a,b,v];}return {p,L,phases};}
 function solve(A,y){A=A.map((row,i)=>[...row,y[i]]);for(let i=0;i<3;i++){let k=i;for(let j=i+1;j<3;j++)if(abs(A[j][i])>abs(A[k][i]))k=j;[A[k],A[i]]=[A[i],A[k]];let u=A[i][i];for(let j=i;j<4;j++)A[i][j]=div(A[i][j],u);for(let k=0;k<3;k++)if(k!==i){let d=A[k][i];for(let j=i;j<4;j++)A[k][j]-=mul(d,A[i][j]);}}return A.map(row=>row[3]);}
 let p=seed.map(dec);
 for(let i=0;i<5;i++){let o=ret(p),y=p.map((v,k)=>v-o.p[k]);if(norm(y)<10n**7n)break;let [a,b,c,d,e,f,g,h,j]=o.L;let z=solve([[a-S,b,c],[d,e-S,f],[g,h,j-S]],y);p=p.map((v,k)=>v+z[k]);}
 const o=ret(p,true), [a,b,c,d,e,f,g,h,j]=o.L;
 const half=n%2===0?norm(p.map((v,k)=>v-o.phases[n/2][k])):0n; 
 let phases=o.phases.sort((a,b)=>a[0]<b[0]?-1:a[0]>b[0]?1:0), gap=100n*S;
 for(let i=0;i<n;i++)for(let j=i+1;j<n;j++){ if(phases[j][0]-phases[i][0]>=gap)break;const v=norm(phases[i].map((x,k)=>x-phases[j][k]));if(v<gap)gap=v;}
 const number=x=>Number(x)/Number(S);
 return {r:rstr,n,digits,res:number(norm(p.map((v,k)=>v-o.p[k]))),trace:number(a+e+j),sigma:number(mul(a,e)-mul(b,d)+mul(a,j)-mul(c,g)+mul(e,j)-mul(f,h)),half:number(half),gap:number(gap),p:p.map(x=>{let z=abs(x).toString().padStart(digits+1,"0");return (x<0n?"-":"")+z.slice(0,-digits)+"."+z.slice(-digits);})};
}

const jobs=[
  [
    288,
    [
      "3.591767543992522",
      "-0.9605238256887922",
      "7.911068385334887"
    ],
    [
      "0.09534383417331",
      "0.09534383417337"
    ]
  ],
  [
    576,
    [
      "3.5686382577152376",
      "-0.3056442886639132",
      "7.007240477544168"
    ],
    [
      "0.09534328245543",
      "0.09534328245549"
    ]
  ],
  [
    1152,
    [
      "3.568549529166712",
      "-0.3049322756535717",
      "7.006475653261181"
    ],
    [
      "0.09534316415954",
      "0.09534316415960"
    ]
  ],
  [
    2304,
    [
      "3.5685873424308583",
      "-0.30535322555440597",
      "7.006857059777377"
    ],
    [
      "0.09534313880612",
      "0.09534313880620"
    ]
  ],
  [
    4608,
    [
      "3.5685480928334274",
      "-0.30485606134126536",
      "7.00643285637881"
    ],
    [
      "0.09534313337511",
      "0.09534313337518"
    ]
  ]
];
for(const [n,p,range] of jobs)for(const r of range){const a=fixedCheck(48,r,n,p);console.log(JSON.stringify({...a,flipApprox:1+a.trace+a.sigma}));}
const seed=["3.5686357335663312","-0.30564037282429307","7.007226691427859"], six=["3.8474927809744597","2.122302065835723","13.104070180406307"];
for(const d of [38,65])console.log(JSON.stringify(fixedCheck(d,"0.0953431326",9216,seed)));
console.log(JSON.stringify(fixedCheck(65,"0.0953431326",6,six)));
