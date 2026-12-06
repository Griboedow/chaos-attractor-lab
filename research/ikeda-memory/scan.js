
let seed=20261206;const rng=()=>{seed^=seed<<13;seed^=seed>>>17;seed^=seed<<5;return (seed>>>0)/4294967296};
function iterate(p,b,r,t0,c){let [x,y,u]=p;let U=r*u+(1-r)*(x*x+y*y),a=t0-c/(1+U),cs=Math.cos(a),sn=Math.sin(a);return [1+b*(x*cs-y*sn),b*(x*sn+y*cs),U];}
function sqr(p){return p.reduce((s,v)=>s+v*v,0)}
function test(param,n,w,init=[0,0,0]){
 const [b,r,t0,c]=param;let [x,y,u]=init,vx=0.6,vy=0.6,vu=0.52915;let growth=0,quarter=0;
 let p=init,lo=[Infinity,Infinity,Infinity],hi=[-Infinity,-Infinity,-Infinity];let parts=[];
 for(let i=0;i<n+w;i++){
  const U=r*u+(1-r)*(x*x+y*y),a=t0-c/(1+U),cs=Math.cos(a),sn=Math.sin(a);
  const X=1+b*(x*cs-y*sn),Y=b*(x*sn+y*cs);
  const dU=r*vu+2*(1-r)*(x*vx+y*vy),da=c*dU/((1+U)*(1+U));
  const dX=b*(cs*vx-sn*vy)-Y*da,dY=b*(sn*vx+cs*vy)+(X-1)*da;
  const hn=Math.sqrt(dX*dX+dY*dY+dU*dU);vx=dX/hn;vy=dY/hn;vu=dU/hn;
  x=X;y=Y;u=U;
  if(i>=w){
   const l=Math.log(hn);growth+=l;quarter+=l;if((i-w+1)%(n/4)===0){parts.push(quarter/(n/4));quarter=0;}
   if(i%8===0){p=[x,y,u];for(let k=0;k<3;k++){lo[k]=Math.min(lo[k],p[k]);hi[k]=Math.max(hi[k],p[k]);}}
  }
 }return {param,L:growth/n,blocks:parts,lo,hi};
}
const hits=[];
for(let i=0;i<3500;i++){
 const param=[Math.round((.58+.39*rng())*100)/100,Math.round((.12+.83*rng())*100)/100,Math.round((-3+6*rng())*10)/10,Math.round(4+60*rng())];
 const q=test(param,4000,1600);
 if(q.blocks.every(a=>a>.008)&&q.L>.025)hits.push(q);
}
console.log(JSON.stringify(hits));
