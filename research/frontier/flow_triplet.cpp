// Case 2479, validated section contraction and ambient isotopy to the
// archived integer diagrams. See docs/frontier-flow-bands.md.
#include "flow_eight_intervals.hpp"
#define HARMONIC
using Real=double;
constexpr int N=14,M=9,TrigOrder=20;
constexpr Real TrigError=2e-20;
int nearest(Real x){return lround(x);}
Real approxRoot(Real x){return sqrt(x);}
#include "flow_eight_solver.hpp"
vec start={-.08935622640505653,-2.5201929412988795,-1.0271191060229663};
#include <vector>
I hull(I a,I b){return _mm_max_pd(a.z,b.z);}
vec hull(vec a,vec b){return {hull(a[0],b[0]),hull(a[1],b[1]),hull(a[2],b[2])};}
vec perm(vec p){return {p[1],p[2],p[0]};}
bool disjoint(vec a,vec b){
    for(int i=0;i<3;i++)if(a[i].hi()<b[i].lo()||b[i].hi()<a[i].lo())return true;
    return false;
}
// gamma(t) lies in x+t*dx for 0 <= t <= 1 on this step. The polygon
// point is p+t*dp. Scalar bilinearity makes the four corners sufficient.
struct Piece {
    vec x,dx,p,dp;
    vec at(double t,double u) const {
        return (x+dx*I(t))*(I(1)-I(u))+(p+dp*I(t))*I(u);
    }
    vec box(I t,I u) const {
        return hull(hull(at(t.lo(),u.lo()),at(t.hi(),u.lo())),
                    hull(at(t.lo(),u.hi()),at(t.hi(),u.hi())));
    }
    Piece rotate() const{return {perm(x),perm(dx),perm(p),perm(dp)};}
};
const int nv=640;
vector<Piece> a,b;
I unitI(0,1);
double read(){double x;check(scanf("%la",&x)==1,"input");return x;}
void assignPolygon(){
    vec link[nv],knot[nv];
    for(int i=0;i<nv;i++){
        for(auto &x:link[i])x=read();
        for(auto &x:knot[i])x=read();
    }
    I s=I(read())/I(1000000000),r=I(read())/I(1000000000);
    vec shift={read(),read(),read()};
    // Matching only selects a reparameterization. The isotopy checks
    // are independent of whether the chosen vertices really are nearest.
    int index[nv+1];vec vertices[nv+1];
    index[0]=0;index[nv]=int(a.size());
    for(int i=0;i<nv;i++){
        vertices[i]=hull(link[i]*s,shift+knot[i]*r);
        if(!i)continue;
        int best=-1;
        double err=1e20;
        for(int j=index[i-1]+1;j<int(a.size());j++){
            auto d=a[j].x-vertices[i];
            double norm=dot(d,d).hi();
            if(norm<err){best=j;err=norm;}
        }
        check(best>=0&&err<.0005,"vertex matching");
        index[i]=best;
    }
    vertices[nv]=vertices[0];
    for(int i=0;i<nv;i++){
        vec dp=(vertices[i+1]-vertices[i])*inverse(I(index[i+1]-index[i]));
        for(int j=index[i];j<index[i+1];j++){
            a[j].p=vertices[i]+dp*I(j-index[i]);
            a[j].dp=dp;
        }
    }
    for(auto &u:a)b.push_back(u.rotate());
}
// A common strictly monotone coordinate suffices on any short subarc.
bool ordered(int i,int j,int n){
    if(j-i>n/2){swap(i,j);j+=n;}
    if(j-i>250)return false;
    vec signs=hull(a[i].dx,a[i].dp);
    for(int k=i+1;k<=j;k++){
        auto &u=a[k%n];
        signs=hull(signs,hull(u.dx,u.dp));
    }
    for(auto v:signs)if(v.hi()<0||v.lo()>0)return true;
    return false;
}
long calls=0;
bool separate(const Piece &a,const Piece &b,I s,I t,I x,int depth){
    calls++;
    if(disjoint(a.box(s,x),b.box(t,x)))return true;
    if(depth>32)return false;
    int which=depth%3;
    auto u=which==0?x:which==1?s:t;
    double m=u.mid();I l(u.lo(),m),r(m,u.hi());
    if(which==0)return separate(a,b,s,t,l,depth+1)&&separate(a,b,s,t,r,depth+1);
    if(which==1)return separate(a,b,l,t,x,depth+1)&&separate(a,b,r,t,x,depth+1);
    return separate(a,b,s,l,x,depth+1)&&separate(a,b,s,r,x,depth+1);
}
void verify(){
    assignPolygon();
    vector<vec> boxes,other;
    for(auto &u:a)boxes.push_back(u.box(unitI,unitI));
    for(auto &u:b)other.push_back(u.box(unitI,unitI));
    int n=int(a.size());
    for(int i=0;i<n;i++){
        check(ordered(i,i,n)&&ordered(i,(i+1)%n,n),"local graph");
        for(int j=i+1;j<n;j++){
            if(disjoint(boxes[i],boxes[j])||ordered(i,j,n))continue;
            check(separate(a[i],a[j],unitI,unitI,unitI,0),"self intersection");
        }
        for(int j=0;j<n;j++){
            if(disjoint(boxes[i],other[j]))continue;
            check(separate(a[i],b[j],unitI,unitI,unitI,0),"link intersection");
        }
    }
    printf("pieces %d subdivisions %ld\n",n,calls);
}

int main(){
 _mm_setcsr(_MM_MASK_MASK | _MM_ROUND_UP);
 check((I(1)/I(3)).lo()<(I(1)/I(3)).hi(),"rounding");
 printf("inputs");
 for(auto v:pars)printf(" %a",v.lo());
 for(auto v:start)printf(" %a",v.lo());
 printf(" %a %a %a\n",piMain.lo(),piTail.lo(),piTail.hi());
 auto X=entry(start);
 double r=1e-9;
 X.radius={sym(r),0,sym(r)};
 X.tangents=inverse(X.B);
 double dt=h/2;
 I level=start[1];
 for(double t=0;t<95;t+=dt){
    auto S=Step(X,I(0,dt));

    if(t>94.58&&S.at(dt)[1].mid()>level.mid()){
       double u=dt*.5;
       for(int j=0;j<5;j++){
          vec x=S.at(u);
          u=clamp(u+(level.mid()-x[1].mid())/series<1>(x)[1][1].mid(),0.,dt);
       }
       check(u>=0 && u<=dt,"event time");
       auto Y=S.advance(X,u,true);
       auto b=Y.box();
       double w=(b[1]-level).mag()+1e-12;
       auto E=tube(b,sym(w));
       check(E.f[1].lo()>1 && w>(b[1]-level).mag(),"gate");
       mat P=eye();
       for(int i:{0,2})P[i][1]=-E.f[i]/E.f[1];
       P[1][1]=0;
       auto delta=action(P,Y.c-start)+action(compose(P,Y.A),Y.radius)+action(compose(P,Y.B),Y.error);
       auto M=compose(compose(P,compose(E.variational,Y.B)),Y.tangents);
       for(int i:{0,2}){
           check(delta[i].mag()<(I(.16)*r).lo(),"strict section return");
           check((I(M[i][0].mag())+I(M[i][2].mag())).hi()<.15,"derivative norm");
       }
       I length=I(u)+sym(w);
       check(length.lo()>0 && length.hi()<dt,"end bracket");
       I period=I(t)+length;
       printf("period %a %a\n",period.lo(),period.hi());
       a.push_back({X.box(),S.slab.f*length,{},{}});
       verify();
       unsigned state=_mm_getcsr();
       check((state & (0x8040 | _MM_ROUND_MASK))==_MM_ROUND_UP &&
             !(state & (_MM_EXCEPT_INVALID|_MM_EXCEPT_DIV_ZERO|_MM_EXCEPT_OVERFLOW)),
             "arithmetic environment");
       puts("complete");
       return 0;
    }
    a.push_back({X.box(),S.slab.f*I(dt),{},{}});
    X=S.advance(X,dt,true);
 }
 throw runtime_error("no return");
}
