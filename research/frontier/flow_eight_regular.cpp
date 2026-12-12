// Additional binary128 enclosure for the long transient from recorded start 1.
// See docs/frontier-flow-eight.md. Compile through flow_eight.py.
#include <array>
#include <cmath>
#include <cstdio>
#include <immintrin.h>
#include <limits>
#include <algorithm>
#include <stdexcept>
using namespace std;

#include <quadmath.h>
#include <cfenv>
using Real=__float128;
void check(bool good,const char *reason){if(!good)throw runtime_error(reason);}

// Direct libgcc calls keep the directed operations separate. The driver
// checks the arithmetic environment and trigonometric constants.
extern "C" Real add(Real,Real) asm("__addtf3");
extern "C" Real mul(Real,Real) asm("__multf3");
extern "C" Real divide(Real,Real) asm("__divtf3");
struct I {
    Real l,u;
    I() = default;
    I(Real v):l(v),u(v){}
    I(Real a,Real b):l(a),u(b){}
    Real lo() const{return l;}
    Real hi() const{return u;}
    Real mid() const{return (l+u)*.5;}
    Real mag() const{return max(-l,u);}
    bool valid() const{return l<=u && mag()<1e100;}
};
I operator+(I x,I y){return {-add(-x.l,-y.l),add(x.u,y.u)};}
I operator-(I x){return {-x.u,-x.l};}
I operator-(I x,I y){return x+(-y);}
I operator*(I x,I y){
    if(x.u<=0){x=-x;y=-y;}
    if(x.l>=0){
        if(y.l>=0)return {-mul(-x.l,y.l),mul(x.u,y.u)};
        if(y.u<=0)return {-mul(-x.u,y.l),mul(x.l,y.u)};
        return {-mul(-x.u,y.l),mul(x.u,y.u)};
    }
    if(y.l>=0)return {-mul(-x.l,y.u),mul(x.u,y.u)};
    if(y.u<=0)return {-mul(-x.u,y.l),mul(x.l,y.l)};
    return {-max(mul(-x.u,y.l),mul(-x.l,y.u)),max(mul(x.l,y.l),mul(x.u,y.u))};
}
I inverse(I y){
    check(y.lo()>0.&&y.valid(),"divisor");
    return {-divide(-1,y.u),divide(1,y.l)};
}
I operator/(I x,I y){return x*inverse(y);}
I sqrtI(I x){
    Real a=sqrtq(x.lo())*(1.-1.e-32Q),b=sqrtq(x.hi())*(1.+1.e-32Q);
    check(a>0 && mul(a,a)<x.lo() && -mul(-b,b)>x.hi(),"sqrt");
    return {a,b};
}
I sym(Real a){return {-a,a};}
const I piTail(1.224646799147353177226065932274e-16Q,1.224646799147353177226065932276e-16Q);
const I piMain(3.141592653589793);
I pi(){return piMain+piTail;}
const I phaseC(-.991398855308354325601697964726443Q,-.991398855308354325601697964726441Q);
const I phaseS(-.130875168360100779788889905023484Q,-.130875168360100779788889905023482Q);

constexpr int N=35, M=9, TrigOrder=36;
constexpr Real TrigError=1e-42;
int nearest(Real x){return lroundq(x);}
Real approxRoot(Real x){return sqrtq(x);}
#include "flow_eight_solver.hpp"

I elapsed=0;
Set follow(Set X,int turns,Real guess,bool fine){
    Real t=0.;
    I target=pi()*(2*turns);
    while(t<guess+1){
        Real dt=(fine&&t<.25)?h/32:((fine&&t<2)?h/4:h);
        auto S=Step(X,I(0,dt));
        if(t<guess-.25 || S.at(dt)[2].mid()<target.mid()){
            X=S.advance(X,dt);
            t+=dt;
            continue;
        }
        check(dt==h,"step too early");
        Real s=localTime(S,target);
        auto Y=S.advance(X,s);
        auto x=Y.box();
        Real w=(x[2]-target).mag()+1e-28;
        auto event=tube(x,sym(w));
        check(event.f[2].lo()>1&&w>(x[2]-target).mag(),"entry event");
        mat P=eye();
        for(int i=0;i<2;i++)P[i][2]=-(event.f[i]/event.f[2]);
        P[2][2]=0;
        vec C={Y.c[0],Y.c[1],0};
        auto T=compose(P,Y.B);
        auto c=action(P,{0,0,Y.c[2]-target});
        vec U=unit(series<1>(C)[1]);
        vec W=unit(cross(U,transpose(mid(T))[1]));
        mat B=transpose({U,mid(cross(W,U)),W});
        auto inv=inverse(B);
        auto E=symmetrize(action(inv,c)+action(compose(inv,T),Y.error));
        Set V={C,eye(),B,{0,0,0},E,eye()};
        elapsed=elapsed+I(t)+I(s)+sym(w);
        return V;
    }
    throw runtime_error("entry timeout");
}

// Print all 112 fractional bits for the independent rational check.
void emit(I a){
    check(a.valid(),"invalid result");
    for(auto x:{a.lo(),a.hi()}){
        char b[96];
        int n=quadmath_snprintf(b,sizeof b,"%.28Qa",x);
        check(n>0 && n<int(sizeof b),"output");
        printf(" %s",b);
    }
}
int main(){
    check(!fesetround(FE_UPWARD),"rounding");
    check(add(1,1e-36Q)>1 && add(-1,-1e-36Q)==-1 &&
          mul(1e-36Q,1e-36Q)>-mul(-1e-36Q,1e-36Q) &&
          divide(1,3)>-divide(-1,3),"binary128 operations");
    printf("params");
    for(auto x:p)emit(x);
    emit(I(-3.010340964085613));puts("");
    printf("trig");
    for(auto x:{phaseC,phaseS,piMain,piTail})emit(x);
    puts("");fflush(stdout);
    double x,y,z;
    check(scanf("%la %la %la",&x,&y,&z)==3,"seed");
    I a=I(x)/I(y);
    check(a.mag()<.55,"ratio");
    I v=0;
    for(int k=80;k>=0;k--)v=inverse(I(2*k+1))-v*a*a;
    I q=I(7)*(pi()*.5-a*v+sym(1e-43));
    I r=radial(sqrtI(I(x)*I(x)+I(y)*I(y)));
    Set X=entry({r,z,q});
    X=follow(X,16,14.77,true);
    X=follow(X,7,14.89,false);
    X=follow(X,3,6.75,false);
    X=follow(X,3,6.6,false);
    X=follow(X,4,7.1,false);
    for(int j=0;j<114;j++)X=follow(X,4,7.6,false);
    auto b=X.box();
    printf("regular %a %a %a",x,y,z);
    emit(elapsed);emit(b[0]);emit(b[1]);puts("");
    check(fegetround()==FE_UPWARD &&
          !fetestexcept(FE_INVALID|FE_DIVBYZERO|FE_OVERFLOW),"arithmetic environment");
    puts("complete");
}
