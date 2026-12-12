// Shared interval propagation. Each translation unit supplies an outward
// interval type I and its scalar, time order and trigonometric constants.
// The decimal literals in p and g are the archived binary64 numbers, even
// when the rest of the computation uses binary128.
#pragma once

pair<I,I> trig(I q){
    check(q.mag()<200 && q.valid(),"angle");
    Real c=q.mid();int k=nearest(c/1.5707963267948966);
    I a=I(k*1.5707963267948966);
    I x=I(c)-a+(a-I(.5*k)*piMain)-I(.5*k)*piTail;
    check(x.mag()<=1,"reduction");
    I x2=-x*x, co=1,si=1;
    for(int j=TrigOrder;j>=2;j-=2){
        co=1+x2*co/I(j*(j-1));si=1+x2*si/I(j*(j+1));
    }
    I e=sym((q-I(c)).mag())+sym(TrigError);
    co=co+e;si=si*x+e;
    if(k&2){co=-co;si=-si;}
    if(k&1)return {-si,co};
    return {co,si};
}
template<class T> using V = array<T,3>;
using vec=V<I>;
using mat=V<vec>;
template<class T,class U> V<T> operator*(V<T> a,U b){
    for(auto &x:a)x=x*b;
    return a;
}
template<class T> V<T> operator+(V<T> a,V<T> b){
    for(int i=0;i<3;i++)a[i]=a[i]+b[i];
    return a;
}
template<class T> V<T> operator-(V<T> a,V<T> b){
    for(int i=0;i<3;i++)a[i]=a[i]-b[i];
    return a;
}
I dot(vec a,vec b){return a[0]*b[0]+a[1]*b[1]+a[2]*b[2];}
mat transpose(mat m){for(int i=0;i<3;i++)for(int j=0;j<i;j++)swap(m[i][j],m[j][i]);return m;}
vec action(mat a,vec b){return {dot(a[0],b),dot(a[1],b),dot(a[2],b)};}
mat compose(mat a,mat b){mat m=transpose(b);for(auto &u:m)u=action(a,u);return transpose(m);}
mat eye(){return {vec{1,0,0},vec{0,1,0},vec{0,0,1}};}
vec cross(vec a,vec b){return {a[1]*b[2]-a[2]*b[1],a[2]*b[0]-a[0]*b[2],a[0]*b[1]-a[1]*b[0]};}
vec mid(vec a){for(auto &v:a)v=v.mid();return a;}
mat mid(mat a){for(auto &v:a)v=mid(v);return a;}
vec symmetrize(vec a){for(auto &v:a){check(v.valid(),"width");v=sym(v.mag());}return a;}
mat inverse(mat a){
    auto b=transpose(a);
    mat c={cross(b[1],b[2]),cross(b[2],b[0]),cross(b[0],b[1])};
    return c*inverse(dot(c[0],b[0]));
}
vec unit(vec a){return mid(a*(1/approxRoot(dot(a,a).mid())));}
mat qr(mat m){
    auto t=transpose(m);
    vec u=unit(mid(t[0]));
    vec w=unit(mid(cross(u,mid(t[1]))));
    vec v=mid(cross(w,u));
    return transpose({u,v,w});
}
// First-order automatic differentiation over intervals.
struct D {
    I v;vec d;
    D()=default;
    D(I a):v(a),d{0,0,0}{}
    D(I a,vec b):v(a),d(b){}
};
D operator+(D a,D b){return {a.v+b.v,a.d+b.d};}
D operator-(D a,D b){return {a.v-b.v,a.d-b.d};}
D operator*(D a,D b){return {a.v*b.v,a.d*b.v+b.d*a.v};}
D operator*(D a,I b){return {a.v*b,a.d*b};}
D operator*(I a,D b){return b*a;}
D inverse(D a){I r=inverse(a.v);return {r,a.d*(-r*r)};}
pair<D,D> trig(D q){auto [c,s]=trig(q.v);return {D(c,q.d*(-s)),D(s,q.d*c)};}
V<D> withJac(vec a){return {D(a[0],{1,0,0}),D(a[1],{0,1,0}),D(a[2],{0,0,1})};}
mat Jac(V<D> a){return {a[0].d,a[1].d,a[2].d};}
vec val(V<D> a){return {a[0].v,a[1].v,a[2].v};}

#ifndef VARIABLE_RESONANCE
const I p[]={
    7.,1.202576906027744,-0.5732787999438418,-0.8140901063542096,
    1.7370637864372105,-0.17822146970368546,0.7027899675496161,
    0.1728854718184622,-0.3565729815035729,-1.6408334890398675
};
#endif
const I g[]={
    0.8086364551399577,-0.3706959577272705,1.1499904071282643,
    -4.472269867160567,34.6020655489276,336.89215001796373
};
I graph(I z){I a=g[5];for(int i=4;i>=0;i--)a=g[i]+(z-I(.99))*a;return a;}
I slope(I z){I a=g[5]*5;for(int i=4;i>=1;i--)a=g[i]*i+(z-I(.99))*a;return a;}
I radial(I r){return r*sqrtI(I(2)/(I(1)+r*r));}
I native(I l){return l/sqrtI(I(2)-l*l);}
I dsdr(I r){auto a=sqrtI(I(2)/(I(1)+r*r));return a/(I(1)+r*r);}
I drds(I l){I v=I(2)-l*l;return I(2)/(v*sqrtI(v));}

template<class T> T conv(const T *a,const T *b,int k){
    T u=a[0]*b[k];for(int i=1;i<=k;i++)u=u+a[i]*b[k-i];return u;
}
#ifdef HARMONIC
#include "flow_triplet_series.hpp"
#else
template<int N,class T> array<V<T>,N+1> series(V<T> a){
    // l=sqrt(2*r^2/(1+r^2)), z, q=symmetry order times angle. Returns time coefficients.
    T l[N+1],z[N+1],q[N+1],s[N],c[N],u[N],b[N],w[N],w2[N];
    T wc[N],ws[N],phase[N],f[N],v[N],dq[N];
    l[0]=a[0];z[0]=a[1];q[0]=a[2];
    auto cs=trig(q[0]);c[0]=cs.first;s[0]=cs.second;
    for(int k=0;k<N;k++){
        if(k){
            c[k]=I(-1)*conv(s,dq,k-1)*inverse(I(k));
            s[k]=conv(c,dq,k-1)*inverse(I(k));
        }
        u[k]=conv(l,l,k);
        // b=1/(2-u)
        if(k==0)b[k]=inverse(T(I(2))-u[0]);
        else b[k]=conv(u+1,b,k-1)*b[0];
        w2[k]=conv(u,u,k);
#ifdef VARIABLE_RESONANCE
        w[k]=p[0].lo()==7 ? conv(w2,l,k) : conv(w2,u,k);
#else
        w[k]=conv(w2,l,k);
#endif
        wc[k]=conv(w,c,k);ws[k]=conv(w,s,k);
        phase[k]=phaseC*wc[k]-phaseS*ws[k];
        f[k]=p[2]*z[k]+p[6]*wc[k];
        if(!k)f[0]=f[0]+T(p[1]);
        v[k]=I(2)*f[k]-conv(u,f,k)-u[k];
        I inv=inverse(I(k+1));
        l[k+1]=conv(l,v,k)*(inv*I(.5));
        z[k+1]=((-p[7])*z[k]+p[8]*u[k]+p[9]*conv(u,phase,k)-T(k?I(0):p[8]))*inv;
        dq[k]=p[0]*(p[4]*z[k]+p[5]*(I(2)*b[k]-T(k?I(0):I(1)))-p[6]*ws[k]+T(k?I(0):p[3]));
        q[k+1]=dq[k]*inv;
    }
    array<V<T>,N+1> A;
    for(int i=0;i<=N;i++)A[i]={l[i],z[i],q[i]};
    return A;
}



#endif
const Real h=.015625;
struct Tube {
    vec x,f;
    mat variational;
};
Tube tube(vec x,I dt){
    vec pad=symmetrize(series<1>(x)[1]*dt);
    V<D> ft;
    vec b;
    for(int k=0;k<8;k++){
        b=x+pad*I(1.4)+vec{sym(1e-8),sym(1e-8),sym(1e-8)};
        ft=series<1>(withJac(b))[1];
        vec r=val(ft)*dt;
        bool good=true;
        for(int i=0;i<3;i++){
            I image=x[i]+r[i];
            if(!(b[i].lo()<image.lo() && image.hi()<b[i].hi()))good=false;
        }
        if(good)break;
        check(k<7,"tube");
        pad=symmetrize(r);
    }
#ifndef HARMONIC
    check(b[0].lo()>0,"polar domain");
#endif
    mat jac=Jac(ft)*dt;
    // Weighted infinity norm in (l,z,q/5).
    Real w[]={1,1,5};
    Real L=0;
    for(int i=0;i<3;i++){
        I r=0;
        for(int j=0;j<3;j++)r=r+I(jac[i][j].mag())*I(w[j])/I(w[i]);
        L=max(L,r.hi());
    }
    check(L<.95,"lip");
    // Sum a geometric majorant for the state transition matrix minus I.
    mat V=eye();
    I r=I(L)/(I(1)-I(L));
    for(int i=0;i<3;i++)for(int j=0;j<3;j++)V[i][j]=V[i][j]+sym((r*I(w[i])/I(w[j])).hi());
    return {b,val(ft),V};
}
struct Set {
    vec c;
    mat A,B;
    vec radius,error;  // A * radius + B * error
    mat tangents; // B * tangents = total derivative
    vec box() const{return c+(action(A,radius)+action(B,error));}
};
struct Step {
    array<vec,N+1> point;
    array<mat,M+1> derivative;
    Tube slab;
    // Taylor remainders for a point and a whole family of Jacobians.
    // The latter requires the in-step variational factor at the remainder time.
    Step(Set X,I dt){
        vec x=X.box();
        slab=tube(x,dt);
        auto coarse=series<N>(slab.x);auto precise=series<N-1>(X.c);
        for(int j=0;j<N;j++)point[j]=precise[j];
        point[N]=coarse[N];
        auto pd=series<M-1>(withJac(x));auto cd=series<M>(withJac(slab.x));
        for(int j=0;j<M;j++)derivative[j]=Jac(pd[j]);
        derivative[M]=compose(Jac(cd[M]),slab.variational);
    }
    vec at(I t) const{
        vec u=point[N];for(int j=N-1;j>=0;j--)u=point[j]+u*t;return u;
    }
    mat J(I t) const{
        mat m=derivative[M];for(int j=M-1;j>=0;j--)m=derivative[j]+m*t;return m;
    }
    Set advance(Set X,I t,bool tangents=false) const {
        // The linear basis Q only needs to be invertible. Enclose its inverse
        // explicitly and transport uncertainty through Q^{-1} Dphi B.
        vec c=at(t);
        mat j=J(t),a=compose(j,X.A),b=compose(j,X.B);
        mat u=mid(a),q=qr(b),qi=inverse(q),L=compose(qi,b);
        vec r=action(qi,(c-mid(c))+action(a-u,X.radius))+action(L,X.error);
        return {mid(c),u,q,X.radius,symmetrize(r),tangents?compose(L,X.tangents):eye()};
    }
};
Real localTime(Step &s,I target){
    Real t=h*.5;
    for(int k=0;k<4;k++){
        vec x=s.at(t);
        t=clamp(t+(target.mid()-x[2].mid())/series<1>(x)[1][2].mid(),Real(0),h);
    }
    check(t>=0 && t<=h,"time guess");
    return t;
}
Set entry(vec bounds){
    auto c=mid(bounds);vec U=unit(series<1>(c)[1]),W=unit(cross(U,eye()[0]));
    mat B=transpose({U,mid(cross(W,U)),W});
    return {c,eye(),B,{0,0,0},symmetrize(action(inverse(B),bounds-c)),eye()};
}
