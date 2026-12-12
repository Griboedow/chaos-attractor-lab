// Full flow and section enclosures for Case 180844 at the coexistence sample.
// See docs/frontier-flow-eight.md. Run via flow_eight.py on x86-64 with SSE2.
// Every output interval endpoint is an exact binary64, printed in hex.
#include "flow_eight_intervals.hpp"
const I phaseC(-.9913988553083545,-.9913988553083541);
const I phaseS(-.1308751683601009,-.1308751683601006);

using Real=double;
constexpr int N=14, M=8, TrigOrder=20;
constexpr Real TrigError=2e-20;
int nearest(Real x){return lround(x);}
Real approxRoot(Real x){return sqrt(x);}
#include "flow_eight_solver.hpp"

Set start(I zz,I dd){
    double d=(dd-dd.mid()).mag();
    I z=zz.mid(),r=graph(z)+dd.mid();
    vec c={radial(r),z,0};
    I lprime=dsdr(graph(zz)+dd);
    mat A={vec{lprime,lprime*slope(zz),0},vec{0,1,0},vec{0,0,0}};
    vec radii={sym(d),sym((zz-z).mag()),0};
    vec U=unit(series<1>(mid(c))[1]);
    vec W=unit(cross(U,transpose(mid(A))[1]));
    mat B=transpose({U,mid(cross(W,U)),W});
    mat Bi=inverse(B);
    vec r0=symmetrize(action(Bi,(c-mid(c))+action(A-mid(A),radii)));
    return {mid(c),mid(A),B,radii,r0,eye()};
}
struct Image {I t,z,d;};
bool contains(I a,I b){return a.lo()<=b.hi()&&b.lo()<=a.hi();}
void safeGate(Set X,Tube slab,double time){
    auto [x,f,J]=slab;
    x=X.box()+f*I(0,h);f=series<1>(x)[1];
    if(time==3.)check(x[2].lo()>(pi()*3).hi(),"first cut");
    if(time==4.25)check(x[2].hi()<(pi()*2).lo(),"second cut");
    if(time<4.25)check(x[2].hi()<(pi()*4).lo(),"large angle");
    if(time>=3.)check(x[2].lo()>pi().hi(),"small angle");
    for(int k=1;k<=5;k++)if(contains(x[2],pi()*k)){
        if(time<3.||time>=4.25)check(f[2].lo()>0,"upward");
        else check(f[2].hi()<0,"downward");
    }

    if(time<.25)check(f[2].lo()>0,"start");
    else check(x[2].lo()>0,"zero");
    if(time>6.25)check(f[2].lo()>0,"end");
    else check(x[2].hi()<(pi()*6).lo(),"early");
    if(x[1].lo()<1.001&&x[1].hi()>.9804){
        check(!contains(x[2],pi()*2)&&!contains(x[2],pi()*4),"section");
    }
}
I divergence(vec x){
    auto [l,z,q]=x;
    I u=l*l;
    return I(.5)*((I(2)-I(3)*u)*(p[1]+p[2]*z)-I(3)*u)
           -p[7]-(I(1)+I(4)*u)*p[6]*(u*u*l)*trig(q).first;
}
Image gate(Set X){
    I integral=0;
    I q=pi()*6;
    for(int k=0;k<450;k++){
        auto S=Step(X,I(0,h));
        safeGate(X,S.slab,k*h);
        if(k==0)check(S.slab.f[2].hi()<8,"initial flux");
        // Flight always lasts beyond 6.5. For later slabs also allow any
        // fraction, including zero, in case the crossing has occurred.
        I dt=k*h<6.5?I(h):I(0,h);
        integral=integral+dt*divergence(S.slab.x);
        if(S.at(h)[2].mid()<q.mid()){
            X=S.advance(X,h);continue;
        }
        double t=localTime(S,q);
        Set Y=S.advance(X,t);
        auto x=Y.box();
        double w=(x[2]-q).mag()*.25+1e-12;
        auto event=tube(x,sym(w));
        I time=I(k*h)+I(t)+sym(w);
        check(time.lo()>6.5 && time.hi()<6.8 && event.f[2].lo()>4 &&
              (I(w)*4).lo()>(x[2]-q).mag() && event.x[2].lo()>(pi()*5).hi(),"gate");
        integral=integral+I(0,w)*divergence(event.x);
        check(integral.hi()<-6,"area contraction");
        auto F=event.f;I a=drds(event.x[0]),b=slope(event.x[1]);
        // Eliminate time by using the common factor q_target - q.
        // Project whole generators before bounding their coordinate errors.
        auto project=[&](I base,I u,I v){
            I m=-(u*F[0]+v*F[1])/F[2];
            vec row={u,v,m};
            return base+m*(Y.c[2]-q)+dot(action(transpose(Y.A),row),Y.radius)
                +dot(action(transpose(Y.B),row),Y.error);
        };
        I z=project(Y.c[1],0,1);
        I d=project(native(Y.c[0])-graph(Y.c[1]),a,-b);
        return {time,z,d};
    }
    throw runtime_error("no gate");
}
void emit(I a){
    check(a.valid(),"invalid result");
    printf(" %a %a",a.lo(),a.hi());
}
I million(int a){return I(a)/I(1000000);}
I span(I a,I b){return _mm_max_pd(a.z,b.z);}
void full(int lo,int width){
    Image out{{0},{0},{0}};
    I roof(0);
    int count=0;
    for(int k=lo;k<1000500;){
        int step=(k>=992710 && k<992730)?1:4;
        int next=min(k+step,1000500);
        I range=span(million(k),million(next));
        Image r=gate(start(range,sym(million(width).hi())));
        if(k==lo)out=r;
        else out={span(out.t,r.t),span(out.z,r.z),span(out.d,r.d)};
        roof=span(roof,r.t-I(3)*(r.z-range));
        k=next;
        count++;
    }
    printf("full %d %d %d",lo,width,count);
    emit(out.t);emit(out.z);emit(out.d);emit(roof);
    puts("");fflush(stdout);
}

Set initialCycle(double r){
    vec c={.99590502216817,.86498061934567,0};
    mat A=eye();vec radius={sym(r),sym(r),0};
    vec U=unit(series<1>(c)[1]),W=unit(cross(U,eye()[0]));
    mat B=transpose({U,mid(cross(W,U)),W});
    return {c,A,B,radius,{0,0,0},inverse(B)};
}
void cycle(double r){
    Set X=initialCycle(r);
    I target=pi()*56;
    for(int k=0;k<3450;k++){

        auto S=Step(X,I(0,h));
        check(S.slab.f[2].lo()>0,"angular");
        auto [bx,bf,bJ]=S.slab;
        for(int j=1;j<28;j++){
            I wall=pi()*(2*j);
            if(!contains(bx[2],wall)||X.box()[2].lo()>wall.hi()||S.advance(X,h).box()[2].hi()<wall.lo())continue;
            double t=localTime(S,wall);
            vec x=S.advance(X,t).box();
            I l=x[0]+bf[0]/bf[2]*(wall-x[2]);
            I z=x[1]+bf[1]/bf[2]*(wall-x[2]);
            check(z.hi()<.97,"near irregular set");
            check(!contains(l,initialCycle(r).box()[0]),"same rotation");
        }
        if(S.at(h)[2].mid()<target.mid()){
            X=S.advance(X,h,true);continue;
        }
        double t=localTime(S,target);
        Set Y=S.advance(X,t,true);

        auto x=Y.box();
        double w=(x[2]-target).mag()+1e-12;
        auto event=tube(x,sym(w));
        check(event.f[2].lo()>1 && event.x[2].lo()>(pi()*54).hi() &&
              w>(x[2]-target).mag(),"cycle gate");
        mat P=eye();
        for(int i=0;i<2;i++)P[i][2]=-(event.f[i]/event.f[2]);
        P[2][2]=0;
        auto U=compose(P,Y.A),V=compose(P,Y.B);
        auto Z=(Y.c-initialCycle(r).c)+action(U,Y.radius)+action(V,Y.error);
        auto J=compose(compose(P,compose(event.variational,Y.B)),Y.tangents);
        for(int i=0;i<2;i++)Z[i]=Z[i]+P[i][2]*(Y.c[2]-target);
        printf("cycle");
        emit(I(k*h)+I(t)+sym(w));
        for(int i=0;i<2;i++){
            emit(Z[i]/I(r));
            for(int j=0;j<2;j++)emit(J[i][j]);
        }
        puts("");fflush(stdout);
        return;
    }
    throw runtime_error("cycle timeout");
}

long evals=0;
Image over(I zz,I dd,double rz,double rd){
    int n=1+int((zz.hi()-zz.lo())/(2*rz)),m=1+int((dd.hi()-dd.lo())/(2*rd));
    check(n*m<=2000,"excessive split");
    auto split=[](I x,int k,int count){
        return I(x.lo())+(I(x.hi())-I(x.lo()))*I(k,k+1)/I(count);
    };
    Image u;
    for(int i=0;i<n;i++)for(int j=0;j<m;j++){
        auto r=gate(start(split(zz,i,n),split(dd,j,m)));evals++;
        if(i==0&&j==0)u=r;
        else u={span(u.t,r.t),span(u.z,r.z),span(u.d,r.d)};
    }
    return u;
}
void faces(){
    double z;
    while(scanf("%la",&z)==1){
        // Include both the binary64 faces and the displayed decimal values.
        I x=I(z)+sym(1e-14),d=sym(million(30).hi());
        for(int k=0;k<7;k++){
            auto u=over(x,d,2e-6,3e-6);
            x=u.z;d=u.d;
        }
        check(x.valid() && d.valid(),"face");
        printf("face %a %a %a %a %a %ld\n",z,x.lo(),x.hi(),d.lo(),d.hi(),evals);fflush(stdout);
    }
}


void follow(Set X,int turns,double guess,bool fine){
    double t=0.;
    I target=pi()*(2*turns);
    while(t<guess+1){
        double dt=(fine&&t<.25)?h/32:((fine&&t<2)?h/4:h);
        auto S=Step(X,I(0,dt));
        if(t<guess-.25 || S.at(dt)[2].mid()<target.mid()){
            X=S.advance(X,dt);
            t+=dt;
            continue;
        }
        check(dt==h,"step too early");
        double s=localTime(S,target);
        auto Y=S.advance(X,s);
        auto x=Y.box();
        double w=(x[2]-target).mag()+1e-12;
        auto event=tube(x,sym(w));
        check(event.f[2].lo()>1&&w>(x[2]-target).mag(),"entry event");
        mat P=eye();
        for(int i=0;i<2;i++)P[i][2]=-(event.f[i]/event.f[2]);
        P[2][2]=0;
        vec C={Y.c[0],Y.c[1],0};
        auto T=compose(P,Y.B);
        auto c=action(P,{0,0,Y.c[2]-target});
        // This calculation starts with uncertain point data in B only.
        vec b=C+c+action(T,Y.error);
        emit(I(t)+I(s)+sym(w));
        emit(b[0]);emit(b[1]);emit(native(b[0])-graph(b[1]));
        puts("");fflush(stdout);
        return;
    }
    throw runtime_error("entry timeout");
}
void entries(){
    for(int j=0;j<9;j++){
        double x,y,z;
        int id;
        check(scanf("%d %la %la %la",&id,&x,&y,&z)==4,"seed");
        bool node=id>=10;
        I a=node?I(y)/I(x):I(x)/I(y);
        check(a.mag()<.55,"ratio");
        I v=0;
        for(int k=40;k>=0;k--)v=inverse(I(2*k+1))-v*a*a;
        I q=I(7)*((node?a*v:pi()*.5-a*v)+sym(1e-20));
        I r=radial(sqrtI(I(x)*I(x)+I(y)*I(y)));
        Set X=entry({r,z,q});
        printf("seed %d %a %a %a",id,x,y,z);
        if(id==0)follow(X,26,18.16,true);
        else if(id==4)follow(X,14,12.87,true);
        else{
            check(id>=10 && id<=16,"node number");
            follow(X,4*(17-id),7.625*(17-id),false);
        }
    }
}
void constants(){
    printf("box");
    auto box=initialCycle(1e-9);
    emit(box.c[0]);emit(box.c[1]);emit(box.radius[0]);emit(box.radius[1]);
    puts("");
    printf("params");
    for(auto x:p)emit(x);
    emit(I(-3.010340964085613));
    puts("");
    printf("graph");
    for(auto x:g)emit(x);
    emit(.99);puts("");
    printf("trig");
    for(auto x:{phaseC,phaseS,piMain,piTail})emit(x);
    puts("");
}
int main(){
    _mm_setcsr(_MM_MASK_MASK | _MM_ROUND_UP);
    check((I(1)/I(3)).lo()<(I(1)/I(3)).hi(),"rounding");
    constants();
    cycle(1e-9);
    entries();
    full(980450,30);
    full(980690,10);
    faces();
    unsigned state=_mm_getcsr();
    check((state & (0x8040 | _MM_ROUND_MASK))==_MM_ROUND_UP &&
          !(state & (_MM_EXCEPT_INVALID|_MM_EXCEPT_DIV_ZERO|_MM_EXCEPT_OVERFLOW)),
          "invalid arithmetic environment");
    puts("complete");
}
